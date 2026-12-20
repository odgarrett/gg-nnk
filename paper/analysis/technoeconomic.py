"""Mini technoeconomic model & 2D phase diagram for Single-Pool NNK-GGA vs. epPCR."""

from __future__ import annotations

from math import ceil, comb
from typing import Any

import numpy as np
import pandas as pd

from nnk_oligo.assemble import calculate_idt_opool_cost, get_pricing_schedule
from info_density import (
    MUTAZYME_II_SPECTRUM,
    expected_unique_variants,
    single_mutant_probability_vector,
)


def estimate_nnk_build_cost(
    length_aa: int,
    mutable_fraction: float = 1.0,
    n_sublibraries: int = 3,
    frag_len_nt: int = 48,
    handle_len: int = 20,
    pricing: str = "idt_uc",
    separated_pools: bool = False,
    gg_reagents_usd: float = 75.0,
) -> dict[str, float | int]:
    """
    Analytically estimate upfront build cost (USD) of an NNK-GGA library as a function of
    protein length `length_aa` and `mutable_fraction` (1.0 full gene, ~0.25-0.35 targeted LRR).
    Uses exact divmod fragment partitioning across `n_frags` fragments.
    """
    sched = get_pricing_schedule(pricing)
    length_nt = length_aa * 3
    n_frags = max(2, int(round(length_nt / frag_len_nt)))
    oligo_len = 2 * (handle_len + 6 + 1 + 4) + (length_nt / n_frags)

    total_mut = max(1, int(round(length_aa * mutable_fraction)))
    q, rem = divmod(total_mut, n_frags)
    n_wt_total = n_frags
    n_single_total = rem * (q + 1) + (n_frags - rem) * q
    n_double_total = rem * comb(q + 1, 2) + (n_frags - rem) * comb(q, 2)
    n_per_sublib = n_wt_total + n_single_total + n_double_total
    total_oligos = n_sublibraries * n_per_sublib
    total_bases = int(round(total_oligos * oligo_len))

    if not separated_pools:
        opool_usd = calculate_idt_opool_cost(total_bases, sched)
        # 2D matrix primers: F forward + (L * 3) reverse
        n_primers = n_frags + n_sublibraries * 3
    else:
        # Separate oPool per (sub-library, mutation tier)
        opool_usd = 0.0
        for tier_cnt in (n_wt_total, n_single_total, n_double_total):
            if tier_cnt <= 0:
                continue
            tier_bases = int(round(tier_cnt * oligo_len))
            opool_usd += n_sublibraries * calculate_idt_opool_cost(tier_bases, sched)
        n_primers = 2 * n_frags

    primer_usd = n_primers * handle_len * sched.primer_usd_per_base
    gg_total_usd = gg_reagents_usd * n_sublibraries
    total_usd = opool_usd + primer_usd + gg_total_usd

    return {
        "length_aa": length_aa,
        "mutable_aa": total_mut,
        "n_sublibraries": n_sublibraries,
        "n_frags": n_frags,
        "total_oligos": total_oligos,
        "total_bases": total_bases,
        "n_primers": n_primers,
        "opool_usd": round(opool_usd, 2),
        "primer_usd": round(primer_usd, 2),
        "gg_reagents_usd": round(gg_total_usd, 2),
        "total_build_usd": round(total_usd, 2),
    }


def cost_scaling_table(
    lengths_aa: list[int] | None = None,
    pricing: str = "idt_uc",
) -> pd.DataFrame:
    """Compare upfront single-pool NNK-GGA build cost & components across protein lengths."""
    if lengths_aa is None:
        lengths_aa = [50, 78, 92, 120, 150, 201, 250, 300, 350]
    rows = []
    for L in lengths_aa:
        s3 = estimate_nnk_build_cost(L, 1.0, n_sublibraries=3, pricing=pricing, separated_pools=False)
        lrr = estimate_nnk_build_cost(L, 0.30, n_sublibraries=1, pricing=pricing, separated_pools=False)
        rows.append(
            {
                "length_aa": L,
                "n_frags": s3["n_frags"],
                "total_oligos_3x": s3["total_oligos"],
                "n_primers_3x": s3["n_primers"],
                "opool_3x_usd": s3["opool_usd"],
                "primers_3x_usd": s3["primer_usd"],
                "gg_reagents_3x_usd": s3["gg_reagents_usd"],
                "single_pool_3x_usd": s3["total_build_usd"],
                "targeted_30pct_1x_usd": lrr["total_build_usd"],
                "eppcr_genemorph_usd": 120.0,
                "usd_per_aa_3x": round(s3["total_build_usd"] / L, 2),
            }
        )
    return pd.DataFrame(rows)


def required_clones_for_coverage(
    prob_vec: np.ndarray,
    usable_yield: float,
    target_fraction: float,
    max_clones: float = 1e8,
) -> float:
    """
    Solve via bisection for the total number of screened clones `N` required to observe
    `target_fraction` of all `len(prob_vec)` single amino acid substitutions, accounting
    for empirical usable-clone yield `usable_yield` (fraction productive missense).
    Returns `np.inf` if unreachable within `max_clones`.
    """
    n_total_variants = len(prob_vec)
    target_u = target_fraction * n_total_variants
    if expected_unique_variants(prob_vec, np.array([max_clones * usable_yield]))[0] < target_u:
        return float("inf")

    lo, hi = 1.0, float(max_clones)
    for _ in range(55):
        mid = 0.5 * (lo + hi)
        u = float(expected_unique_variants(prob_vec, np.array([mid * usable_yield]))[0])
        if u >= target_u:
            hi = mid
        else:
            lo = mid
    return hi


def compute_technoeconomic_grid(
    ref_seq_template: str,
    lengths_aa: np.ndarray,
    assay_costs: np.ndarray,
    target_coverage_frac: float = 0.25,
    usable_yield_nnk: float = 0.63,
    usable_yield_eppcr: float = 0.48,
    eppcr_build_usd: float = 120.0,
    eppcr_nt_rate: float = 0.007,
    pricing: str = "idt_uc",
) -> dict[str, Any]:
    """
    Evaluate a legacy coverage-target 2D phase diagram over `(length_aa, assay_cost_usd)`:

      C_total(m) = C_build(m, L) + N_req(m, L, target_coverage) * c_assay
    """
    base_codons = [ref_seq_template.upper()[i : i + 3] for i in range(0, len(ref_seq_template), 3)]

    c_star_single = np.zeros(len(lengths_aa), dtype=float)
    n_req_nnk_arr = np.zeros(len(lengths_aa), dtype=float)
    n_req_eppcr_arr = np.zeros(len(lengths_aa), dtype=float)
    build_single_arr = np.zeros(len(lengths_aa), dtype=float)

    for i, L_val in enumerate(lengths_aa):
        L = int(L_val)
        seq_L = "".join(base_codons[k % len(base_codons)] for k in range(L))
        p_nnk = single_mutant_probability_vector(seq_L, mode="NNK")
        p_ep = single_mutant_probability_vector(
            seq_L, mode="epPCR", spectrum=MUTAZYME_II_SPECTRUM, nt_mut_rate=eppcr_nt_rate
        )
        n_nnk = required_clones_for_coverage(p_nnk, usable_yield_nnk, target_coverage_frac)
        n_ep = required_clones_for_coverage(p_ep, usable_yield_eppcr, target_coverage_frac)

        c_single = float(estimate_nnk_build_cost(L, 1.0, 3, pricing=pricing, separated_pools=False)["total_build_usd"])

        n_req_nnk_arr[i] = n_nnk
        n_req_eppcr_arr[i] = n_ep
        build_single_arr[i] = c_single

        delta_n = n_ep - n_nnk
        if np.isinf(n_ep):
            c_star_single[i] = 0.0
        elif delta_n > 0:
            c_star_single[i] = max(0.0, (c_single - eppcr_build_usd) / delta_n)
        else:
            c_star_single[i] = float("inf")

    cost_ratio_grid = np.zeros((len(assay_costs), len(lengths_aa)), dtype=float)
    for r, c_a in enumerate(assay_costs):
        for col in range(len(lengths_aa)):
            tot_nnk = build_single_arr[col] + n_req_nnk_arr[col] * c_a
            tot_ep = eppcr_build_usd + n_req_eppcr_arr[col] * c_a
            cost_ratio_grid[r, col] = tot_ep / tot_nnk

    return {
        "lengths_aa": lengths_aa,
        "assay_costs": assay_costs,
        "target_coverage_frac": target_coverage_frac,
        "c_star_single_pool": c_star_single,
        "n_req_nnk": n_req_nnk_arr,
        "n_req_eppcr": n_req_eppcr_arr,
        "build_single_usd": build_single_arr,
        "cost_ratio_grid": cost_ratio_grid,
    }


def compute_cost_per_info_grid(
    lengths_aa: np.ndarray,
    screen_budgets_usd: np.ndarray,
    neff_nnk: float,
    neff_eppcr: float,
    h_nnk_bits: float,
    h_eppcr_bits: float,
    neff_oxo: float | None = None,
    eppcr_build_usd: float = 120.0,
    pricing: str = "idt_uc",
) -> dict[str, Any]:
    """
    Evaluate the Cost-per-Unit-of-Information 2D technoeconomic phase diagram over
    `(length_aa, total_downstream_screening_spend_usd)`:

      CPI(m, L, C_screen) = (C_build(m, L) + C_screen) / I(m, L)

    For an information-density gain ratio `gamma = I_NNK / I_epPCR > 1`, the exact
    analytical break-even downstream campaign spend where NNK-GGA matches epPCR on
    cost per unit of information is:

      C_screen*(L) = max(0, (C_NNK(L) - gamma * C_epPCR) / (gamma - 1))

    Computes break-even curves for both:
      - Effective AA diversity (Hill number D_1 = L * 2^H, gamma_D1 = neff_nnk / neff_eppcr)
      - Raw Shannon entropy (L * H in bits, gamma_H = h_nnk_bits / h_eppcr_bits)
    for full-gene single-pool NNK-GGA (3x stagger) and targeted 30%-site 1x designs
    against GeneMorph II (and optionally empirical oxo-dNTP) epPCR.
    """
    gamma_d1 = float(neff_nnk / neff_eppcr)
    gamma_bits = float(h_nnk_bits / h_eppcr_bits)
    gamma_d1_oxo = float(neff_nnk / neff_oxo) if neff_oxo and neff_oxo > 0 else None

    build_single = np.zeros(len(lengths_aa), dtype=float)
    build_targeted = np.zeros(len(lengths_aa), dtype=float)

    for i, L_val in enumerate(lengths_aa):
        L = int(round(float(L_val)))
        build_single[i] = float(
            estimate_nnk_build_cost(L, 1.0, 3, pricing=pricing, separated_pools=False)["total_build_usd"]
        )
        build_targeted[i] = float(
            estimate_nnk_build_cost(L, 0.30, 1, pricing=pricing, separated_pools=False)["total_build_usd"]
        )

    def _breakeven(c_build: np.ndarray, gamma: float) -> np.ndarray:
        return np.maximum(0.0, (c_build - gamma * eppcr_build_usd) / (gamma - 1.0))

    c_star_single_d1 = _breakeven(build_single, gamma_d1)
    c_star_single_bits = _breakeven(build_single, gamma_bits)
    c_star_targeted_d1 = _breakeven(build_targeted, gamma_d1)
    c_star_single_d1_oxo = _breakeven(build_single, gamma_d1_oxo) if gamma_d1_oxo is not None else None

    # 2D grid of CPI_epPCR / CPI_NNK_single on effective AA diversity (D_1):
    # > 1 means single-pool NNK-GGA yields more effective AA diversity per total dollar spent.
    cpi_gain_d1_grid = np.zeros((len(screen_budgets_usd), len(lengths_aa)), dtype=float)
    cpi_gain_bits_grid = np.zeros((len(screen_budgets_usd), len(lengths_aa)), dtype=float)
    for r, c_scr in enumerate(screen_budgets_usd):
        cpi_gain_d1_grid[r, :] = gamma_d1 * (eppcr_build_usd + c_scr) / (build_single + c_scr)
        cpi_gain_bits_grid[r, :] = gamma_bits * (eppcr_build_usd + c_scr) / (build_single + c_scr)

    return {
        "lengths_aa": lengths_aa,
        "screen_budgets_usd": screen_budgets_usd,
        "eppcr_build_usd": eppcr_build_usd,
        "gamma_d1": gamma_d1,
        "gamma_bits": gamma_bits,
        "gamma_d1_oxo": gamma_d1_oxo,
        "build_single_usd": build_single,
        "build_targeted_usd": build_targeted,
        "c_star_single_d1": c_star_single_d1,
        "c_star_single_bits": c_star_single_bits,
        "c_star_targeted_d1": c_star_targeted_d1,
        "c_star_single_d1_oxo": c_star_single_d1_oxo,
        "cpi_gain_d1_grid": cpi_gain_d1_grid,
        "cpi_gain_bits_grid": cpi_gain_bits_grid,
    }

