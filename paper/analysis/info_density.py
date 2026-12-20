"""Formal information-density metrics for NNK vs. NNN vs. epPCR mutagenesis libraries."""

from __future__ import annotations

import math
from collections import Counter
from typing import Mapping

import numpy as np
import pandas as pd

from nnk_oligo.models import CODON_TABLE, IUPAC_BASES

# Official Agilent GeneMorph II Instruction Manual (Cat #200550, Rev D0, Table II)
# Normalized single-nucleotide substitution probability weights (symmetric complementary pairs)
MUTAZYME_II_SPECTRUM: dict[tuple[str, str], float] = {
    ("A", "G"): 17.5 / 2, ("T", "C"): 17.5 / 2,
    ("G", "A"): 25.5 / 2, ("C", "T"): 25.5 / 2,
    ("A", "T"): 28.5 / 2, ("T", "A"): 28.5 / 2,
    ("A", "C"): 4.7 / 2,  ("T", "G"): 4.7 / 2,
    ("G", "C"): 4.1 / 2,  ("C", "G"): 4.1 / 2,
    ("G", "T"): 14.1 / 2, ("C", "A"): 14.1 / 2,
}
MUTAZYME_II_INDEL_SHARE: float = (0.7 + 4.8) / 100.0  # 5.5% of mutational events are indels

TAQ_MN_SPECTRUM: dict[tuple[str, str], float] = {
    ("A", "G"): 27.6 / 2, ("T", "C"): 27.6 / 2,
    ("G", "A"): 13.6 / 2, ("C", "T"): 13.6 / 2,
    ("A", "T"): 40.9 / 2, ("T", "A"): 40.9 / 2,
    ("A", "C"): 7.3 / 2,  ("T", "G"): 7.3 / 2,
    ("G", "C"): 1.4 / 2,  ("C", "G"): 1.4 / 2,
    ("G", "T"): 4.5 / 2,  ("C", "A"): 4.5 / 2,
}
TAQ_MN_INDEL_SHARE: float = (0.3 + 4.2) / 100.0  # 4.5%

UNIFORM_NT_SPECTRUM: dict[tuple[str, str], float] = {
    (a, b): 1.0 for a in "ACGT" for b in "ACGT" if a != b
}


def _shannon_bits(weights: Mapping[str, float]) -> float:
    tot = sum(v for v in weights.values() if v > 0)
    if tot <= 0:
        return 0.0
    return -sum((v / tot) * math.log2(v / tot) for v in weights.values() if v > 0)


def degenerate_codon_stats(deg_codon: str = "NNK", ref_seq: str | None = None) -> dict[str, float]:
    """Compute exact per-site amino acid entropy, N_eff, stop rate, and non-WT coverage for a degenerate codon."""
    b0, b1, b2 = (IUPAC_BASES[ch] for ch in deg_codon.upper())
    all_codons = [x + y + z for x in b0 for y in b1 for z in b2]
    n_tot = len(all_codons)
    aa_counts = Counter(CODON_TABLE[c] for c in all_codons)
    stop_frac = aa_counts["*"] / n_tot
    sense_counts = {aa: cnt for aa, cnt in aa_counts.items() if aa != "*"}
    H_sense = _shannon_bits(sense_counts)
    neff_sense = 2.0 ** H_sense

    # If a specific CDS is provided, compute exact mean non-WT metrics across its codons
    if ref_seq:
        codons = [ref_seq.upper()[i : i + 3] for i in range(0, len(ref_seq), 3)]
        syn_rates, nonwt_Hs, reach = [], [], []
        for wt_c in codons:
            wt_aa = CODON_TABLE[wt_c]
            syn_rates.append(aa_counts[wt_aa] / n_tot)
            nonwt = {aa: cnt for aa, cnt in sense_counts.items() if aa != wt_aa}
            reach.append(len(nonwt))
            nonwt_Hs.append(_shannon_bits(nonwt))
        mean_H_nonwt = float(np.mean(nonwt_Hs))
        return {
            "method": deg_codon.upper(),
            "reachable_nonwt_aas": float(np.mean(reach)),
            "reachable_frac": float(np.mean(reach)) / 19.0,
            "synonymous_hit_frac": float(np.mean(syn_rates)),
            "stop_hit_frac": stop_frac,
            "sense_entropy_bits": round(H_sense, 4),
            "sense_neff": round(neff_sense, 3),
            "nonwt_entropy_bits": round(mean_H_nonwt, 4),
            "nonwt_neff": round(2.0 ** mean_H_nonwt, 3),
            "skew_max_min": max(sense_counts.values()) / min(sense_counts.values()),
        }

    return {
        "method": deg_codon.upper(),
        "reachable_nonwt_aas": float(len(sense_counts) - 1),
        "reachable_frac": (len(sense_counts) - 1) / 19.0,
        "synonymous_hit_frac": 1.0 / len(sense_counts),
        "stop_hit_frac": stop_frac,
        "sense_entropy_bits": round(H_sense, 4),
        "sense_neff": round(neff_sense, 3),
        "nonwt_entropy_bits": round(H_sense, 4),
        "nonwt_neff": round(neff_sense, 3),
        "skew_max_min": max(sense_counts.values()) / min(sense_counts.values()),
    }


def single_nt_eppcr_stats(
    ref_seq: str,
    spectrum: Mapping[tuple[str, str], float],
    name: str = "epPCR",
) -> dict[str, float]:
    """Compute exact single-nucleotide-hit amino acid entropy, N_eff, and waste rates on `ref_seq`."""
    seq = ref_seq.upper()
    codons = [seq[i : i + 3] for i in range(0, len(seq), 3)]
    syn_fracs, stop_fracs, entropies, reachables = [], [], [], []

    for codon in codons:
        wt_aa = CODON_TABLE[codon]
        if wt_aa == "*":
            continue
        aa_w: Counter[str] = Counter()
        syn_w = stop_w = tot_w = 0.0
        for pos in range(3):
            b_wt = codon[pos]
            for b_mut in "ACGT":
                if b_mut == b_wt:
                    continue
                w = float(spectrum.get((b_wt, b_mut), 0.0))
                if w <= 0:
                    continue
                mut_aa = CODON_TABLE[codon[:pos] + b_mut + codon[pos + 1 :]]
                tot_w += w
                if mut_aa == wt_aa:
                    syn_w += w
                elif mut_aa == "*":
                    stop_w += w
                else:
                    aa_w[mut_aa] += w
        if tot_w > 0:
            syn_fracs.append(syn_w / tot_w)
            stop_fracs.append(stop_w / tot_w)
            reachables.append(len(aa_w))
            entropies.append(_shannon_bits(aa_w))

    mean_H = float(np.mean(entropies))
    return {
        "method": name,
        "reachable_nonwt_aas": round(float(np.mean(reachables)), 2),
        "reachable_frac": round(float(np.mean(reachables)) / 19.0, 4),
        "synonymous_hit_frac": round(float(np.mean(syn_fracs)), 4),
        "stop_hit_frac": round(float(np.mean(stop_fracs)), 4),
        "sense_entropy_bits": round(mean_H, 4),
        "sense_neff": round(2.0 ** mean_H, 3),
        "nonwt_entropy_bits": round(mean_H, 4),
        "nonwt_neff": round(2.0 ** mean_H, 3),
        "skew_max_min": float("inf"),
    }


def spectrum_from_nt_matrix(nt_matrix: pd.DataFrame) -> dict[tuple[str, str], float]:
    """Convert an empirical 4x4 nt substitution count matrix into a normalized spectrum dict."""
    spec: dict[tuple[str, str], float] = {}
    tot = float(nt_matrix.to_numpy().sum())
    for a in "ACGT":
        for b in "ACGT":
            if a != b:
                spec[(a, b)] = float(nt_matrix.loc[a, b]) / max(1.0, tot)
    return spec


def single_mutant_probability_vector(
    ref_seq: str,
    mode: str = "NNK",
    spectrum: Mapping[tuple[str, str], float] | None = None,
    nt_mut_rate: float = 0.007,
) -> np.ndarray:
    """
    Return the exact probability vector `p` over all `19 * L_aa` single amino acid substitutions
    given a single productive missense clone (or per-clone draw at nucleotide rate `nt_mut_rate`).

    For `mode == 'NNK'` or `'NNN'`: uniform over positions, codon-table weights at each site.
    For `mode == 'epPCR'`: includes 1-nt, 2-nt, and 3-nt within-codon transitions at `nt_mut_rate`
    so even 2-nt-away amino acids have exact non-zero (tiny) probabilities.
    """
    seq = ref_seq.upper()
    n_aa = len(seq) // 3
    probs: list[float] = []

    if mode.upper() in {"NNK", "NNN", "NNS", "IDEAL"}:
        if mode.upper() == "IDEAL":
            return np.full(n_aa * 19, 1.0 / (n_aa * 19), dtype=float)
        b0, b1, b2 = (IUPAC_BASES[ch] for ch in mode.upper())
        aa_counts = Counter(CODON_TABLE[x + y + z] for x in b0 for y in b1 for z in b2)
        for c_idx in range(n_aa):
            wt_aa = CODON_TABLE[seq[3 * c_idx : 3 * c_idx + 3]]
            nonwt = {aa: cnt for aa, cnt in aa_counts.items() if aa != "*" and aa != wt_aa}
            denom = sum(nonwt.values())
            for aa in "ACDEFGHIKLMNPQRSTVWY":
                if aa == wt_aa:
                    continue
                probs.append((nonwt.get(aa, 0) / denom) / n_aa)
        return np.array(probs, dtype=float)

    # Exact per-codon Markov transition over 1-, 2-, and 3-nt substitutions at per-nt rate mu
    spec = spectrum or MUTAZYME_II_SPECTRUM
    # Conditional substitution matrix P(b_mut | b_wt, mutated)
    cond: dict[str, dict[str, float]] = {}
    base_rel_rate: dict[str, float] = {}
    for b_wt in "ACGT":
        row_sum = sum(float(spec.get((b_wt, b_m), 0.0)) for b_m in "ACGT" if b_m != b_wt)
        base_rel_rate[b_wt] = row_sum
        cond[b_wt] = {
            b_m: (float(spec.get((b_wt, b_m), 0.0)) / row_sum if row_sum > 0 else 1.0 / 3.0)
            for b_m in "ACGT"
            if b_m != b_wt
        }
    mean_rel = float(np.mean(list(base_rel_rate.values())))
    base_mu = {b: min(0.25, nt_mut_rate * (base_rel_rate[b] / mean_rel)) for b in "ACGT"}

    # Compute exact probability of each non-WT single-AA mutant per position
    site_aa_probs: list[dict[str, float]] = []
    for c_idx in range(n_aa):
        wt_c = seq[3 * c_idx : 3 * c_idx + 3]
        wt_aa = CODON_TABLE[wt_c]
        aa_p: Counter[str] = Counter()
        for c_mut, aa_mut in CODON_TABLE.items():
            if aa_mut == wt_aa or aa_mut == "*":
                continue
            p_c = 1.0
            for bw, bm in zip(wt_c, c_mut):
                mu_b = base_mu[bw]
                if bw == bm:
                    p_c *= 1.0 - mu_b
                else:
                    p_c *= mu_b * cond[bw][bm]
            aa_p[aa_mut] += p_c
        site_aa_probs.append(dict(aa_p))

    # Normalize across all 19 * L_aa non-WT single-site substitutions
    total_mass = sum(sum(d.values()) for d in site_aa_probs)
    for c_idx in range(n_aa):
        wt_aa = CODON_TABLE[seq[3 * c_idx : 3 * c_idx + 3]]
        d = site_aa_probs[c_idx]
        for aa in "ACDEFGHIKLMNPQRSTVWY":
            if aa == wt_aa:
                continue
            probs.append(d.get(aa, 0.0) / max(1e-30, total_mass))
    return np.array(probs, dtype=float)


def expected_unique_variants(prob_vec: np.ndarray, n_draws: np.ndarray) -> np.ndarray:
    """Exact coupon-collector occupancy E[U(N)] = sum_i (1 - (1 - p_i)^N) for vector of N."""
    p = prob_vec[prob_vec > 0][:, None]  # (M, 1)
    n = np.asarray(n_draws, dtype=float)[None, :]  # (1, K)
    # Use -expm1(n * log1p(-p)) for numerical precision at tiny p
    return np.sum(-np.expm1(n * np.log1p(-p)), axis=0)


def build_information_density_table(
    ref_seq: str,
    empirical_oxo_spectrum: Mapping[tuple[str, str], float] | None = None,
) -> pd.DataFrame:
    """Build comparison table of per-site entropy, N_eff, and combinatorial k-mutant gains."""
    rows = [
        {
            "method": "Ideal uniform (20 AA)",
            "reachable_nonwt_aas": 19.0,
            "reachable_frac": 1.0,
            "synonymous_hit_frac": 0.0,
            "stop_hit_frac": 0.0,
            "sense_entropy_bits": round(math.log2(20), 4),
            "sense_neff": 20.0,
            "nonwt_entropy_bits": round(math.log2(19), 4),
            "nonwt_neff": 19.0,
            "skew_max_min": 1.0,
        },
        degenerate_codon_stats("NNK", ref_seq),
        degenerate_codon_stats("NNN", ref_seq),
        single_nt_eppcr_stats(ref_seq, UNIFORM_NT_SPECTRUM, "epPCR (unbiased single-nt)"),
        single_nt_eppcr_stats(ref_seq, MUTAZYME_II_SPECTRUM, "GeneMorph II (Mutazyme II)"),
        single_nt_eppcr_stats(ref_seq, TAQ_MN_SPECTRUM, "Taq / Mn2+ epPCR"),
    ]
    if empirical_oxo_spectrum is not None:
        rows.append(single_nt_eppcr_stats(ref_seq, empirical_oxo_spectrum, "Empirical oxo-dNTP epPCR"))

    df = pd.DataFrame(rows)
    nnk_neff = float(df.loc[df["method"] == "NNK", "nonwt_neff"].iloc[0])
    df["nnk_gain_k1"] = (nnk_neff / df["nonwt_neff"]).round(2)
    df["nnk_gain_k2"] = ((nnk_neff / df["nonwt_neff"]) ** 2).round(1)
    df["nnk_gain_k3"] = ((nnk_neff / df["nonwt_neff"]) ** 3).round(1)
    return df
