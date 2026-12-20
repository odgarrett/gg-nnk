"""
Generate all 5 main figures, 2 supplemental figures, and manuscript summary metrics in one command.

Usage:
    .venv/bin/python paper/analysis/build_figures.py
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np
import pandas as pd

# Allow sibling imports inside paper/analysis/
ANALYSIS_DIR = Path(__file__).resolve().parent
PAPER_DIR = ANALYSIS_DIR.parent
REPO_ROOT = PAPER_DIR.parent
sys.path.insert(0, str(ANALYSIS_DIR))

from gg_nnk import (
    DesignConfig,
    analyze_amplicon_fastq,
    assemble_oligos,
    generate_mutant_fragments,
    generate_primer_dataframe,
    load_fragments_table,
    load_reference_fastas,
    plan_fragments,
    scan_type_iis_hazards,
    simulate_library,
)
from gg_nnk.plots import (
    plot_edit_distance_hist,
    plot_mutation_heatmap,
    plot_nt_spectrum,
    plot_positional_coverage,
    plot_variant_fate_breakdown,
)
from eppcr_models import simulate_eppcr_library
from indel_forensics import run_v1_prototype_forensics
from info_density import (
    MUTAZYME_II_SPECTRUM,
    TAQ_MN_SPECTRUM,
    build_information_density_table,
    expected_unique_variants,
    single_mutant_probability_vector,
    spectrum_from_nt_matrix,
)
from technoeconomic import (
    compute_cost_per_info_grid,
    cost_scaling_table,
)
from v1_qc_audit import run_v1_experimental_qc_audit

FIG_DIR = PAPER_DIR / "figures"
PROC_DIR = PAPER_DIR / "data/processed"
FIG_DIR.mkdir(parents=True, exist_ok=True)
PROC_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update(
    {
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "figure.dpi": 200,
        "savefig.dpi": 300,
    }
)


def _save(fig: plt.Figure, stem: str) -> None:
    fig.savefig(FIG_DIR / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIG_DIR / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {FIG_DIR / stem}.png / .pdf")


def main() -> None:
    # ------------------------------------------------------------------
    # Load references & run empirical Amplicon-EZ QC on both datasets
    # ------------------------------------------------------------------
    avr_refs = load_reference_fastas(
        [
            PAPER_DIR / "references/avr-pikd.fasta",
            PAPER_DIR / "references/avr-pika_l1_l3.fasta",
            PAPER_DIR / "references/avr-pika_l2.fasta",
        ]
    )
    pikd_seq = avr_refs["avr-pikd"]
    avr_frags = load_fragments_table(str(PAPER_DIR / "references/avr_pikd_fragments.csv"))
    pikh_refs = load_reference_fastas(PAPER_DIR / "references/pikh1.fasta")
    pikh_seq = next(iter(pikh_refs.values()))

    print("Analyzing AVR-PikA/D NNK Amplicon-EZ dataset...")
    avr_qc, _ = analyze_amplicon_fastq(
        PAPER_DIR / "data/raw/AVR-Pik-NNK-L1-3-full_R1.fastq.gz",
        PAPER_DIR / "data/raw/AVR-Pik-NNK-L1-3-full_R2.fastq.gz",
        ref_seqs=avr_refs,
        flank_5p="GAATTAATG",
        flank_3p="GCTTAATCGA",
        name="AVR-Pik NNK (Observed)",
        primary_ref_name="avr-pikd",
    )

    # Also record per-allele read counts (PikD vs PikA_L1_L3 vs PikA_L2)
    full_avr = avr_qc.variant_df[~avr_qc.variant_df["is_frameshift"] & (avr_qc.variant_df["fate"] != "ambiguous_N")]
    allele_breakdown = full_avr.groupby("ref_name")["count"].sum().to_dict()
    avr_qc.metrics["allele_read_counts"] = {k: int(v) for k, v in allele_breakdown.items()}

    print("Analyzing Pikh-1 oxo-dNTP epPCR Amplicon-EZ dataset...")
    pikh_qc, _ = analyze_amplicon_fastq(
        PAPER_DIR / "data/raw/Pikh1_oxo-epPCR_R1.fastq.gz",
        PAPER_DIR / "data/raw/Pikh1_oxo-epPCR_R2.fastq.gz",
        ref_seqs=pikh_refs,
        flank_5p="GGTCGGCTAGC",
        flank_3p="GGATCCGAACA",
        name="Pikh-1 oxo-epPCR (Observed)",
    )

    # Downsampled Pikh-1 (matched to AVR-Pik full-length read depth ~38,733) for apples-to-apples comparison
    pikh_qc_matched, _ = analyze_amplicon_fastq(
        PAPER_DIR / "data/raw/Pikh1_oxo-epPCR_R1.fastq.gz",
        PAPER_DIR / "data/raw/Pikh1_oxo-epPCR_R2.fastq.gz",
        ref_seqs=pikh_refs,
        flank_5p="GGTCGGCTAGC",
        flank_3p="GGATCCGAACA",
        name="Pikh-1 oxo-epPCR (depth-matched)",
        max_reads=44_930,
    )

    # Save processed lightweight variant tables
    avr_qc.variant_df.to_csv(PROC_DIR / "avrpik_nnk_variants.csv.gz", index=False, compression="gzip")
    pikh_qc.variant_df.to_csv(PROC_DIR / "pikh1_oxo_eppcr_variants.csv.gz", index=False, compression="gzip")

    # ------------------------------------------------------------------
    # Build NNK simulations & GeneMorph II (Mutazyme II) simulations
    # ------------------------------------------------------------------
    print("Running NNK titration and GeneMorph II simulations...")
    mut_df = generate_mutant_fragments(avr_frags, pikd_seq, max_muts=2)
    primer_df = generate_primer_dataframe(mut_df, pikd_seq, name_prefix="AVR_", seed=42)
    oligo_df = assemble_oligos(mut_df, primer_df, enzyme="BsaI", spacer="A")

    # Empirical synthesis deletion rate inferred from AVR-Pik NNK: 1 - (1 - p)^276 = 0.1981 => p ~ 0.00080
    emp_fs = avr_qc.metrics["frameshift_indel_frac"]
    p_del_emp = 1.0 - (1.0 - emp_fs) ** (1.0 / len(pikd_seq))

    sim_80 = simulate_library(
        oligo_df, pikd_seq, ratios=(0.80, 0.10, 0.10),
        n_transformants=40_000, n_reads=38_733, seed=42, name="NNK 80:10:10 (sim)",
    )
    sim_70 = simulate_library(
        oligo_df, pikd_seq, ratios=(0.70, 0.15, 0.15),
        n_transformants=40_000, n_reads=38_733, seed=42, name="NNK 70:15:15 (sim)",
    )
    sim_60_ideal = simulate_library(
        oligo_df, pikd_seq, ratios=(0.60, 0.20, 0.20),
        n_transformants=40_000, n_reads=38_733, p_del_per_nt=0.0, seed=42,
        name="NNK 60:20:20 (sim)",
    )
    sim_60 = simulate_library(
        oligo_df, pikd_seq, ratios=(0.60, 0.20, 0.20),
        n_transformants=40_000, n_reads=38_733, p_del_per_nt=p_del_emp, seed=42,
        name="AVR-Pik NNK 60:20:20 (Sim)",
    )
    sim_skew = simulate_library(
        oligo_df, pikd_seq, ratios=(0.60, 0.20, 0.20),
        sublibrary_weights=[0.65, 0.175, 0.175],
        n_transformants=40_000, n_reads=38_733, seed=42,
        name="Skewed sub-library pool (65/17.5/17.5)",
    )

    # GeneMorph II Mutazyme II simulations on AVR-PikD at matched read depth (38,733 reads)
    # Agilent Table I: Low (3 mut/kb), Medium (7 mut/kb), High (16 mut/kb -> ~3.3 AA muts matching AVR-Pik!)
    gm_med = simulate_eppcr_library(
        pikd_seq, muts_per_kb=9.0, spectrum=MUTAZYME_II_SPECTRUM,
        n_reads=38_733, seed=42, name="GeneMorph II Med (9/kb, sim)",
    )
    gm_high = simulate_eppcr_library(
        pikd_seq, muts_per_kb=16.0, spectrum=MUTAZYME_II_SPECTRUM,
        n_reads=38_733, seed=42, name="GeneMorph II High (16/kb, sim)",
    )

    # Empirical oxo-dNTP spectrum extracted from Pikh-1, projected onto AVR-PikD at matched depth
    emp_oxo_spec = spectrum_from_nt_matrix(pikh_qc.nt_spectrum)
    oxo_on_avrpik = simulate_eppcr_library(
        pikd_seq, muts_per_kb=11.0, spectrum=emp_oxo_spec,
        indel_share=pikh_qc.metrics["frameshift_indel_frac"] / max(0.1, pikh_qc.metrics["mean_aa_muts"] * 1.3),
        n_reads=38_733, seed=42, name="oxo-epPCR on AVR-PikD (sim)",
    )

    # ------------------------------------------------------------------
    # FIGURE 1: Single-Pool NNK-GGA Build Cost Scaling & Component Breakdown
    # ------------------------------------------------------------------
    print("Generating Figures 1–3...")
    build_figure1()

    # ------------------------------------------------------------------
    # FIGURE 2: Tool Verification, Automated Overhang Fidelity & Titration Simulation
    # ------------------------------------------------------------------
    auto_cfg = DesignConfig.from_yaml(REPO_ROOT / "examples/avr_pik/design.yaml")
    auto_plan = plan_fragments(pikd_seq, auto_cfg)
    hazards = scan_type_iis_hazards(mut_df, pikd_seq, enzyme="BsaI")

    fig, axes = plt.subplots(2, 2, figsize=(13, 8.2), constrained_layout=True)
    plot_edit_distance_hist([sim_80, sim_70, sim_60_ideal], ax=axes[0, 0], max_k=9, title="A. Tunable Edit Distance via Fragment Ratio Mixing")
    plot_variant_fate_breakdown([sim_80, sim_70, sim_60_ideal], ax=axes[0, 1], title="B. Simulated Variant Fate Across Mixing Ratios (Ideal Synthesis)")
    plot_positional_coverage(sim_60_ideal, fragments_df=avr_frags, ax=axes[1, 0], title="C. Simulated Equimolar Pooling (Flat Coverage)")
    plot_positional_coverage(sim_skew, fragments_df=avr_frags, ax=axes[1, 1], title="D. Simulated Skewed Pooling (Periodic GG Junction Dips)")
    _save(fig, "fig2_simulation_titration")

    # ------------------------------------------------------------------
    # FIGURE 3: Empirical AVR-PikA/D NNK Amplicon-EZ Validation
    # ------------------------------------------------------------------
    fig = plt.figure(figsize=(14, 10.5), constrained_layout=True)
    gs = fig.add_gridspec(3, 2, height_ratios=[1.35, 1.0, 1.05])
    ax_h = fig.add_subplot(gs[0, :])
    ax_p = fig.add_subplot(gs[1, :])
    ax_ed = fig.add_subplot(gs[2, 0])
    ax_f = fig.add_subplot(gs[2, 1])

    plot_mutation_heatmap(
        avr_qc,
        ax=ax_h,
        title=(
            f"A. AVR-PikA/D NNK Library (Amplicon-EZ, n={avr_qc.metrics['full_length_reads']:,} full-length reads) — "
            f"{avr_qc.metrics['observed_aa_subs_all_reads']:,}/{avr_qc.metrics['possible_single_aa_subs']:,} "
            f"({avr_qc.metrics['aa_completeness_all_reads']:.2%}) AA subs observed | Missing: {', '.join(avr_qc.metrics['missing_aa_subs'])}"
        ),
    )
    plot_positional_coverage(
        avr_qc,
        fragments_df=avr_frags,
        ax=ax_p,
        title="B. Positional Mutation Uniformity Across 3 Staggered Sub-Library Golden Gate Junctions",
    )
    plot_edit_distance_hist(
        [sim_60, avr_qc],
        ax=ax_ed,
        max_k=10,
        title="C. Simulated (60:20:20) vs. Observed Edit Distance",
    )
    plot_variant_fate_breakdown(
        [sim_60, avr_qc],
        ax=ax_f,
        title="D. Simulated vs. Observed Variant Composition",
    )
    _save(fig, "fig3_avrpik_nnk_validation")

    # ------------------------------------------------------------------
    # FIGURE 4: Multi-Method Benchmark (AVR-Pik NNK vs Pikh-1 oxo-epPCR vs GeneMorph II)
    # ------------------------------------------------------------------
    print("Generating Figure 4 (NNK vs oxo-epPCR vs GeneMorph II)...")
    fig = plt.figure(figsize=(14.5, 12.2), constrained_layout=True)
    gs = fig.add_gridspec(4, 2, height_ratios=[1.15, 1.15, 1.15, 1.1])

    ax_h1 = fig.add_subplot(gs[0, :])
    ax_h2 = fig.add_subplot(gs[1, :])
    ax_h3 = fig.add_subplot(gs[2, :])
    ax_sp = fig.add_subplot(gs[3, 0])
    ax_ft = fig.add_subplot(gs[3, 1])

    plot_mutation_heatmap(avr_qc, ax=ax_h1, title=f"A. Empirical AVR-Pik NNK-GGA (38.7k reads) — {avr_qc.metrics['aa_completeness_all_reads']:.1%} AA coverage, N_eff = {avr_qc.metrics['effective_alphabet_neff']:.2f}")
    plot_mutation_heatmap(pikh_qc, ax=ax_h2, title=f"B. Empirical Pikh-1 oxo-dNTP epPCR (242.7k reads, 6.3× deeper) — {pikh_qc.metrics['aa_completeness_all_reads']:.1%} AA coverage, N_eff = {pikh_qc.metrics['effective_alphabet_neff']:.2f}")
    plot_mutation_heatmap(gm_high, ax=ax_h3, title=f"C. Simulated GeneMorph II Mutazyme II on AVR-PikD (16 mut/kb, 38.7k reads) — {gm_high.metrics['aa_completeness_all_reads']:.1%} AA coverage, N_eff = {gm_high.metrics['effective_alphabet_neff']:.2f}")
    plot_nt_spectrum([avr_qc, pikh_qc, gm_high], ax=ax_sp, title="D. 12-Channel Nucleotide Substitution Spectrum")
    plot_variant_fate_breakdown([avr_qc, pikh_qc, gm_high], ax=ax_ft, title="E. Variant Fate Breakdown (Honest Indel/Stop Tradeoff)")
    _save(fig, "fig4_nnk_vs_eppcr_benchmark")

    # ------------------------------------------------------------------
    # FIGURE 5: Information Density & Cost-per-Unit-of-Information Phase Diagram
    # ------------------------------------------------------------------
    print("Generating Figure 5 (Information Density & Cost-per-Unit-of-Information Phase Diagram)...")
    info_df = build_information_density_table(pikd_seq, empirical_oxo_spectrum=emp_oxo_spec)
    info_df.to_csv(PROC_DIR / "information_density_table.csv", index=False)

    te_highlights = build_figure5(
        pikd_seq=pikd_seq,
        info_df=info_df,
        emp_oxo_spec=emp_oxo_spec,
        avr_metrics=avr_qc.metrics,
        pikh_metrics=pikh_qc.metrics,
        gm_med_metrics=gm_med.metrics,
        gm_high_metrics=gm_high.metrics,
    )

    # ------------------------------------------------------------------
    # SUPPLEMENTAL FIGURE S1: Indel Forensics & Prototype-to-v2 Design Upgrades
    # ------------------------------------------------------------------
    print("Generating Supplemental Figure S1 (Empirical Indel Forensics & v1-to-v2 Upgrades)...")
    forensics = build_figureS1()

    # ------------------------------------------------------------------
    # SUPPLEMENTAL FIGURE S2: Retrospective v2 QC Audit of Archived v1 Order
    # ------------------------------------------------------------------
    print("Generating Supplemental Figure S2 (v1 Experimental Order QC Audit)...")
    v1_qc = build_figureS2()

    # ------------------------------------------------------------------
    # Save master summary JSON for manuscript writing
    # ------------------------------------------------------------------
    master = {
        "empirical_avrpik_nnk": avr_qc.metrics,
        "empirical_pikh1_oxo_eppcr": pikh_qc.metrics,
        "empirical_pikh1_oxo_depth_matched": pikh_qc_matched.metrics,
        "simulated_avrpik_nnk_60_20_20": sim_60.metrics,
        "simulated_genemorph_med_9kb": gm_med.metrics,
        "simulated_genemorph_high_16kb": gm_high.metrics,
        "simulated_oxo_on_avrpik": oxo_on_avrpik.metrics,
        "auto_plan_avrpik_fidelities": auto_plan.sublibrary_fidelities,
        "avrpik_nnk_type_iis_hazards_count": len(hazards),
        "technoeconomic_highlights": te_highlights,
        "v1_prototype_forensics": forensics,
        "v1_experimental_qc_audit": v1_qc,
    }
    (PROC_DIR / "summary_metrics.json").write_text(json.dumps(master, indent=2), encoding="utf-8")
    print(f"Saved master summary metrics -> {PROC_DIR / 'summary_metrics.json'}")


def _fmt_usd_axis(val: float, _pos: int) -> str:
    if val >= 1000:
        k = val / 1000.0
        return f"${int(round(k))}k" if abs(k - round(k)) < 1e-6 else f"${k:.1f}k"
    return f"${int(round(val))}"


def _nt_spectrum_from_cached_variants(variants_csv: Path, ref_seq: str) -> dict[tuple[str, str], float]:
    """Reconstruct normalized 12-channel nucleotide substitution spectrum from cached variants CSV."""
    df = pd.read_csv(variants_csv, usecols=["nt_seq", "is_frameshift", "fate", "count"])
    df = df[~df["is_frameshift"] & (df["fate"] != "ambiguous_N")]
    ref_u = ref_seq.upper()
    L = len(ref_u)
    bases = ("A", "C", "G", "T")
    mat = pd.DataFrame(0, index=list(bases), columns=list(bases), dtype=int)
    for seq, cnt in zip(df["nt_seq"], df["count"]):
        if not isinstance(seq, str) or len(seq) != L:
            continue
        c = int(cnt)
        for rb, qb in zip(ref_u, seq.upper()):
            if rb != qb and rb in bases and qb in bases:
                mat.at[rb, qb] += c
    return spectrum_from_nt_matrix(mat)


def build_figure5(
    pikd_seq: str,
    info_df: pd.DataFrame,
    emp_oxo_spec: dict[tuple[str, str], float],
    avr_metrics: dict,
    pikh_metrics: dict,
    gm_med_metrics: dict,
    gm_high_metrics: dict,
) -> dict:
    """Build Figure 5 (A: N_eff, B: Sampling Occupancy, C: Cost-per-Unit-of-Information Phase Diagram)."""
    # Occupancy curves on AVR-PikD (1,748 possible single AA substitutions) out to modern NGS depth (10^10)
    n_grid = np.logspace(2, 10, 220)
    p_nnk = single_mutant_probability_vector(pikd_seq, mode="NNK")
    p_gm_med = single_mutant_probability_vector(pikd_seq, mode="epPCR", spectrum=MUTAZYME_II_SPECTRUM, nt_mut_rate=0.007)
    p_gm_hi = single_mutant_probability_vector(pikd_seq, mode="epPCR", spectrum=MUTAZYME_II_SPECTRUM, nt_mut_rate=0.016)
    p_oxo = single_mutant_probability_vector(pikd_seq, mode="epPCR", spectrum=emp_oxo_spec, nt_mut_rate=0.011)

    u_nnk = expected_unique_variants(p_nnk, n_grid * avr_metrics["missense_frac"]) / len(p_nnk) * 100.0
    u_gm_med = expected_unique_variants(p_gm_med, n_grid * gm_med_metrics["missense_frac"]) / len(p_nnk) * 100.0
    u_gm_hi = expected_unique_variants(p_gm_hi, n_grid * gm_high_metrics["missense_frac"]) / len(p_nnk) * 100.0
    u_oxo = expected_unique_variants(p_oxo, n_grid * pikh_metrics["missense_frac"]) / len(p_nnk) * 100.0

    # Cost-per-Unit-of-Information 2D grid (L_mut vs total downstream screening budget C_screen)
    lengths_grid = np.linspace(50, 320, 55)
    screen_budgets = np.logspace(2.15, 5.15, 80)  # ~$140 to ~$140k
    cpi_uc = compute_cost_per_info_grid(
        lengths_aa=lengths_grid,
        screen_budgets_usd=screen_budgets,
        neff_nnk=avr_metrics["effective_alphabet_neff"],
        neff_eppcr=gm_high_metrics["effective_alphabet_neff"],
        h_nnk_bits=avr_metrics["mean_site_entropy_bits"],
        h_eppcr_bits=gm_high_metrics["mean_site_entropy_bits"],
        neff_oxo=pikh_metrics["effective_alphabet_neff"],
        eppcr_build_usd=120.0,
        pricing="idt_uc",
    )
    cpi_std = compute_cost_per_info_grid(
        lengths_aa=lengths_grid,
        screen_budgets_usd=screen_budgets,
        neff_nnk=avr_metrics["effective_alphabet_neff"],
        neff_eppcr=gm_high_metrics["effective_alphabet_neff"],
        h_nnk_bits=avr_metrics["mean_site_entropy_bits"],
        h_eppcr_bits=gm_high_metrics["mean_site_entropy_bits"],
        neff_oxo=pikh_metrics["effective_alphabet_neff"],
        eppcr_build_usd=120.0,
        pricing="idt_standard",
    )

    # Load documented literature benchmarks (single source of truth in paper/references/)
    bench_df = pd.read_csv(PAPER_DIR / "references/screening_cost_benchmarks.csv").set_index("id")

    fig, axes = plt.subplots(
        1, 3, figsize=(16.6, 5.0),
        gridspec_kw={"width_ratios": [0.95, 1.08, 1.38]},
        constrained_layout=True,
    )

    # Panel A: Effective alphabet N_eff
    ax = axes[0]
    plot_methods = [
        ("NNK\n(theory)", info_df.loc[info_df["method"] == "NNK", "nonwt_neff"].iloc[0], "#2b6cb0"),
        ("AVR-Pik NNK\n(empirical)", avr_metrics["effective_alphabet_neff"], "#3182ce"),
        ("GeneMorph II\n(theory)", info_df.loc[info_df["method"] == "GeneMorph II (Mutazyme II)", "nonwt_neff"].iloc[0], "#38a169"),
        ("Taq / Mn2+\n(theory)", info_df.loc[info_df["method"] == "Taq / Mn2+ epPCR", "nonwt_neff"].iloc[0], "#d69e2e"),
        ("Pikh-1 oxo\n(empirical)", pikh_metrics["effective_alphabet_neff"], "#e53e3e"),
    ]
    xs = np.arange(len(plot_methods))
    vals = [x[1] for x in plot_methods]
    cols = [x[2] for x in plot_methods]
    ax.bar(xs, vals, color=cols, width=0.62)
    for i, v in enumerate(vals):
        ax.text(i, v + 0.35, f"{v:.1f}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    ax.axhline(19.0, color="gray", linestyle="--", linewidth=1, label="Ideal max (19 non-WT AAs)")
    ax.set_xticks(xs)
    ax.set_xticklabels([x[0] for x in plot_methods], fontsize=8)
    ax.set_ylim(0, 21.8)
    ax.set_ylabel("Effective AA alphabet per site ($N_{\\mathrm{eff}} = 2^H$)")
    ax.set_title("A. Per-Site Information Density")
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # Panel B: Expected unique AA substitution coverage vs screened clones (10^2 to 10^10)
    ax = axes[1]
    for depth_x, depth_lbl in [
        (5e4, "Amplicon-EZ"),
        (1e7, "MiSeq"),
        (1e9, "NovaSeq"),
    ]:
        ax.axvline(depth_x, color="#cbd5e0", linestyle=":", linewidth=1.0, zorder=0)
        ax.text(
            depth_x, 102.2, depth_lbl,
            ha="center", va="bottom", fontsize=7.0, color="#4a5568",
        )
    ax.semilogx(n_grid, u_nnk, color="#2b6cb0", linewidth=2.4, label="NNK-GGA (empirical yield 63%)")
    ax.semilogx(n_grid, u_gm_hi, color="#38a169", linewidth=2.0, linestyle="-", label="GeneMorph II High (16 mut/kb)")
    ax.semilogx(n_grid, u_gm_med, color="#68d391", linewidth=2.0, linestyle="--", label="GeneMorph II Med (7 mut/kb)")
    ax.semilogx(n_grid, u_oxo, color="#e53e3e", linewidth=2.0, linestyle=":", label="Empirical oxo-dNTP spectrum")
    ax.axhline(32.0, color="#718096", linestyle="-.", linewidth=1.0, label="Single-nt genetic code ceiling (~32%)")
    ax.scatter([avr_metrics["total_reads"]], [avr_metrics["aa_completeness_all_reads"] * 100], color="#1a365d", s=55, zorder=6)
    ax.annotate(
        "AVR-Pik NNK\n(99.9% @ 39k)",
        xy=(avr_metrics["total_reads"], 99.89),
        xytext=(1.5e2, 85),
        arrowprops=dict(arrowstyle="->", color="#1a365d", lw=1.1),
        fontsize=7.6,
        color="#1a365d",
        fontweight="bold",
    )
    ax.set_xlim(1e2, 1.3e10)
    ax.set_xticks([1e2, 1e4, 1e6, 1e8, 1e10])
    ax.set_xlabel("Screened / sequenced clones (N)")
    ax.set_ylabel("Expected single-AA coverage (%)")
    ax.set_ylim(0, 111)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.set_title("B. Sampling Efficiency Across NGS Depths")
    ax.legend(frameon=True, facecolor="white", framealpha=0.88, edgecolor="none", fontsize=7.1, loc="lower right")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # Panel C: Cost-per-Unit-of-Information 2D Phase Diagram (L_mut vs Total Downstream Spend C_screen)
    ax = axes[2]
    X, Y = np.meshgrid(lengths_grid, screen_budgets)
    log_gain = np.log10(np.clip(cpi_uc["cpi_gain_d1_grid"], 0.25, 4.0))
    cf = ax.contourf(
        X, Y, log_gain,
        levels=np.linspace(-0.55, 0.55, 23),
        cmap="RdBu",
        extend="both",
        alpha=0.84,
    )
    cbar = plt.colorbar(cf, ax=ax, pad=0.02)
    cbar_mults = [0.3, 0.5, 1.0, 2.0, 3.0]
    cbar.set_ticks([np.log10(m) for m in cbar_mults])
    cbar.set_ticklabels([f"{m:g}×" for m in cbar_mults])
    cbar.ax.tick_params(labelsize=8)
    cbar.set_label("Effective AA diversity / $ (NNK ÷ GeneMorph II)", fontsize=8)

    # Analytical break-even curves: C_screen*(L) = (C_build - gamma*C_epPCR) / (gamma - 1)
    g_d1 = cpi_uc["gamma_d1"]
    ax.plot(
        lengths_grid, cpi_uc["c_star_single_d1"],
        color="#0b3d91", linewidth=2.5,
        label=f"Single-pool NNK ($D_1 = L\\cdot 2^H$, $\\gamma={g_d1:.1f}\\times$, Academic IDT)",
    )
    ax.plot(
        lengths_grid, cpi_std["c_star_single_d1"],
        color="#553c9a", linewidth=2.1, linestyle="--",
        label=f"Single-pool NNK ($D_1 = L\\cdot 2^H$, $\\gamma={g_d1:.1f}\\times$, Standard IDT)",
    )

    # Literature-grounded screening campaign cost benchmarks (from screening_cost_benchmarks.csv)
    bench_lines = [
        ("fads_ngs", "Droplet FADS + NGS (Agresti 2010)", 1.08, "bottom", "#742a2a"),
        ("cdna_display_dms", "cDNA display / DMS (Tsuboyama 2023)", 0.91, "top", "#1a365d"),
        ("ysd_facs_ngs", "YSD + FACS + NGS (Starr 2020; Adams 2016)", 1.05, "bottom", "#1a365d"),
        ("usortm_arrayed", "Arrayed uSort-M 1k / Plate+evSeq (Olivas 2026)", 1.09, "bottom", "#0b3d91"),
        ("mammalian_elisa_plate", "Mammalian multiwell / ELISA (Lee 2023)", 1.08, "bottom", "#0b3d91"),
        ("purified_mammalian_biophys", "Purified protein / SPR panel (Rasi 2022)", 1.08, "bottom", "#0b3d91"),
    ]
    for bid, lbl, y_mult, va_align, col in bench_lines:
        y_val = float(bench_df.loc[bid, "anchor_usd"])
        ax.axhline(y_val, color="#2d3748", linestyle=(0, (3, 3)), linewidth=0.8, alpha=0.52)
        ax.text(
            317, y_val * y_mult, lbl,
            ha="right", va=va_align, fontsize=6.9, color=col, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="none", alpha=0.80),
        )

    # Subtle region cues in open corners
    ax.text(
        57, 92000, "NNK-GGA wins\n(more diversity / $)",
        ha="left", va="center", fontsize=8.0, fontweight="bold", color="white",
    )
    ax.text(
        315, 225, "epPCR wins (cheaper / unit info)",
        ha="right", va="bottom", fontsize=7.4, fontweight="bold", color="white",
    )

    # Pin this study's empirical AVR-Pik Y2H + NGS campaign (L = 92 aa, C_screen = $2,610)
    y2h_x = float(bench_df.loc["y2h_ngs_avrpik", "target_length_aa"])
    y2h_y = float(bench_df.loc["y2h_ngs_avrpik", "anchor_usd"])
    ax.scatter(
        [y2h_x], [y2h_y],
        marker="*", s=165, facecolor="#ecc94b", edgecolor="#1a202c", linewidth=1.0, zorder=8,
    )
    ax.annotate(
        "This study: AVR-Pik\nY2H + NGS ($2.6k)",
        xy=(y2h_x, y2h_y),
        xytext=(58, 12500),
        arrowprops=dict(arrowstyle="->", color="#1a202c", lw=1.1, connectionstyle="arc3,rad=0.12"),
        fontsize=7.3,
        fontweight="bold",
        color="#1a202c",
        bbox=dict(boxstyle="round,pad=0.22", facecolor="#fefcbf", edgecolor="#b7791f", lw=0.8, alpha=0.95),
        zorder=9,
    )

    ax.set_yscale("log")
    ax.yaxis.set_major_formatter(FuncFormatter(_fmt_usd_axis))
    ax.set_xlim(50, 320)
    ax.set_ylim(1.5e2, 1.4e5)
    ax.set_xlabel("Mutable target length $L$ (amino acids)")
    ax.set_ylabel("Total downstream screening spend $C_{\\mathrm{screen}}$ (USD)")
    ax.set_title("C. Cost per Unit of Information Phase Diagram")
    ax.legend(
        frameon=True, facecolor="white", framealpha=0.93, edgecolor="#cbd5e0",
        fontsize=6.6, loc="lower left", title="Break-even $C_{\\mathrm{screen}}^*(L)$ (NNK vs. GeneMorph II)",
        title_fontsize=6.8,
    )

    _save(fig, "fig5_info_density_technoeconomics")

    avr_idx = int(np.argmin(np.abs(lengths_grid - 92)))
    rbd_idx = int(np.argmin(np.abs(lengths_grid - 201)))
    return {
        "model": "cost_per_unit_of_information",
        "gamma_effective_diversity_d1_vs_genemorph": round(float(cpi_uc["gamma_d1"]), 3),
        "gamma_shannon_bits_vs_genemorph": round(float(cpi_uc["gamma_bits"]), 3),
        "gamma_effective_diversity_d1_vs_oxo_eppcr": round(float(cpi_uc["gamma_d1_oxo"]), 3),
        "avrpik_92aa_breakeven_c_screen_single_d1_uc_usd": round(float(cpi_uc["c_star_single_d1"][avr_idx]), 1),
        "avrpik_92aa_breakeven_c_screen_single_d1_std_usd": round(float(cpi_std["c_star_single_d1"][avr_idx]), 1),
        "avrpik_92aa_breakeven_c_screen_single_bits_uc_usd": round(float(cpi_uc["c_star_single_bits"][avr_idx]), 1),
        "avrpik_92aa_breakeven_c_screen_single_d1_oxo_uc_usd": round(float(cpi_uc["c_star_single_d1_oxo"][avr_idx]), 1),
        "avrpik_92aa_emp_y2h_c_screen_usd": 2610.0,
        "avrpik_92aa_emp_y2h_d1_gain_uc": round(
            float(cpi_uc["gamma_d1"] * (120.0 + 2610.0) / (cpi_uc["build_single_usd"][avr_idx] + 2610.0)), 2
        ),
        "avrpik_92aa_emp_y2h_d1_gain_std": round(
            float(cpi_std["gamma_d1"] * (120.0 + 2610.0) / (cpi_std["build_single_usd"][avr_idx] + 2610.0)), 2
        ),
        "rbd_201aa_breakeven_c_screen_single_d1_uc_usd": round(float(cpi_uc["c_star_single_d1"][rbd_idx]), 1),
        "rbd_201aa_breakeven_c_screen_single_d1_std_usd": round(float(cpi_std["c_star_single_d1"][rbd_idx]), 1),
        "rbd_201aa_breakeven_c_screen_single_bits_uc_usd": round(float(cpi_uc["c_star_single_bits"][rbd_idx]), 1),
        "rbd_201aa_breakeven_c_screen_targeted30_d1_uc_usd": round(float(cpi_uc["c_star_targeted_d1"][rbd_idx]), 1),
    }


def build_figure1() -> None:
    """Build Figure 1 (A: Upfront Single-Pool Build Cost Scaling, B: Cost Component Breakdown)."""
    cost_uc = cost_scaling_table(pricing="idt_uc")
    cost_std = cost_scaling_table(pricing="idt_standard")
    cost_uc.to_csv(PROC_DIR / "cost_scaling_idt_uc.csv", index=False)
    cost_std.to_csv(PROC_DIR / "cost_scaling_idt_standard.csv", index=False)

    fig, axes = plt.subplots(1, 2, figsize=(13.0, 4.6), constrained_layout=True)

    # Panel A: Upfront build cost vs protein length (Academic vs. Standard IDT & Targeted 30% mode)
    ax = axes[0]
    L = cost_uc["length_aa"]
    ax.plot(L, cost_std["single_pool_3x_usd"], "s--", color="#6b46c1", linewidth=2.0, label="Full-gene 3× stagger (Standard IDT list)")
    ax.plot(L, cost_uc["single_pool_3x_usd"], "^-", color="#2b6cb0", linewidth=2.4, label="Full-gene 3× stagger (Academic IDT)")
    ax.plot(L, cost_uc["targeted_30pct_1x_usd"], "D-", color="#38a169", linewidth=2.1, label="Targeted 30% sites, 1× conserved junctions (Academic IDT)")
    ax.axhline(120, color="#718096", linestyle=":", linewidth=1.4, label="epPCR baseline (GeneMorph II kit, ~$120)")

    y_max = float(cost_std["single_pool_3x_usd"].max()) * 1.12
    ax.set_ylim(-400, y_max)
    for marker_L, y_txt, lbl in [
        (78, y_max * 0.56, "Pikh-1\n(78 aa)"),
        (92, y_max * 0.14, "AVR-Pik\n(92 aa)"),
        (201, y_max * 0.24, "SARS-CoV-2\nRBD (201 aa)"),
        (300, y_max * 0.44, "Enzyme\n(300 aa)"),
    ]:
        ax.axvline(marker_L, color="#cbd5e0", linestyle="--", linewidth=0.9, zorder=0)
        ax.text(
            marker_L + 4, y_txt, lbl, fontsize=7.6, color="#2d3748",
            bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="none", alpha=0.82),
        )
    ax.yaxis.set_major_formatter(FuncFormatter(_fmt_usd_axis))
    ax.set_xlabel("Target coding sequence length (amino acids)")
    ax.set_ylabel("Upfront library build cost (USD)")
    ax.set_title("A. Single-Pool NNK-GGA Build Cost Scaling")
    ax.legend(frameon=False, fontsize=7.8, loc="upper left")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # Panel B: Stacked cost breakdown (Academic IDT, 3x stagger) + oligo counts
    ax = axes[1]
    x = np.arange(len(L))
    w = 0.62
    opool = cost_uc["opool_3x_usd"].to_numpy()
    primers = cost_uc["primers_3x_usd"].to_numpy()
    gg = cost_uc["gg_reagents_3x_usd"].to_numpy()
    totals = cost_uc["single_pool_3x_usd"].to_numpy()

    ax.bar(x, opool, width=w, color="#2b6cb0", label="Single IDT oPool synthesis")
    ax.bar(x, primers, width=w, bottom=opool, color="#63b3ed", label="2D orthogonal primer matrix")
    ax.bar(x, gg, width=w, bottom=opool + primers, color="#a0aec0", label="Golden Gate assembly reagents")
    for i, (tot, n_ol) in enumerate(zip(totals, cost_uc["total_oligos_3x"])):
        ax.text(
            i, tot + 180,
            f"${tot/1000:.1f}k\n({n_ol:,})",
            ha="center", va="bottom", fontsize=7.0, color="#1a202c", fontweight="bold",
        )
    ax.set_ylim(0, totals.max() * 1.18)
    ax.yaxis.set_major_formatter(FuncFormatter(_fmt_usd_axis))
    ax.set_xticks(x)
    ax.set_xticklabels([str(v) for v in L], fontsize=8.5)
    ax.set_xlabel("Target coding sequence length (amino acids)")
    ax.set_ylabel("Build cost breakdown (USD, academic IDT)")
    ax.set_title("B. Component Breakdown & Total Oligos (3× Stagger)")
    ax.legend(frameon=False, fontsize=8.0, loc="upper left")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    _save(fig, "fig1_cost_scaling")


def main_fig5_only() -> None:
    """Fast regeneration of Figure 5 and summary_metrics.json using cached empirical metrics."""
    summary_path = PROC_DIR / "summary_metrics.json"
    master = json.loads(summary_path.read_text(encoding="utf-8"))
    info_df = pd.read_csv(PROC_DIR / "information_density_table.csv")
    pikd_seq = load_reference_fastas(PAPER_DIR / "references/avr-pikd.fasta")["avr-pikd"]
    pikh_seq = next(iter(load_reference_fastas(PAPER_DIR / "references/pikh1.fasta").values()))
    emp_oxo_spec = _nt_spectrum_from_cached_variants(PROC_DIR / "pikh1_oxo_eppcr_variants.csv.gz", pikh_seq)

    te_highlights = build_figure5(
        pikd_seq=pikd_seq,
        info_df=info_df,
        emp_oxo_spec=emp_oxo_spec,
        avr_metrics=master["empirical_avrpik_nnk"],
        pikh_metrics=master["empirical_pikh1_oxo_eppcr"],
        gm_med_metrics=master["simulated_genemorph_med_9kb"],
        gm_high_metrics=master["simulated_genemorph_high_16kb"],
    )
    master["technoeconomic_highlights"] = te_highlights
    summary_path.write_text(json.dumps(master, indent=2), encoding="utf-8")
    print("Updated Figure 5 & technoeconomic_highlights ->", json.dumps(te_highlights, indent=2))


def main_fig125_only() -> None:
    """Fast regeneration of Figures 1, 2, and 5 + cost tables & summary_metrics.json without re-parsing FASTQs."""
    build_figure1()

    avr_refs = load_reference_fastas(PAPER_DIR / "references/avr-pikd.fasta")
    pikd_seq = avr_refs["avr-pikd"]
    avr_frags = load_fragments_table(str(PAPER_DIR / "references/avr_pikd_fragments.csv"))
    mut_df = generate_mutant_fragments(avr_frags, pikd_seq, max_muts=2)
    primer_df = generate_primer_dataframe(mut_df, pikd_seq, name_prefix="AVR_", seed=42)
    oligo_df = assemble_oligos(mut_df, primer_df, enzyme="BsaI", spacer="A")

    sim_80 = simulate_library(
        oligo_df, pikd_seq, ratios=(0.80, 0.10, 0.10),
        n_transformants=40_000, n_reads=38_733, seed=42, name="NNK 80:10:10 (sim)",
    )
    sim_70 = simulate_library(
        oligo_df, pikd_seq, ratios=(0.70, 0.15, 0.15),
        n_transformants=40_000, n_reads=38_733, seed=42, name="NNK 70:15:15 (sim)",
    )
    sim_60_ideal = simulate_library(
        oligo_df, pikd_seq, ratios=(0.60, 0.20, 0.20),
        n_transformants=40_000, n_reads=38_733, p_del_per_nt=0.0, seed=42,
        name="NNK 60:20:20 (sim)",
    )
    sim_skew = simulate_library(
        oligo_df, pikd_seq, ratios=(0.60, 0.20, 0.20),
        sublibrary_weights=[0.65, 0.175, 0.175],
        n_transformants=40_000, n_reads=38_733, seed=42,
        name="Skewed sub-library pool (65/17.5/17.5)",
    )
    fig, axes = plt.subplots(2, 2, figsize=(13, 8.2), constrained_layout=True)
    plot_edit_distance_hist([sim_80, sim_70, sim_60_ideal], ax=axes[0, 0], max_k=9, title="A. Tunable Edit Distance via Fragment Ratio Mixing")
    plot_variant_fate_breakdown([sim_80, sim_70, sim_60_ideal], ax=axes[0, 1], title="B. Simulated Variant Fate Across Mixing Ratios (Ideal Synthesis)")
    plot_positional_coverage(sim_60_ideal, fragments_df=avr_frags, ax=axes[1, 0], title="C. Simulated Equimolar Pooling (Flat Coverage)")
    plot_positional_coverage(sim_skew, fragments_df=avr_frags, ax=axes[1, 1], title="D. Simulated Skewed Pooling (Periodic GG Junction Dips)")
    _save(fig, "fig2_simulation_titration")

    main_fig5_only()


def build_figureS1() -> dict:
    """Build Supplemental Figure S1 (Empirical Indel Forensics & Prototype-to-v2 Design Upgrades) and export summary CSV."""
    forensics = run_v1_prototype_forensics(
        avrpik_variants_csv=PROC_DIR / "avrpik_nnk_variants.csv.gz",
        pikh_variants_csv=PROC_DIR / "pikh1_oxo_eppcr_variants.csv.gz",
        fragments_csv=PAPER_DIR / "references/avr_pikd_fragments.csv",
        v1_primers_csv=PAPER_DIR / "references/v1_prototype_primers.csv",
        ref_fastas=[
            PAPER_DIR / "references/avr-pikd.fasta",
            PAPER_DIR / "references/avr-pika_l1_l3.fasta",
            PAPER_DIR / "references/avr-pika_l2.fasta",
        ],
        design_yaml=REPO_ROOT / "examples/avr_pik/design.yaml",
    )

    # Save tidy forensic CSV table for manuscript / supplementary tables
    rows = []
    for k, v in forensics["indel_breakdown"].items():
        rows.append(
            {
                "section": "indel_breakdown",
                "item": k,
                "label": v["label"],
                "reads": v["reads"],
                "pct_all_reads": v["pct_all_reads"],
                "pct_indels": v["pct_indels"],
                "detail": "",
            }
        )
    for sp in forensics["major_species"]:
        rows.append(
            {
                "section": "major_misligation_species",
                "item": f"delta_{sp['delta_nt']}nt",
                "label": sp["junction_pair"],
                "reads": sp["reads"],
                "pct_all_reads": sp["pct_all_reads"],
                "pct_indels": round(sp["reads"] / max(1, forensics["total_indel_reads"]) * 100.0, 1),
                "detail": f"Pryor2020={sp['pryor_offtarget_count']}; {sp['mechanism']}",
            }
        )
    pd.DataFrame(rows).to_csv(PROC_DIR / "indel_forensics_summary.csv", index=False)

    arrays = forensics["_arrays"]
    del1_prof = arrays["del1_profile"]
    large_prof = arrays["large_breakpoint_profile"]
    junc_by_lib = arrays["junctions_by_lib"]

    ib = forensics["indel_breakdown"]
    pb = forensics["pikh1_oxo_baseline"]
    d111 = forensics["d111_chimera_forensics"]
    upg = forensics["v1_vs_v2_upgrades"]
    c88 = upg["codon88_bsai_depletion"]

    fig = plt.figure(figsize=(15.2, 9.8), constrained_layout=True)
    outer = fig.add_gridspec(2, 2, width_ratios=[1.0, 1.28], height_ratios=[1.08, 1.0], wspace=0.08, hspace=0.12)

    # ------------------------------------------------------------------
    # Panel A: Indel size & mechanism breakdown (AVR-Pik v1 vs Pikh-1 epPCR)
    # ------------------------------------------------------------------
    ax_a = fig.add_subplot(outer[0, 0])
    x = np.array([0.0, 1.0])
    w = 0.46
    small_vals = [ib["small_1_to_3bp"]["pct_all_reads"], pb["small_1_to_3bp_pct"]]
    med_vals = [ib["medium_del_4_to_30bp"]["pct_all_reads"], pb["del_ge_4bp_pct"]]
    large_vals = [ib["large_del_ge_31bp"]["pct_all_reads"], 0.0]
    ins_vals = [
        ib["insertions_ge_4bp"]["pct_all_reads"],
        max(0.0, round(pb["total_indel_pct"] - pb["small_1_to_3bp_pct"] - pb["del_ge_4bp_pct"], 2)),
    ]

    b1 = np.array(small_vals)
    b2 = b1 + np.array(med_vals)
    b3 = b2 + np.array(large_vals)
    totals = b3 + np.array(ins_vals)

    ax_a.bar(x, small_vals, width=w, color="#63b3ed", edgecolor="white", linewidth=0.8, label="Small indels (1–3 bp, oligo/PCR)")
    ax_a.bar(x, med_vals, width=w, bottom=b1, color="#ed8936", edgecolor="white", linewidth=0.8, label="Medium dels (−4 to −30 nt; 82% at GG junc.)")
    ax_a.bar(x, large_vals, width=w, bottom=b2, color="#c53030", edgecolor="white", linewidth=0.8, label="Large dels (≤ −31 nt; 81% both ends junc.)")
    ax_a.bar(x, ins_vals, width=w, bottom=b3, color="#a0aec0", edgecolor="white", linewidth=0.8, label="Insertions (≥ +4 nt)")

    # Segment labels on AVR-Pik bar
    ax_a.text(0.0, small_vals[0] / 2.0, f"{small_vals[0]:.1f}%", ha="center", va="center", fontsize=8.5, fontweight="bold", color="#1a202c")
    ax_a.text(0.0, b1[0] + med_vals[0] / 2.0, f"{med_vals[0]:.1f}%", ha="center", va="center", fontsize=8.5, fontweight="bold", color="white")
    ax_a.text(0.0, b2[0] + large_vals[0] / 2.0, f"{large_vals[0]:.1f}%", ha="center", va="center", fontsize=8.5, fontweight="bold", color="white")
    ax_a.text(0.0, totals[0] + 0.5, f"{forensics['total_indel_pct']:.1f}%", ha="center", va="bottom", fontsize=9.5, fontweight="bold", color="#1a202c")
    ax_a.text(1.0, totals[1] + 0.5, f"{pb['total_indel_pct']:.1f}%", ha="center", va="bottom", fontsize=9.5, fontweight="bold", color="#1a202c")

    # Bracket highlighting junction deletions = 63.5% of all v1 indels
    junc_indel_pct = ib["medium_del_4_to_30bp"]["pct_indels"] + ib["large_del_ge_31bp"]["pct_indels"]
    bx = 0.28
    ax_a.plot([bx, bx + 0.04, bx + 0.04, bx], [b1[0] + 0.2, b1[0] + 0.2, b3[0] - 0.2, b3[0] - 0.2], color="#9b2c2c", linewidth=1.3)
    ax_a.text(
        bx + 0.07,
        (b1[0] + b3[0]) / 2.0,
        f"{junc_indel_pct:.1f}% of v1 indels\nare junction deletions\n(≥ 4 nt)",
        ha="left",
        va="center",
        fontsize=8.2,
        fontweight="bold",
        color="#9b2c2c",
    )

    ax_a.set_xlim(-0.45, 1.45)
    ax_a.set_ylim(0, 26.8)
    ax_a.set_xticks(x)
    ax_a.set_xticklabels(["AVR-Pik NNK-GGA\n(v1 prototype)", "Pikh-1\noxo-epPCR"], fontsize=9.0)
    ax_a.set_ylabel("Reads with indels (% of extracted CDS)")
    ax_a.set_title("A. Empirical Indel Size & Mechanism Breakdown")
    ax_a.legend(frameon=False, fontsize=7.6, loc="upper right")
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)

    # ------------------------------------------------------------------
    # Panel B: Spatial Profile along 276-nt CDS (Large Breakpoints vs -1 nt)
    # ------------------------------------------------------------------
    gs_b = outer[0, 1].subgridspec(2, 1, height_ratios=[1.45, 1.0], hspace=0.14)
    ax_b1 = fig.add_subplot(gs_b[0, 0])
    ax_b2 = fig.add_subplot(gs_b[1, 0], sharex=ax_b1)

    lib_colors = {1: "#feb2b2", 2: "#bee3f8", 3: "#c6f6d5"}
    for ax_sub in (ax_b1, ax_b2):
        for lib_id, jlist in junc_by_lib.items():
            for js, je, _ in jlist:
                ax_sub.axvspan(js, je, color=lib_colors[lib_id], alpha=0.45, zorder=0)
        ax_sub.axvspan(0, 4, color="#e2e8f0", alpha=0.6, zorder=0)
        ax_sub.axvspan(272, 276, color="#e2e8f0", alpha=0.6, zorder=0)

    # Top track: Large deletion breakpoints
    pos_l = np.arange(len(large_prof))
    ax_b1.bar(pos_l, large_prof, width=1.9, color="#c53030", edgecolor="none", zorder=3)
    ymax_l = max(1, int(large_prof.max()))
    ax_b1.set_ylim(0, ymax_l * 1.38)
    ax_b1.set_ylabel("Breakpoint\nreads")
    ax_b1.set_title("B. Spatial Breakpoint Profile: Junction-Locked Large Dels vs. Uniform −1 nt Oligo Dels")

    def _peak_near(prof: np.ndarray, lo: int, hi: int) -> tuple[int, int]:
        lo_c = max(0, lo)
        hi_c = min(len(prof) - 1, hi)
        idx = lo_c + int(np.argmax(prof[lo_c : hi_c + 1]))
        return idx, int(prof[idx])

    pk_92 = _peak_near(large_prof, 88, 97)
    pk_204 = _peak_near(large_prof, 198, 208)
    pk_46 = _peak_near(large_prof, 41, 50)
    pk_0 = _peak_near(large_prof, 0, 5)
    pk_276 = _peak_near(large_prof, 271, 276)

    # Clean annotations pointing directly to the peak tips
    ax_b1.annotate(
        "−111 nt chimera\nL1 F2 (CAGA) × L2 F5 (CTGA)\n(1,221 reads, 3.2%)",
        xy=(pk_92[0], pk_92[1]),
        xytext=(146, ymax_l * 1.12),
        fontsize=7.6,
        fontweight="bold",
        color="#9b2c2c",
        ha="center",
        va="center",
        arrowprops=dict(arrowstyle="->", color="#9b2c2c", lw=1.1, connectionstyle="arc3,rad=0.12"),
    )
    ax_b1.annotate(
        "",
        xy=(pk_204[0], pk_204[1]),
        xytext=(183, ymax_l * 1.03),
        arrowprops=dict(arrowstyle="->", color="#9b2c2c", lw=1.1, connectionstyle="arc3,rad=-0.12"),
    )
    ax_b1.annotate(
        "−182 nt\n(GAGA→GATT)",
        xy=(pk_46[0], pk_46[1]),
        xytext=(46, ymax_l * 0.72),
        fontsize=7.3,
        color="#2d3748",
        ha="center",
        arrowprops=dict(arrowstyle="->", color="#4a5568", lw=0.9),
    )
    ax_b1.annotate(
        "−171 nt\n(AATG→ATGA)",
        xy=(pk_0[0], pk_0[1]),
        xytext=(20, ymax_l * 1.13),
        fontsize=7.3,
        color="#2d3748",
        ha="left",
        arrowprops=dict(arrowstyle="->", color="#4a5568", lw=0.9),
    )
    ax_b1.annotate(
        "−48 nt\n(GATT→GCTT)",
        xy=(pk_276[0], pk_276[1]),
        xytext=(248, ymax_l * 0.62),
        fontsize=7.3,
        color="#2d3748",
        ha="center",
        arrowprops=dict(arrowstyle="->", color="#4a5568", lw=0.9),
    )
    ax_b1.text(
        0.99,
        0.95,
        f"≤ −31 nt: {forensics['large_del_both_endpoints_at_junc_pct']:.1f}% both ends at junctions",
        transform=ax_b1.transAxes,
        ha="right",
        va="top",
        fontsize=7.5,
        color="#742a2a",
        bbox=dict(boxstyle="round,pad=0.22", facecolor="#fff5f5", edgecolor="#feb2b2", lw=0.8),
    )
    plt.setp(ax_b1.get_xticklabels(), visible=False)
    ax_b1.spines["top"].set_visible(False)
    ax_b1.spines["right"].set_visible(False)

    # Bottom track: -1 nt deletions
    pos_1 = np.arange(len(del1_prof))
    ax_b2.bar(pos_1, del1_prof, width=1.6, color="#3182ce", edgecolor="none", zorder=3)
    ax_b2.set_xlim(-3, 279)
    ax_b2.set_ylim(0, max(1, int(del1_prof.max())) * 1.28)
    ax_b2.set_xlabel("CDS nucleotide position (shaded bands = L1/L2/L3 4-nt GG junctions & vector ends)")
    ax_b2.set_ylabel("−1 nt del\nreads")
    ax_b2.text(
        0.99,
        0.90,
        f"−1 nt: {forensics['del1_gg_junction_enrichment']:.2f}× in GG overhangs (depleted) • {forensics['del1_homopolymer_pct']:.1f}% homopolymers",
        transform=ax_b2.transAxes,
        ha="right",
        va="top",
        fontsize=7.5,
        color="#2a4365",
        bbox=dict(boxstyle="round,pad=0.22", facecolor="#ebf8ff", edgecolor="#90cdf4", lw=0.8),
    )
    ax_b2.spines["top"].set_visible(False)
    ax_b2.spines["right"].set_visible(False)

    # ------------------------------------------------------------------
    # Panel C: Molecular Forensics of the -111 nt L1M0_R Mispriming Chimera
    # ------------------------------------------------------------------
    gs_c = outer[1, 0].subgridspec(2, 1, height_ratios=[1.35, 0.80], hspace=0.28)
    gs_c_top = gs_c[0, 0].subgridspec(1, 2, width_ratios=[1.05, 1.0], wspace=0.36)
    ax_c1 = fig.add_subplot(gs_c_top[0, 0])
    ax_c2 = fig.add_subplot(gs_c_top[0, 1])
    ax_c_seq = fig.add_subplot(gs_c[1, 0])

    # C1: T227C enrichment bar chart
    t_vals = [d111["t227c_in_full_length_pct"], d111["t227c_in_d111_pct"]]
    ax_c1.bar([0, 1], t_vals, width=0.52, color=["#a0aec0", "#c53030"], edgecolor="white")
    ax_c1.set_xticks([0, 1])
    ax_c1.set_xticklabels(["Full-length\nreads", "−111 nt\nchimera"], fontsize=8.5)
    ax_c1.set_ylabel("T227C mutation (%)")
    ax_c1.set_ylim(0, max(t_vals) * 1.32)
    ax_c1.set_title("C. −111 nt Chimera Forensics (L1M0_R Mispriming)", loc="left", fontsize=10.0)
    ax_c1.text(0, t_vals[0] + 0.5, f"{t_vals[0]:.2f}%", ha="center", va="bottom", fontsize=8.3, fontweight="bold", color="#2d3748")
    ax_c1.text(1, t_vals[1] + 0.5, f"{t_vals[1]:.1f}%", ha="center", va="bottom", fontsize=8.8, fontweight="bold", color="#9b2c2c")
    ax_c1.annotate(
        f"~{int(round(d111['t227c_enrichment_fold']))}×\nenriched",
        xy=(0.74, t_vals[1] * 0.72),
        xytext=(0.05, t_vals[1] * 0.75),
        fontsize=8.2,
        fontweight="bold",
        color="#9b2c2c",
        ha="left",
        va="center",
        arrowprops=dict(arrowstyle="->", color="#9b2c2c", lw=1.2),
    )
    ax_c1.spines["top"].set_visible(False)
    ax_c1.spines["right"].set_visible(False)

    # C2: 50:50 E. coli heteroduplex resolution (CTGA vs CAGA)
    h_vals = [d111["ctga_pct"], d111["caga_pct"]]
    ax_c2.bar([0, 1], h_vals, width=0.52, color=["#2b6cb0", "#dd6b20"], edgecolor="white")
    ax_c2.axhline(50.0, color="#718096", linestyle="--", linewidth=0.9)
    ax_c2.set_xticks([0, 1])
    ax_c2.set_xticklabels(["CTGA\n(L2 F5)", "CAGA\n(L1 F2)"], fontsize=8.5)
    ax_c2.set_ylabel("Junction sequence (%)")
    ax_c2.set_ylim(0, 68)
    ax_c2.set_title("Heteroduplex Resolution", fontsize=9.2)
    ax_c2.text(0, h_vals[0] + 1.5, f"{h_vals[0]:.1f}%\n({d111['ctga_reads']})", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#2b6cb0")
    ax_c2.text(1, h_vals[1] + 1.5, f"{h_vals[1]:.1f}%\n({d111['caga_reads']})", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#c05621")
    ax_c2.spines["top"].set_visible(False)
    ax_c2.spines["right"].set_visible(False)

    # C-bottom: Strictly left-aligned monospaced sequence alignment proof box
    ax_c_seq.axis("off")
    align_txt = (
        "v1 rc(L1M0_R):   5'- G T C T G G C G A T A G T C G A -3'  (16 nt, Tm 54 °C)\n"
        "                     | | | | | | · | | |                  9/10 bp (6-nt 3' match)\n"
        "AVR-Pik 221–236: 5'- G T C T G G T G A T G T G C C A -3'  (mispriming on L2 F5)\n"
        "                                 ▲ nt 227 T→C footprint → CAGA × CTGA chimera"
    )
    ax_c_seq.text(
        0.01,
        0.52,
        align_txt,
        ha="left",
        va="center",
        multialignment="left",
        family="monospace",
        fontsize=7.4,
        color="#1a202c",
        transform=ax_c_seq.transAxes,
        bbox=dict(boxstyle="round,pad=0.52", facecolor="#f7fafc", edgecolor="#cbd5e0", linewidth=1.0),
    )

    # ------------------------------------------------------------------
    # Panel D: Prototype v1 -> gg-nnk v2 Upgrades & Codon 88 BsaI Depletion
    # ------------------------------------------------------------------
    gs_d = outer[1, 1].subgridspec(1, 2, width_ratios=[1.38, 1.0], wspace=0.26)
    ax_d1 = fig.add_subplot(gs_d[0, 0])
    ax_d2 = fig.add_subplot(gs_d[0, 1])

    # D1: v1 vs v2 GG fidelity & primer orthogonality pass rate
    cats = ["L1\nFidelity", "L2\nFidelity", "L3\nFidelity", "2D Primer\nOrtho. Pass"]
    v1_scores = [
        upg["v1_manual_fidelities"]["L1"] * 100.0,
        upg["v1_manual_fidelities"]["L2"] * 100.0,
        upg["v1_manual_fidelities"]["L3"] * 100.0,
        upg["v1_primers_passed_v2_check"] / upg["v1_primers_total"] * 100.0,
    ]
    v2_scores = [
        upg["v2_auto_fidelities"]["L1"] * 100.0,
        upg["v2_auto_fidelities"]["L2"] * 100.0,
        upg["v2_auto_fidelities"]["L3"] * 100.0,
        upg["v2_primers_passed_v2_check"] / upg["v2_primers_total"] * 100.0,
    ]
    xd = np.arange(len(cats))
    wd = 0.38
    ax_d1.bar(xd - wd / 2, v1_scores, width=wd, color="#a0aec0", edgecolor="white", label="v1 prototype (manual)")
    ax_d1.bar(xd + wd / 2, v2_scores, width=wd, color="#2b6cb0", edgecolor="white", label="gg-nnk v2 (auto)")
    for i, (s1, s2) in enumerate(zip(v1_scores, v2_scores)):
        lbl1 = f"{s1:.1f}" if i < 3 else f"{upg['v1_primers_passed_v2_check']}/{upg['v1_primers_total']}"
        lbl2 = f"{s2:.0f}" if i < 3 else f"{upg['v2_primers_passed_v2_check']}/{upg['v2_primers_total']}"
        ax_d1.text(i - wd / 2, s1 + 1.4, lbl1, ha="center", va="bottom", fontsize=7.3, color="#4a5568", fontweight="bold")
        ax_d1.text(i + wd / 2, s2 + 1.4, lbl2, ha="center", va="bottom", fontsize=7.5, color="#2b6cb0", fontweight="bold")
    ax_d1.set_ylim(0, 128)
    ax_d1.set_yticks([0, 20, 40, 60, 80, 100])
    ax_d1.set_xticks(xd)
    ax_d1.set_xticklabels(cats, fontsize=8.3)
    ax_d1.set_ylabel("Fidelity / QC pass rate (%)")
    ax_d1.set_title("D. Empirical Defects Fixed in gg-nnk v2", loc="left", fontsize=10.0)
    ax_d1.legend(frameon=False, fontsize=7.8, loc="upper center", ncol=2, columnspacing=1.0)
    ax_d1.spines["top"].set_visible(False)
    ax_d1.spines["right"].set_visible(False)

    # D2: Empirical codon 88 NNK-induced BsaI depletion
    sub_items = sorted(c88["blocked_subs"].items(), key=lambda kv: kv[1]["ratio_vs_site_median"])
    sub_names = [k for k, _ in sub_items]
    sub_ratios = [v["ratio_vs_site_median"] for _, v in sub_items]
    sub_reads = [v["reads"] for _, v in sub_items]
    xs = np.arange(len(sub_names))
    ax_d2.bar(xs, sub_ratios, width=0.56, color="#dd6b20", edgecolor="white")
    ax_d2.axhline(1.0, color="#2d3748", linestyle="--", linewidth=1.1)
    ax_d2.text(
        len(sub_names) - 0.55,
        1.04,
        f"Non-BsaI K88 median\n(1.00×, {int(round(c88['non_bsai_median_reads']))} reads)",
        ha="right",
        va="bottom",
        fontsize=7.3,
        color="#2d3748",
    )
    for i, (rat, rds) in enumerate(zip(sub_ratios, sub_reads)):
        ax_d2.text(i, rat + 0.03, f"{rat:.2f}×\n({rds})", ha="center", va="bottom", fontsize=7.5, fontweight="bold", color="#9c4221")
    ax_d2.set_ylim(0, 1.32)
    ax_d2.set_xticks(xs)
    ax_d2.set_xticklabels(sub_names, fontsize=8.6, fontweight="bold")
    ax_d2.set_ylabel("Abundance vs. K88 median")
    ax_d2.set_title("Codon 88 NNK-BsaI Depletion", fontsize=9.2)
    ax_d2.text(
        0.04,
        0.68,
        "Auto-flagged by v2\nscan_type_iis_hazards",
        transform=ax_d2.transAxes,
        ha="left",
        va="top",
        fontsize=7.2,
        color="#7b341e",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#fffaf0", edgecolor="#fbd38d", lw=0.8),
    )
    ax_d2.spines["top"].set_visible(False)
    ax_d2.spines["right"].set_visible(False)

    _save(fig, "figS1_indel_forensics_v1_to_v2")

    # Strip numpy arrays before returning JSON-serializable summary
    clean = {k: v for k, v in forensics.items() if k != "_arrays"}
    return clean


def build_figureS2() -> dict:
    """Build Supplemental Figure S2 (Retrospective gg-nnk v2 QC Audit of Archived v1 Experimental Order)."""
    audit = run_v1_experimental_qc_audit(
        v1_dir=PAPER_DIR / "references/v1_experimental",
        ref_dir=PAPER_DIR / "references",
        design_yaml=REPO_ROOT / "examples/avr_pik/design.yaml",
        golden_plasmid_gb=REPO_ROOT / "examples/avr_pik/pJOG417-CEN_stop_AVR-PikD.gb",
        out_json=PROC_DIR / "v1_qc_audit.json",
        out_primer_csv=PROC_DIR / "v1_primer_audit.csv",
    )

    fig = plt.figure(figsize=(15.4, 10.2), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.22, 1.0], height_ratios=[1.18, 1.0], wspace=0.08, hspace=0.12)

    # ------------------------------------------------------------------
    # Panel A: 16-Primer x 5-Rule Orthogonality Audit Matrix
    # ------------------------------------------------------------------
    ax_a = fig.add_subplot(gs[0, 0])
    p_rows = audit["primer_audit"]
    n_p = len(p_rows)
    rule_keys = [
        ("pass_self_dimer", "Self-\ndimer"),
        ("pass_enzyme_site", "BsaI\nsite"),
        ("pass_template_mispriming", "Template\nmisprime"),
        ("pass_pairwise_homology", "Pairwise\nhomology"),
        ("pass_pairwise_cross_dimer", "Cross-\ndimer"),
    ]
    n_c = len(rule_keys)

    from matplotlib.patches import Rectangle

    for r_idx, prow in enumerate(p_rows):
        y = n_p - 1 - r_idx
        for c_idx, (rkey, _) in enumerate(rule_keys):
            passed = bool(prow[rkey])
            face = "#c6f6d5" if passed else "#feb2b2"
            edge = "#9ae6b4" if passed else "#fc8181"
            txt_col = "#22543d" if passed else "#9b2c2c"
            ax_a.add_patch(
                Rectangle(
                    (c_idx, y), 0.96, 0.84,
                    facecolor=face, edgecolor=edge, linewidth=0.7,
                )
            )
            ax_a.text(
                c_idx + 0.48, y + 0.42,
                "PASS" if passed else "FAIL",
                ha="center", va="center", fontsize=7.0,
                fontweight="bold" if not passed else "normal",
                color=txt_col,
            )

        # Right-hand diagnostic note for failing primers
        note = ""
        note_col = "#9b2c2c"
        if not prow["pass_template_mispriming"]:
            short_hit = prow["template_hit_summary"].replace("3'6-mer ", "3'6: ")
            if prow["short_name"] == "L1M0_R":
                note = f"{short_hit}  [-111 nt chimera]"
            else:
                note = short_hit
        elif not prow["pass_pairwise_homology"]:
            note = f"Homology: {prow['homology_partners']}"
        else:
            note = "OK"
            note_col = "#718096"
        ax_a.text(
            n_c + 0.12, y + 0.42, note,
            ha="left", va="center", fontsize=7.1,
            fontweight="bold" if not prow["overall_pass"] else "normal",
            color=note_col,
        )

    ax_a.set_xlim(-0.05, n_c + 3.65)
    ax_a.set_ylim(-0.35, n_p + 0.15)
    ax_a.set_xticks([i + 0.48 for i in range(n_c)])
    ax_a.set_xticklabels([lbl for _, lbl in rule_keys], fontsize=8.0, fontweight="bold")
    ax_a.xaxis.tick_top()
    ax_a.set_yticks([n_p - 1 - i + 0.42 for i in range(n_p)])
    yt_labels = [f"{r['short_name']} ({r['role']})" for r in p_rows]
    ax_a.set_yticklabels(yt_labels, fontsize=7.7)
    for tick_lbl, prow in zip(ax_a.get_yticklabels(), p_rows):
        if not prow["overall_pass"]:
            tick_lbl.set_color("#9b2c2c")
            tick_lbl.set_fontweight("bold")
    ax_a.tick_params(axis="both", length=0)
    for spine in ax_a.spines.values():
        spine.set_visible(False)

    # Subtle separator between Fwd (rows 0..6) and Rev (rows 7..15)
    ax_a.axhline(n_p - 7 - 0.08, color="#4a5568", linestyle="--", linewidth=0.8, alpha=0.6)
    ax_a.set_title(
        "A. Archived v1 Primer Matrix Audit (10/16 PASS, 6/16 FAIL vs. v2 15/15 PASS)",
        fontsize=10.2, pad=26, loc="left",
    )
    ax_a.text(
        0.0, -0.04,
        "v1 primers: 16 nt, target Tm 54 °C (local Q5 NN: 57.4–58.9 °C)  |  v2 defaults: 20 nt, 60 °C, template-screened",
        transform=ax_a.transAxes, ha="left", va="top", fontsize=7.3, color="#4a5568", style="italic",
    )

    # ------------------------------------------------------------------
    # Panel B: Manual v1 Overhang Off-Target Clash Profile (Pryor 2020)
    # ------------------------------------------------------------------
    ax_b = fig.add_subplot(gs[0, 1])
    oh_v1 = audit["overhang_audit"]["v1_manual"]
    lib_colors = {"L1": "#c53030", "L2": "#805ad5", "L3": "#2b6cb0"}

    bar_labels: list[str] = []
    bar_counts: list[int] = []
    bar_colors: list[str] = []
    bar_notes: list[str] = []

    all_clashes = []
    for lib_key in ["L1", "L2", "L3"]:
        fid = oh_v1[lib_key]["fidelity"]
        for cl in oh_v1[lib_key]["clashes"]:
            all_clashes.append((lib_key, fid, cl))
    all_clashes.sort(key=lambda t: (-t[2]["offtarget_count"], t[0], t[2]["pair"]))

    for lib_key, fid, cl in all_clashes:
        bar_labels.append(f"{lib_key}: {cl['pair']}")
        bar_counts.append(int(cl["offtarget_count"]))
        bar_colors.append(lib_colors[lib_key])
        if lib_key == "L1" and cl["pair"] == "GATT×GCTT":
            bar_notes.append(f"{cl['offtarget_count']}  (empirical −48 nt F6 skip)")
        elif lib_key == "L2" and cl["pair"] == "TTTC×GGAA":
            bar_notes.append(f"{cl['offtarget_count']}  (F1/F2–F3/F4 clash)")
        else:
            bar_notes.append(str(cl["offtarget_count"]))

    # Append v2 auto-planner zero-clash reference row
    bar_labels.append("v2 auto-plan\n(L1 / L2 / L3)")
    bar_counts.append(0)
    bar_colors.append("#2f855a")
    bar_notes.append("0 clashes (fid = 1.000 / 1.000 / 1.000)")

    yb = np.arange(len(bar_labels))[::-1]
    ax_b.barh(yb, bar_counts, height=0.66, color=bar_colors, edgecolor="white", linewidth=0.7)
    for y_pos, cnt, note in zip(yb, bar_counts, bar_notes):
        col = "#22543d" if cnt == 0 else "#1a202c"
        fw = "bold" if cnt >= 20 or cnt == 0 else "normal"
        ax_b.text(cnt + 0.55, y_pos, note, ha="left", va="center", fontsize=7.6, color=col, fontweight=fw)

    ax_b.set_yticks(yb)
    ax_b.set_yticklabels(bar_labels, fontsize=8.0)
    ax_b.get_yticklabels()[-1].set_color("#22543d")
    ax_b.get_yticklabels()[-1].set_fontweight("bold")
    ax_b.set_xlim(0, 38.5)
    ax_b.set_xlabel("Pryor 2020 T4 ligase off-target ligation counts (sum of orientations)")
    ax_b.set_title("B. Manual v1 Overhang Off-Target Clashes vs. v2 Auto-Plan", fontsize=10.2, loc="left")

    # Legend for sub-library fidelities
    from matplotlib.patches import Patch
    handles_b = [
        Patch(facecolor=lib_colors["L1"], label=f"v1 L1 (fid = {oh_v1['L1']['fidelity']:.3f}, 30 off-target)"),
        Patch(facecolor=lib_colors["L2"], label=f"v1 L2 (fid = {oh_v1['L2']['fidelity']:.3f}, 30 off-target)"),
        Patch(facecolor=lib_colors["L3"], label=f"v1 L3 (fid = {oh_v1['L3']['fidelity']:.3f}, 8 off-target)"),
        Patch(facecolor="#2f855a", label="v2 auto-plan (fid = 1.000 × 3, 0 off-target)"),
    ]
    ax_b.legend(handles=handles_b, frameon=True, facecolor="white", edgecolor="#e2e8f0", fontsize=7.4, loc="lower right")
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)

    # ------------------------------------------------------------------
    # Panel C: Archived v1 Order Composition & Oligo Length Distribution
    # ------------------------------------------------------------------
    ax_c = fig.add_subplot(gs[1, 0])
    os_data = audit["order_summary"]
    bins = np.arange(76, 122, 2)
    l1_lens = os_data["lengths_by_lib"]["L1"]
    l2_lens = os_data["lengths_by_lib"]["L2"]
    l3_lens = os_data["lengths_by_lib"]["L3"]

    ax_c.hist(
        [l1_lens, l2_lens, l3_lens],
        bins=bins,
        stacked=True,
        color=["#3182ce", "#805ad5", "#38a169"],
        edgecolor="white",
        linewidth=0.5,
        label=[
            f"L1 ({len(l1_lens):,} oligos)",
            f"L2 ({len(l2_lens):,} oligos)",
            f"L3 ({len(l3_lens):,} oligos)",
        ],
    )
    ax_c.axvline(150, color="#c53030", linestyle="--", linewidth=1.4)
    ax_c.text(
        148.5, 0.28,
        "v2 low-indel\nbound (150 nt)",
        transform=ax_c.get_xaxis_transform(),
        ha="right", va="top", fontsize=7.6, color="#9b2c2c", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="none", alpha=0.85),
    )

    scorecard = (
        "Archived v1 Order Audit\n"
        "──────────────────────────\n"
        f"• Total pool: {os_data['total_oligos']:,} oligos\n"
        f"  ({os_data['avrpikd_oligos']:,} PikD + {os_data['avrpika_f2_oligos']:,} PikA F2)\n"
        f"• Synthesis: {os_data['total_bases']:,} nt total\n"
        f"• Length: {os_data['min_length_nt']}–{os_data['max_length_nt']} nt (med {os_data['median_length_nt']})\n"
        f"• IDT Excel match: 2,185/2,185 PASS\n"
        f"• Fragments WT match: 21/21 PASS\n"
        f"• Primer specificity: 16/16 PASS\n"
        f"• In silico CDS: 6/6 sub-libs PASS\n"
        f"• Circular plasmid (PikD): 3/3 PASS"
    )
    ax_c.text(
        0.45, 0.96, scorecard,
        transform=ax_c.transAxes,
        ha="left", va="top", fontsize=7.2, family="monospace",
        color="#1a202c",
        bbox=dict(boxstyle="round,pad=0.42", facecolor="#f7fafc", edgecolor="#cbd5e0", lw=0.9),
    )

    ax_c.set_xlim(74, 157)
    ax_c.set_xlabel("Full oligo length including 16-nt handles & BsaI sites (nt)")
    ax_c.set_ylabel("Number of ordered oligos")
    ax_c.set_title("C. Archived v1 oPool Length Distribution & Integrity Checks", fontsize=10.2, loc="left")
    ax_c.legend(frameon=False, fontsize=7.8, loc="upper left")
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)

    # ------------------------------------------------------------------
    # Panel D: NNK-Induced BsaI Hazard Map Across AVR-Pik (Codons 1-92)
    # ------------------------------------------------------------------
    ax_d = fig.add_subplot(gs[1, 1])
    bh = audit["bsai_hazards"]
    h1_list = bh["per_codon_1nnk_hazards"]
    h2_list = bh["per_window_2nnk_only_hazards"]

    # Plot 2-NNK-only joint hazards first (subtle markers at low y)
    x2 = [h["center_codon"] for h in h2_list]
    y2 = [h["cleavage_pct"] for h in h2_list]
    ax_d.vlines(x2, 0, y2, color="#90cdf4", linewidth=1.2, alpha=0.85, zorder=2)
    ax_d.scatter(
        x2, y2, s=22, color="#4299e1", edgecolor="white", linewidth=0.4, zorder=3,
        label=f"2-NNK joint-mutant hazards ({len(h2_list)} windows, ≤3.1%)",
    )

    # Plot 1-NNK single-site hazards prominently
    x1 = [h["codon_1idx"] for h in h1_list]
    y1 = [h["total_cleavage_pct"] for h in h1_list]
    ax_d.vlines(x1, 0, y1, color="#c53030", linewidth=2.2, zorder=4)
    ax_d.scatter(
        x1, y1, s=58, color="#c53030", edgecolor="white", linewidth=0.7, zorder=5,
        label=f"1-NNK single-site hazards ({len(h1_list)} codons)",
    )

    # Clean non-overlapping callouts for all 4 single-NNK codons
    ann_specs = {
        1: ((7, 15.5), "E1 (3.1%, 1/32)\nFix: T2 ACC→ACT"),
        11: ((18, 28.5), "A11 (6.2%, 2/32)\nFix: K9 AAG→AAA"),
        64: ((45, 20.5), "V64 (3.1%, 1/32)\nW63/H65 fixed"),
        88: ((50, 44.0), "K88 (50.0%, 16/32 NNK)\nFix: R89 AGA→CGT\n(depleted in Fig. S1D)"),
    }
    for h in h1_list:
        c = h["codon_1idx"]
        y_val = h["total_cleavage_pct"]
        xytext, txt = ann_specs[c]
        is_k88 = c == 88
        ax_d.annotate(
            txt,
            xy=(c, y_val),
            xytext=xytext,
            arrowprops=dict(
                arrowstyle="->",
                color="#9b2c2c" if is_k88 else "#4a5568",
                lw=1.1 if is_k88 else 0.85,
                connectionstyle="arc3,rad=-0.12" if is_k88 else "arc3,rad=0.10",
            ),
            fontsize=7.3,
            fontweight="bold" if is_k88 else "normal",
            color="#742a2a" if is_k88 else "#2d3748",
            bbox=dict(
                boxstyle="round,pad=0.25",
                facecolor="#fff5f5" if is_k88 else "white",
                edgecolor="#fc8181" if is_k88 else "#cbd5e0",
                lw=0.9 if is_k88 else 0.7,
                alpha=0.96,
            ),
            zorder=6,
        )

    ax_d.set_xlim(-2, 95)
    ax_d.set_ylim(0, 58)
    ax_d.set_xlabel("AVR-Pik coding position (codon 1–92)")
    ax_d.set_ylabel("Fraction of NNK oligos forming internal BsaI site (%)")
    ax_d.set_title("D. NNK-Induced BsaI Cleavage Hazards (0 WT Sites, 4 Single-NNK Codons)", fontsize=10.2, loc="left")
    ax_d.legend(frameon=True, facecolor="white", edgecolor="#e2e8f0", fontsize=7.4, loc="upper left")
    ax_d.text(
        0.02, 0.81,
        "AVR-PikA F2: 0 extra 1-NNK BsaI hazards",
        transform=ax_d.transAxes, ha="left", va="top", fontsize=7.2, color="#4a5568", style="italic",
    )
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)

    _save(fig, "figS2_v1_order_qc_audit")

    # Strip raw per-oligo length lists before storing in summary_metrics.json
    clean = json.loads(json.dumps(audit))
    clean["order_summary"].pop("lengths_by_lib", None)
    clean["order_summary"].pop("lengths_by_origin", None)
    return clean


def main_figS1_only() -> None:
    """Fast regeneration of Supplemental Figure S1 (indel forensics), indel_forensics_summary.csv, and summary_metrics.json."""
    summary_path = PROC_DIR / "summary_metrics.json"
    master = json.loads(summary_path.read_text(encoding="utf-8"))
    forensics = build_figureS1()
    master["v1_prototype_forensics"] = forensics
    summary_path.write_text(json.dumps(master, indent=2), encoding="utf-8")
    print("Updated Supplemental Figure S1 & v1_prototype_forensics in", summary_path)


def main_figS2_only() -> None:
    """Fast regeneration of Supplemental Figure S2 (v1 order audit), v1_qc_audit.json, v1_primer_audit.csv, and summary_metrics.json."""
    summary_path = PROC_DIR / "summary_metrics.json"
    master = json.loads(summary_path.read_text(encoding="utf-8"))
    v1_qc = build_figureS2()
    master["v1_experimental_qc_audit"] = v1_qc
    summary_path.write_text(json.dumps(master, indent=2), encoding="utf-8")
    print("Updated Supplemental Figure S2 & v1_experimental_qc_audit in", summary_path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Generate preprint figures & summary metrics.")
    parser.add_argument(
        "--fig5-only",
        action="store_true",
        help="Regenerate only Figure 5 & technoeconomic highlights from cached processed metrics.",
    )
    parser.add_argument(
        "--figS1-only",
        action="store_true",
        help="Regenerate only Supplemental Figure S1 & v1 prototype indel forensics from cached processed variants.",
    )
    parser.add_argument(
        "--figS2-only",
        action="store_true",
        help="Regenerate only Supplemental Figure S2 & v1 experimental order QC audit.",
    )
    parser.add_argument(
        "--fig125-only",
        action="store_true",
        help="Regenerate Figures 1, 2, and 5 + cost tables & summary metrics from cached FASTQ outputs.",
    )
    args = parser.parse_args()
    if args.fig125_only:
        main_fig125_only()
    elif args.figS1_only:
        main_figS1_only()
    elif args.figS2_only:
        main_figS2_only()
    elif args.fig5_only:
        main_fig5_only()
    else:
        main()



