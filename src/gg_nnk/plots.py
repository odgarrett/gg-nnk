"""Shared publication-grade plotting functions for simulated and empirical Amplicon-EZ libraries."""

from __future__ import annotations

from typing import Sequence

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .models import AA_ALPHABET, translate_dna
from .simulate import LibrarySummary


def _set_clean_style(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def plot_mutation_heatmap(
    summary: LibrarySummary,
    ax: plt.Axes | None = None,
    use_single_muts_only: bool = False,
    title: str | None = None,
    cmap: str = "viridis",
    log_scale: bool = True,
) -> plt.Axes:
    """Plot a (21 AA x L_aa) amino acid substitution heatmap with WT residues marked."""
    if ax is None:
        _, ax = plt.subplots(figsize=(14, 4.2))

    counts_df = summary.single_aa_counts if use_single_muts_only else summary.aa_counts
    mat = counts_df.T.to_numpy(dtype=float)  # shape (21, L_aa)
    plot_mat = np.log10(mat + 1.0) if log_scale else mat

    im = ax.imshow(plot_mat, aspect="auto", cmap=cmap, interpolation="nearest")
    cbar = plt.colorbar(im, ax=ax, pad=0.015, fraction=0.025)
    cbar.set_label("log10(count + 1)" if log_scale else "Read count", fontsize=9)

    # Mark wild-type residues with subtle white dots
    primary_ref = next(iter(summary.ref_seqs.values()))
    wt_aa = translate_dna(primary_ref)
    aa_to_row = {aa: r for r, aa in enumerate(AA_ALPHABET)}
    wt_x, wt_y = [], []
    for col_idx, aa in enumerate(wt_aa):
        if aa in aa_to_row:
            wt_x.append(col_idx)
            wt_y.append(aa_to_row[aa])
    ax.scatter(wt_x, wt_y, s=10, c="white", edgecolors="black", linewidths=0.4, label="WT")

    n_aa = mat.shape[1]
    ax.set_yticks(range(len(AA_ALPHABET)))
    ax.set_yticklabels(AA_ALPHABET, fontsize=8)
    step = 10 if n_aa >= 60 else 5
    xticks = list(range(0, n_aa, step))
    ax.set_xticks(xticks)
    ax.set_xticklabels([str(x + 1) for x in xticks], fontsize=8)
    ax.set_xlabel("Residue position", fontsize=10)
    ax.set_ylabel("Amino acid", fontsize=10)

    m = summary.metrics
    cov_key = "aa_completeness_single_muts" if use_single_muts_only else "aa_completeness_all_reads"
    obs_key = "observed_aa_subs_single_muts" if use_single_muts_only else "observed_aa_subs_all_reads"
    default_title = (
        f"{summary.name} — AA substitution coverage: "
        f"{m[obs_key]:,}/{m['possible_single_aa_subs']:,} ({m[cov_key]:.1%}) | "
        f"N_eff = {m['effective_alphabet_neff']:.1f}"
    )
    ax.set_title(title or default_title, fontsize=10.5)
    return ax


def plot_positional_coverage(
    summary: LibrarySummary,
    fragments_df: pd.DataFrame | None = None,
    ax: plt.Axes | None = None,
    title: str | None = None,
) -> plt.Axes:
    """Plot per-residue mutation rate with optional sub-library Golden Gate junction overlays."""
    if ax is None:
        _, ax = plt.subplots(figsize=(12, 3.2))

    rate = summary.pos_mut_rate
    positions = rate.index.to_numpy()
    vals = rate.to_numpy() * 100.0
    ax.bar(positions, vals, color="#2b6cb0", width=0.82, alpha=0.88, edgecolor="none")
    mean_v = float(np.mean(vals))
    ax.axhline(mean_v, color="#1a202c", linestyle="--", linewidth=1.0, label=f"Mean ({mean_v:.2f}%)")

    if fragments_df is not None:
        ref_seq = next(iter(summary.ref_seqs.values())).upper()
        colors = {1: "#e53e3e", 2: "#38a169", 3: "#d69e2e", 4: "#805ad5"}
        y_top = max(vals.max() * 1.12, 1.0)
        for lib_id, grp in fragments_df.groupby("library", sort=True):
            grp_s = grp.sort_values("frag")
            cursor = 0
            junc_codons: list[float] = []
            for idx_in_lib, (_, row) in enumerate(grp_s.iterrows()):
                if idx_in_lib > 0:
                    oh_len = len(str(row["5'-oh"]))
                    # Junction spans [cursor, cursor+oh_len) -> center residue (1-indexed)
                    junc_codons.append((cursor + oh_len / 2.0) / 3.0 + 0.5)
                    cursor += oh_len
                cursor += len(str(row["mut_seq"]))
            if junc_codons:
                y_lvl = y_top * (0.94 + 0.04 * (int(lib_id) - 1))
                ax.scatter(
                    junc_codons,
                    [y_lvl] * len(junc_codons),
                    marker="v",
                    s=28,
                    color=colors.get(int(lib_id), "gray"),
                    label=f"L{int(lib_id)} GG junctions",
                    zorder=5,
                )
        ax.set_ylim(0, y_top * 1.15)

    ax.set_xlim(0.2, len(positions) + 0.8)
    ax.set_xlabel("Residue position", fontsize=10)
    ax.set_ylabel("Mutation frequency (%)", fontsize=10)
    ax.set_title(title or f"{summary.name} — Positional Mutation Rate", fontsize=10.5)
    ax.legend(frameon=False, fontsize=8, ncol=4, loc="upper right")
    _set_clean_style(ax)
    return ax


def plot_edit_distance_hist(
    summaries: LibrarySummary | Sequence[LibrarySummary],
    ax: plt.Axes | None = None,
    max_k: int = 10,
    title: str | None = None,
) -> plt.Axes:
    """Plot amino acid edit-distance distribution (supports single or multi-library overlay)."""
    if isinstance(summaries, LibrarySummary):
        items = [summaries]
    else:
        items = list(summaries)

    if ax is None:
        _, ax = plt.subplots(figsize=(6.5, 3.8))

    ks = np.arange(0, max_k + 1)
    palette = ["#2b6cb0", "#dd6b20", "#38a169", "#805ad5", "#e53e3e"]
    width = 0.8 / max(1, len(items))

    for i, s in enumerate(items):
        ed = s.metrics["edit_distance_counts"]
        tot = max(1, sum(ed.values()))
        fracs = np.array([ed.get(int(k), 0) / tot * 100.0 for k in ks])
        offset = (i - (len(items) - 1) / 2.0) * width
        label = f"{s.name} (mean={s.metrics['mean_aa_muts']:.2f})"
        ax.bar(ks + offset, fracs, width=width * 0.92, color=palette[i % len(palette)], alpha=0.88, label=label)

    ax.set_xticks(ks)
    ax.set_xlabel("Amino acid mutations per variant (edit distance)", fontsize=10)
    ax.set_ylabel("Full-length reads (%)", fontsize=10)
    ax.set_title(title or "Amino Acid Edit Distance Distribution", fontsize=10.5)
    ax.legend(frameon=False, fontsize=8.5)
    _set_clean_style(ax)
    return ax


def plot_variant_fate_breakdown(
    summaries: LibrarySummary | Sequence[LibrarySummary],
    ax: plt.Axes | None = None,
    title: str | None = None,
) -> plt.Axes:
    """Plot stacked horizontal bar chart of variant fates (WT / Synonymous / Missense / Stop / Indel)."""
    if isinstance(summaries, LibrarySummary):
        items = [summaries]
    else:
        items = list(summaries)

    if ax is None:
        _, ax = plt.subplots(figsize=(7.5, 1.4 + 0.7 * len(items)))

    categories = [
        ("missense_frac", "Productive missense", "#2b6cb0"),
        ("wt_frac", "Wild-type", "#a0aec0"),
        ("synonymous_frac", "Synonymous only", "#63b3ed"),
        ("premature_stop_frac", "Premature stop", "#ed8936"),
        ("frameshift_indel_frac", "Frameshift / indel", "#e53e3e"),
        ("ambiguous_N_frac", "Ambiguous (N)", "#cbd5e0"),
    ]

    y = np.arange(len(items))
    left = np.zeros(len(items))
    for key, label, color in categories:
        vals = np.array([s.metrics.get(key, 0.0) * 100.0 for s in items])
        if vals.max() < 0.05 and key == "ambiguous_N_frac":
            continue
        ax.barh(y, vals, left=left, height=0.55, color=color, label=label)
        for idx, v in enumerate(vals):
            if v >= 6.0:
                ax.text(
                    left[idx] + v / 2.0,
                    idx,
                    f"{v:.1f}%",
                    ha="center",
                    va="center",
                    fontsize=8,
                    color="white" if color in {"#2b6cb0", "#e53e3e"} else "black",
                    fontweight="bold",
                )
        left += vals

    ax.set_yticks(y)
    ax.set_yticklabels([s.name for s in items], fontsize=9.5)
    ax.set_xlim(0, 100)
    ax.set_xlabel("Percentage of reads (%)", fontsize=10)
    ax.set_title(title or "Library Variant Composition", fontsize=10.5)
    ax.legend(frameon=False, fontsize=8, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.22))
    _set_clean_style(ax)
    return ax


def plot_nt_spectrum(
    summaries: LibrarySummary | Sequence[LibrarySummary],
    ax: plt.Axes | None = None,
    title: str | None = None,
) -> plt.Axes:
    """Plot 12-channel nucleotide substitution spectrum (percentage of all point substitutions)."""
    if isinstance(summaries, LibrarySummary):
        items = [summaries]
    else:
        items = list(summaries)

    if ax is None:
        _, ax = plt.subplots(figsize=(8.5, 3.6))

    channels = [
        ("A", "G"), ("G", "A"), ("C", "T"), ("T", "C"),  # Transitions
        ("A", "T"), ("T", "A"), ("A", "C"), ("T", "G"),
        ("G", "C"), ("C", "G"), ("G", "T"), ("C", "A"),  # Transversions
    ]
    labels = [f"{a}→{b}" for a, b in channels]
    x = np.arange(len(channels))
    width = 0.8 / max(1, len(items))
    palette = ["#2b6cb0", "#e53e3e", "#38a169", "#805ad5"]

    for i, s in enumerate(items):
        mat = s.nt_spectrum
        tot = float(mat.to_numpy().sum())
        vals = [float(mat.loc[a, b]) / max(1.0, tot) * 100.0 for a, b in channels]
        offset = (i - (len(items) - 1) / 2.0) * width
        lbl = f"{s.name} (Ts/Tv={s.metrics['ts_tv_ratio']:.2f})"
        ax.bar(x + offset, vals, width=width * 0.92, color=palette[i % len(palette)], alpha=0.88, label=lbl)

    ymax = ax.get_ylim()[1]
    ax.set_ylim(0, ymax * 1.15)
    ax.axvline(3.5, color="gray", linestyle=":", linewidth=1.0)
    ax.text(1.5, ymax * 1.05, "Transitions", ha="center", fontsize=8.5, color="#4a5568", fontweight="bold")
    ax.text(7.5, ymax * 1.05, "Transversions", ha="center", fontsize=8.5, color="#4a5568", fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8.5)
    ax.set_ylabel("Share of point substitutions (%)", fontsize=10)
    ax.set_title(title or "Nucleotide Substitution Spectrum", fontsize=10.5)
    ax.legend(frameon=False, fontsize=8.0, ncol=1, loc="upper center", bbox_to_anchor=(0.5, -0.20))
    _set_clean_style(ax)
    return ax


def plot_library_dashboard(
    summary: LibrarySummary,
    fragments_df: pd.DataFrame | None = None,
    save_path: str | None = None,
) -> plt.Figure:
    """Create a 4-panel summary dashboard (heatmap, positional rate, edit distance, fate breakdown)."""
    fig = plt.figure(figsize=(14, 10.5), constrained_layout=True)
    gs = fig.add_gridspec(3, 2, height_ratios=[1.35, 1.0, 1.0])

    ax_heat = fig.add_subplot(gs[0, :])
    ax_pos = fig.add_subplot(gs[1, :])
    ax_ed = fig.add_subplot(gs[2, 0])
    ax_fate = fig.add_subplot(gs[2, 1])

    plot_mutation_heatmap(summary, ax=ax_heat)
    plot_positional_coverage(summary, fragments_df=fragments_df, ax=ax_pos)
    plot_edit_distance_hist(summary, ax=ax_ed)
    plot_variant_fate_breakdown(summary, ax=ax_fate)

    if save_path:
        fig.savefig(save_path, dpi=200, bbox_inches="tight")
    return fig
