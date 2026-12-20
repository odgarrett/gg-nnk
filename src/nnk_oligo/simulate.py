"""Shared variant-library summarization metrics and vectorized Monte Carlo assembly simulator."""

from __future__ import annotations

import math
from collections import Counter
from dataclasses import dataclass
from typing import Any, Mapping

import numpy as np
import pandas as pd

from .models import AA_ALPHABET, CODON_TABLE, IUPAC_BASES, translate_dna


@dataclass
class LibrarySummary:
    """Standardized summary container shared by Monte Carlo simulation, epPCR models, and Amplicon-EZ QC."""

    name: str
    ref_seqs: dict[str, str]
    variant_df: pd.DataFrame
    aa_counts: pd.DataFrame          # shape (L_aa, 21), index 1..L_aa, columns ACDEFGHIKLMNPQRSTVWY*
    single_aa_counts: pd.DataFrame   # shape (L_aa, 21) from single-AA mutants only (or all non-stop/non-fs)
    pos_mut_rate: pd.Series          # index 1..L_aa, fraction of full-length reads mutated at residue pos
    nt_spectrum: pd.DataFrame        # 4x4 DataFrame of WT base -> Mut base substitution counts
    metrics: dict[str, Any]


def _shannon_entropy_bits(counts: np.ndarray) -> float:
    total = float(counts.sum())
    if total <= 0:
        return 0.0
    p = counts[counts > 0] / total
    return float(-np.sum(p * np.log2(p)))


def summarize_variant_counts(
    nt_counts: Mapping[str, int] | Counter[str],
    ref_seqs: str | Mapping[str, str],
    name: str = "library",
    primary_ref_name: str | None = None,
) -> LibrarySummary:
    """
    Classify and summarize a mapping of `{nt_seq: read_count}` against one or more WT references.

    This single function powers:
      - `simulate.py` (pre-order Monte Carlo NNK-GGA simulation)
      - `qc.py` (empirical Amplicon-EZ sequencing analysis, including multi-allele AVR-PikA/D!)
      - `paper/analysis/eppcr_models.py` (Mutazyme II / Taq / oxo-dNTP simulations)
    """
    if isinstance(ref_seqs, str):
        refs = {"WT": ref_seqs.upper()}
    else:
        refs = {k: v.upper() for k, v in ref_seqs.items()}

    if not refs:
        raise ValueError("At least one reference sequence is required.")
    ref_names = list(refs.keys())
    primary = primary_ref_name if primary_ref_name in refs else ref_names[0]
    ref_len = len(refs[primary])
    if any(len(s) != ref_len for s in refs.values()):
        raise ValueError("All reference sequences in a multi-allele group must have identical length.")
    n_aa = ref_len // 3
    ref_aas = {k: translate_dna(v) for k, v in refs.items()}
    aa_to_col = {aa: idx for idx, aa in enumerate(AA_ALPHABET)}
    base_to_idx = {"A": 0, "C": 1, "G": 2, "T": 3}

    aa_mat = np.zeros((n_aa, len(AA_ALPHABET)), dtype=np.int64)
    single_aa_mat = np.zeros((n_aa, len(AA_ALPHABET)), dtype=np.int64)
    pos_mut_counts = np.zeros(n_aa, dtype=np.int64)
    nt_spec = np.zeros((4, 4), dtype=np.int64)

    rows: list[dict[str, Any]] = []
    fate_counts: Counter[str] = Counter()
    total_reads = 0
    full_length_reads = 0
    edit_dist_reads: Counter[int] = Counter()

    # Pre-convert reference strings to bytes for fast Hamming distance in multi-allele mode
    ref_items = list(refs.items())

    for nt_seq, cnt in nt_counts.items():
        cnt_i = int(cnt)
        if cnt_i <= 0:
            continue
        seq_u = nt_seq.upper()
        total_reads += cnt_i

        if "N" in seq_u or any(ch not in "ACGT" for ch in seq_u):
            fate = "ambiguous_N"
            fate_counts[fate] += cnt_i
            rows.append(
                {
                    "nt_seq": seq_u,
                    "aa_seq": "",
                    "ref_name": primary,
                    "n_nt_muts": -1,
                    "n_aa_muts": -1,
                    "has_stop": False,
                    "is_frameshift": len(seq_u) != ref_len,
                    "fate": fate,
                    "count": cnt_i,
                }
            )
            continue

        if len(seq_u) != ref_len:
            fate = "frameshift_indel"
            fate_counts[fate] += cnt_i
            rows.append(
                {
                    "nt_seq": seq_u,
                    "aa_seq": "",
                    "ref_name": primary,
                    "n_nt_muts": -1,
                    "n_aa_muts": -1,
                    "has_stop": False,
                    "is_frameshift": True,
                    "fate": fate,
                    "count": cnt_i,
                }
            )
            continue

        full_length_reads += cnt_i

        # Assign to closest WT reference (handles multi-allele libraries like AVR-PikA/D)
        if len(ref_items) == 1:
            best_ref_name, best_ref_nt = ref_items[0]
            n_nt_muts = sum(a != b for a, b in zip(seq_u, best_ref_nt))
        else:
            best_ref_name = ref_items[0][0]
            best_ref_nt = ref_items[0][1]
            n_nt_muts = ref_len + 1
            for rname, rnt in ref_items:
                d = sum(a != b for a, b in zip(seq_u, rnt))
                if d < n_nt_muts:
                    n_nt_muts = d
                    best_ref_name = rname
                    best_ref_nt = rnt

        # Record nucleotide substitution spectrum
        if n_nt_muts > 0:
            for b_wt, b_mut in zip(best_ref_nt, seq_u):
                if b_wt != b_mut:
                    nt_spec[base_to_idx[b_wt], base_to_idx[b_mut]] += cnt_i

        aa_seq = translate_dna(seq_u)
        wt_aa_seq = ref_aas[best_ref_name]
        has_stop = "*" in aa_seq

        mut_positions: list[tuple[int, str]] = [
            (pos, aa_m) for pos, (aa_w, aa_m) in enumerate(zip(wt_aa_seq, aa_seq)) if aa_w != aa_m
        ]
        n_aa_muts = len(mut_positions)

        if n_nt_muts == 0:
            fate = "wt"
        elif n_aa_muts == 0:
            fate = "synonymous"
        elif has_stop:
            fate = "premature_stop"
        else:
            fate = "missense"

        fate_counts[fate] += cnt_i
        edit_dist_reads[n_aa_muts] += cnt_i

        for pos, aa_m in mut_positions:
            aa_mat[pos, aa_to_col[aa_m]] += cnt_i
            pos_mut_counts[pos] += cnt_i
            if n_aa_muts == 1:
                single_aa_mat[pos, aa_to_col[aa_m]] += cnt_i

        rows.append(
            {
                "nt_seq": seq_u,
                "aa_seq": aa_seq,
                "ref_name": best_ref_name,
                "n_nt_muts": n_nt_muts,
                "n_aa_muts": n_aa_muts,
                "has_stop": has_stop,
                "is_frameshift": False,
                "fate": fate,
                "count": cnt_i,
            }
        )

    variant_df = (
        pd.DataFrame(rows).sort_values("count", ascending=False).reset_index(drop=True)
        if rows
        else pd.DataFrame(
            columns=["nt_seq", "aa_seq", "ref_name", "n_nt_muts", "n_aa_muts", "has_stop", "is_frameshift", "fate", "count"]
        )
    )

    pos_index = pd.RangeIndex(1, n_aa + 1, name="position")
    aa_df = pd.DataFrame(aa_mat, index=pos_index, columns=AA_ALPHABET)
    single_aa_df = pd.DataFrame(single_aa_mat, index=pos_index, columns=AA_ALPHABET)
    pos_rate = pd.Series(
        pos_mut_counts / max(1, full_length_reads), index=pos_index, name="mutation_rate"
    )
    nt_df = pd.DataFrame(nt_spec, index=["A", "C", "G", "T"], columns=["A", "C", "G", "T"])

    # Compute amino acid completeness (all 19 non-WT sense AAs per position, evaluated against primary WT)
    # Note: in multi-allele libraries, any residue polymorphic across refs has a WT AA per allele;
    # we count non-stop substitutions observed across all reads (and separately for single-AA reads).
    primary_aa = ref_aas[primary]
    possible_subs = n_aa * 19
    observed_all_reads = 0
    observed_single_only = 0
    missing_all: list[str] = []
    site_entropies: list[float] = []

    sense_aas = AA_ALPHABET[:-1]  # exclude '*'
    for pos in range(n_aa):
        wt_a = primary_aa[pos]
        non_wt_counts = []
        for aa in sense_aas:
            if aa == wt_a:
                continue
            col = aa_to_col[aa]
            c_all = int(aa_mat[pos, col])
            c_sin = int(single_aa_mat[pos, col])
            non_wt_counts.append(c_all)
            if c_all > 0:
                observed_all_reads += 1
            else:
                missing_all.append(f"{wt_a}{pos + 1}{aa}")
            if c_sin > 0:
                observed_single_only += 1
        arr = np.array(non_wt_counts, dtype=float)
        if arr.sum() > 0:
            site_entropies.append(_shannon_entropy_bits(arr))

    # Nucleotide Ts/Tv ratio
    ts = int(nt_spec[0, 2] + nt_spec[2, 0] + nt_spec[1, 3] + nt_spec[3, 1])
    tv = int(nt_spec.sum() - ts)
    ts_tv = round(ts / tv, 3) if tv > 0 else float("inf")

    mean_aa_muts = (
        sum(k * c for k, c in edit_dist_reads.items()) / full_length_reads
        if full_length_reads > 0
        else 0.0
    )
    mean_H = float(np.mean(site_entropies)) if site_entropies else 0.0

    # Unique productive missense variants (protein-level)
    missense_df = variant_df[variant_df["fate"] == "missense"]
    unique_missense_aa = int(missense_df["aa_seq"].nunique()) if len(missense_df) else 0

    metrics = {
        "name": name,
        "length_aa": n_aa,
        "total_reads": total_reads,
        "full_length_reads": full_length_reads,
        "wt_frac": round(fate_counts["wt"] / max(1, total_reads), 4),
        "synonymous_frac": round(fate_counts["synonymous"] / max(1, total_reads), 4),
        "missense_frac": round(fate_counts["missense"] / max(1, total_reads), 4),
        "premature_stop_frac": round(fate_counts["premature_stop"] / max(1, total_reads), 4),
        "frameshift_indel_frac": round(fate_counts["frameshift_indel"] / max(1, total_reads), 4),
        "ambiguous_N_frac": round(fate_counts["ambiguous_N"] / max(1, total_reads), 4),
        "mean_aa_muts": round(mean_aa_muts, 3),
        "unique_missense_aa": unique_missense_aa,
        "possible_single_aa_subs": possible_subs,
        "observed_aa_subs_all_reads": observed_all_reads,
        "aa_completeness_all_reads": round(observed_all_reads / possible_subs, 4),
        "observed_aa_subs_single_muts": observed_single_only,
        "aa_completeness_single_muts": round(observed_single_only / possible_subs, 4),
        "missing_aa_subs": missing_all,
        "mean_site_entropy_bits": round(mean_H, 3),
        "effective_alphabet_neff": round(2.0 ** mean_H, 2),
        "ts_tv_ratio": ts_tv,
        "edit_distance_counts": {int(k): int(v) for k, v in sorted(edit_dist_reads.items())},
    }

    return LibrarySummary(
        name=name,
        ref_seqs=refs,
        variant_df=variant_df,
        aa_counts=aa_df,
        single_aa_counts=single_aa_df,
        pos_mut_rate=pos_rate,
        nt_spectrum=nt_df,
        metrics=metrics,
    )


def _sample_degenerate_sequences(
    template_seqs: list[str],
    chosen_indices: np.ndarray,
    rng: np.random.Generator,
) -> list[str]:
    """Expand degenerate IUPAC bases (e.g. NNK) randomly for a batch of chosen oligo indices."""
    # Pre-split IUPAC choices as ASCII byte arrays for fast vectorized sampling
    iupac_bytes = {
        k: np.frombuffer("".join(v).encode("ascii"), dtype=np.uint8)
        for k, v in IUPAC_BASES.items()
        if len(v) > 1
    }
    n_samples = len(chosen_indices)
    seq_len = len(template_seqs[0])

    # Build (n_templates, seq_len) uint8 lookup table
    tmpl_arr = np.empty((len(template_seqs), seq_len), dtype=np.uint8)
    for i, s in enumerate(template_seqs):
        tmpl_arr[i] = np.frombuffer(s.encode("ascii"), dtype=np.uint8)

    out = tmpl_arr[chosen_indices].copy()
    for code, choices in iupac_bytes.items():
        mask = out == ord(code)
        n_hits = int(mask.sum())
        if n_hits > 0:
            out[mask] = choices[rng.integers(0, len(choices), size=n_hits)]

    return [row.tobytes().decode("ascii") for row in out]


def simulate_library(
    oligo_df: pd.DataFrame,
    ref_seq: str,
    ratios: tuple[float, float, float] = (0.60, 0.20, 0.20),
    sublibrary_weights: list[float] | None = None,
    n_transformants: int = 50_000,
    n_reads: int = 50_000,
    p_del_per_nt: float = 0.0,
    seed: int = 42,
    name: str = "simulated_nnk",
) -> LibrarySummary:
    """
    Simulate Golden Gate assembly, transformation, and Amplicon-EZ sequencing of an NNK library.

    Parameters
    ----------
    oligo_df : DataFrame containing ['library', 'frag', 'mut_seq', 'n_mut_codons', "5'-oh", "3'-oh"]
    ref_seq : wild-type reference coding sequence
    ratios : molar mixing weights (w_0, w_1, w_2) for 0-, 1-, and 2-mut fragments
    sublibrary_weights : optional pooling weights across sub-libraries (default: equimolar).
        Pass skewed weights (e.g. [0.55, 0.225, 0.225]) to illustrate periodic GG junction coverage dips.
    n_transformants : total number of assembled molecules sampled across all sub-libraries
    n_reads : total sequencing reads sampled with replacement from assembled transformants
    p_del_per_nt : optional per-nucleotide oligo synthesis deletion rate (e.g., 0.0005)
    seed : deterministic random seed
    """
    rng = np.random.default_rng(seed)
    w = np.array(ratios, dtype=float)
    w = w / w.sum()

    libs = sorted(int(x) for x in oligo_df["library"].unique())
    if sublibrary_weights is None:
        lib_w = np.ones(len(libs), dtype=float) / len(libs)
    else:
        if len(sublibrary_weights) != len(libs):
            raise ValueError(f"Expected {len(libs)} sublibrary_weights, got {len(sublibrary_weights)}.")
        lib_w = np.array(sublibrary_weights, dtype=float)
        lib_w = lib_w / lib_w.sum()

    # Allocate transformants per sub-library
    lib_transformants = rng.multinomial(n_transformants, lib_w)
    assembled_pool: list[str] = []

    for lib_id, n_t in zip(libs, lib_transformants):
        if n_t == 0:
            continue
        sub_df = oligo_df[oligo_df["library"] == lib_id]
        frags = sorted(int(x) for x in sub_df["frag"].unique())
        frag_pieces_per_clone: list[list[str]] = []

        for f_idx, frag_id in enumerate(frags):
            f_df = sub_df[sub_df["frag"] == frag_id]
            # Group available mutation tiers for this fragment
            tiers_available = sorted(int(x) for x in f_df["n_mut_codons"].unique())
            tier_probs = np.array([w[t] if t < len(w) else 0.0 for t in tiers_available], dtype=float)
            if tier_probs.sum() <= 0:
                tier_probs = np.zeros(len(tiers_available), dtype=float)
                tier_probs[0] = 1.0
            else:
                tier_probs /= tier_probs.sum()

            chosen_tiers = rng.choice(tiers_available, size=n_t, p=tier_probs)
            frag_seqs = [""] * n_t
            for t in tiers_available:
                idx_mask = np.nonzero(chosen_tiers == t)[0]
                if len(idx_mask) == 0:
                    continue
                t_seqs = f_df[f_df["n_mut_codons"] == t]["mut_seq"].astype(str).str.upper().tolist()
                pick = rng.integers(0, len(t_seqs), size=len(idx_mask))
                concrete = _sample_degenerate_sequences(t_seqs, pick, rng)
                for out_pos, seq_val in zip(idx_mask, concrete):
                    frag_seqs[int(out_pos)] = seq_val

            # Append internal 3' overhang between fragments (not after last fragment)
            if f_idx < len(frags) - 1:
                oh_3 = str(f_df["3'-oh"].iloc[0]).upper()
                frag_seqs = [s + oh_3 for s in frag_seqs]
            frag_pieces_per_clone.append(frag_seqs)

        # Concatenate fragments into full-length CDSs
        for clone_i in range(n_t):
            cds = "".join(frag_pieces_per_clone[f][clone_i] for f in range(len(frags)))
            if p_del_per_nt > 0.0:
                n_dels = int(rng.binomial(len(cds), p_del_per_nt))
                if n_dels > 0:
                    del_idx = set(rng.choice(len(cds), size=min(n_dels, len(cds) - 1), replace=False).tolist())
                    cds = "".join(ch for pos_i, ch in enumerate(cds) if pos_i not in del_idx)
            assembled_pool.append(cds)

    # Simulate sequencing reads by sampling with replacement from transformant pool
    pool_size = len(assembled_pool)
    read_draws = rng.integers(0, pool_size, size=n_reads)
    counts: Counter[str] = Counter()
    for idx in read_draws:
        counts[assembled_pool[int(idx)]] += 1

    return summarize_variant_counts(counts, ref_seq.upper(), name=name)
