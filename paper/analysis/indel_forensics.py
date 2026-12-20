"""
Forensic analysis of indels, junction mis-ligations, prototype primer mispriming,
and NNK-induced BsaI depletion in the empirical AVR-PikA/D NNK library.

Documents how empirical QC of the v1 prototype build directly motivated the
algorithmic upgrades delivered in `nnk-oligo` v2:
  1. Offline Pryor et al. (2020) overhang planning (0.943/0.958/0.988 -> 1.000/1.000/1.000)
  2. Strict template-aware 2D primer orthogonality checking (catches 6/16 v1 primers,
     including L1M0_R whose internal mispriming at nt 221-231 caused the -111 nt chimera)
  3. Equal-fidelity sub-library planning + equimolar pooling QC (prevents L3 junction dips)
  4. Automated WT & NNK-induced Type IIS hazard scanning (catches codon 88 BsaI depletion)
"""

from __future__ import annotations

from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from nnk_oligo import (
    DesignConfig,
    load_fragments_table,
    load_reference_fastas,
    plan_fragments,
)
from nnk_oligo.design import load_fidelity_matrix, score_overhang_set
from nnk_oligo.handles import check_orthogonality
from nnk_oligo.models import CODON_TABLE, ENZYMES, rev_comp, translate_dna


def _locate_single_del(seq: str, ref_seqs: list[str]) -> tuple[int, int, int]:
    """Return (0-based deleted nt pos, min_mismatches, n_tied_positions) for a -1 nt read."""
    s_arr = np.frombuffer(seq.upper().encode("ascii"), dtype=np.uint8)
    n = len(s_arr)
    best_cost = 9999
    best_pos = -1
    best_ambig = 0
    for r in ref_seqs:
        r_arr = np.frombuffer(r.upper().encode("ascii"), dtype=np.uint8)
        pref = np.zeros(n + 1, dtype=np.int16)
        suff = np.zeros(n + 1, dtype=np.int16)
        pref[1:] = np.cumsum(s_arr != r_arr[:-1])
        suff[:-1] = np.cumsum((s_arr != r_arr[1:])[::-1])[::-1]
        costs = pref + suff
        m = int(costs.min())
        if m < best_cost:
            best_cost = m
            idxs = np.where(costs == m)[0]
            best_pos = int(idxs[len(idxs) // 2])
            best_ambig = int(len(idxs))
    return best_pos, best_cost, best_ambig


def _find_best_single_gap(seq: str, ref_seqs: list[str]) -> tuple[int, int, int]:
    """Return (gap_start, gap_end, min_mismatches) for a single contiguous deletion."""
    s_arr = np.frombuffer(seq.upper().encode("ascii"), dtype=np.uint8)
    k = len(s_arr)
    best = (0, 0, 9999)
    for r in ref_seqs:
        r_arr = np.frombuffer(r.upper().encode("ascii"), dtype=np.uint8)
        gap = len(r_arr) - k
        if gap <= 0:
            continue
        pref = np.zeros(k + 1, dtype=np.int16)
        suff = np.zeros(k + 1, dtype=np.int16)
        pref[1:] = np.cumsum(s_arr != r_arr[:k])
        suff[:-1] = np.cumsum((s_arr != r_arr[gap:])[::-1])[::-1]
        costs = pref + suff
        m = int(costs.min())
        if m < best[2]:
            i = int(np.argmin(costs))
            best = (i, i + gap, m)
    return best


def run_v1_prototype_forensics(
    avrpik_variants_csv: Path,
    pikh_variants_csv: Path,
    fragments_csv: Path,
    v1_primers_csv: Path,
    ref_fastas: list[Path],
    design_yaml: Path,
) -> dict[str, Any]:
    """Run complete forensic audit of the empirical v1 AVR-Pik NNK library."""
    refs = load_reference_fastas(ref_fastas)
    pikd = refs["avr-pikd"].upper()
    pika_13 = refs["avr-pika_l1_l3"].upper()
    pika_2 = refs["avr-pika_l2"].upper()
    ref_list = [pikd, pika_13, pika_2]
    L = len(pikd)  # 276 nt
    wt_aa = translate_dna(pikd)

    frags = load_fragments_table(str(fragments_csv))
    mat = load_fidelity_matrix("BsaI")

    # 1. Map all 15 internal 4-nt GG junctions across L1, L2, L3 + calculate manual v1 fidelities
    junctions_by_lib: dict[int, list[tuple[int, int, str]]] = {}
    all_junc: list[tuple[int, int, str]] = []
    all_junc_nt: set[int] = set()
    v1_fidelities: dict[str, float] = {}
    for lib, grp in frags.groupby("library"):
        pos = 0
        jlist = []
        ohs = []
        for _, row in grp.sort_values("frag").iterrows():
            mseq = row["mut_seq"].upper()
            oh5 = row["5'-oh"].upper()
            oh3 = row["3'-oh"].upper()
            ohs.extend([oh5, oh3])
            idx = pikd.find(mseq, max(0, pos - 6))
            if idx == -1:
                idx = pikd.find(mseq)
            if int(row["frag"]) > 1:
                jlist.append((idx - 4, idx, oh5))
                all_junc.append((idx - 4, idx, f"L{int(lib)}F{int(row['frag'])}:{oh5}"))
                for k in range(idx - 4, idx):
                    all_junc_nt.add(k)
            pos = idx + len(mseq)
        junctions_by_lib[int(lib)] = jlist
        uniq_ohs = list(dict.fromkeys(ohs))
        v1_fidelities[f"L{int(lib)}"] = round(float(score_overhang_set(uniq_ohs, enzyme="BsaI")), 4)

    # Compare against automated v2 planner fidelities
    cfg = DesignConfig.from_yaml(design_yaml)
    auto_plan = plan_fragments(pikd, cfg)
    v2_fidelities = {f"L{k}": round(float(v), 4) for k, v in auto_plan.sublibrary_fidelities.items()}

    # 2. Load AVR-Pik & Pikh-1 empirical variant tables and break down indel classes
    df = pd.read_csv(avrpik_variants_csv)
    total_reads = int(df["count"].sum())
    fs = df[df["is_frameshift"]].copy()
    fs["delta"] = fs["nt_seq"].str.len() - L
    fs_reads = int(fs["count"].sum())

    size_classes = [
        ("small_1_to_3bp", "Small indels (1-3 bp, oligo/PCR)", fs["delta"].isin([-3, -2, -1, 1, 2, 3])),
        ("medium_del_4_to_30bp", "Medium deletions (-4 to -30 nt)", (fs["delta"] <= -4) & (fs["delta"] >= -30)),
        ("large_del_ge_31bp", "Large deletions (<= -31 nt)", fs["delta"] <= -31),
        ("insertions_ge_4bp", "Insertions (>= +4 nt)", fs["delta"] >= 4),
    ]
    indel_breakdown = {}
    for key, label, mask in size_classes:
        cnt = int(fs.loc[mask, "count"].sum())
        indel_breakdown[key] = {
            "label": label,
            "reads": cnt,
            "pct_all_reads": round(cnt / total_reads * 100.0, 2),
            "pct_indels": round(cnt / fs_reads * 100.0, 1),
        }

    # Pikh-1 oxo-epPCR indel baseline
    pikh_df = pd.read_csv(pikh_variants_csv)
    pikh_total = int(pikh_df["count"].sum())
    pikh_fs = pikh_df[pikh_df["is_frameshift"]].copy()
    pikh_fs["delta"] = pikh_fs["nt_seq"].str.len() - 234
    pikh_breakdown = {
        "total_reads": pikh_total,
        "total_indel_reads": int(pikh_fs["count"].sum()),
        "total_indel_pct": round(float(pikh_fs["count"].sum()) / pikh_total * 100.0, 2),
        "small_1_to_3bp_pct": round(float(pikh_fs.loc[pikh_fs["delta"].isin([-3, -2, -1, 1, 2, 3]), "count"].sum()) / pikh_total * 100.0, 2),
        "del_ge_4bp_pct": round(float(pikh_fs.loc[pikh_fs["delta"] <= -4, "count"].sum()) / pikh_total * 100.0, 2),
    }

    # 3. Spatial profile of -1 nt deletions along 276-nt CDS
    del1_df = fs[fs["delta"] == -1]
    del1_profile = np.zeros(L, dtype=int)
    del1_valid = 0
    del1_in_junc = 0
    del1_homopoly = 0
    for seq, cnt in zip(del1_df["nt_seq"], del1_df["count"]):
        pos, cost, ambig = _locate_single_del(seq, ref_list)
        if cost > 15:
            continue
        c = int(cnt)
        del1_valid += c
        del1_profile[pos] += c
        if pos in all_junc_nt:
            del1_in_junc += c
        if ambig > 1:
            del1_homopoly += c

    # 4. Medium deletions (-4 to -30 nt) junction overlap
    med_df = fs[(fs["delta"] <= -4) & (fs["delta"] >= -30)]
    med_valid = 0
    med_junc_overlap = 0
    for seq, cnt in zip(med_df["nt_seq"], med_df["count"]):
        gs, ge, mm = _find_best_single_gap(seq, ref_list)
        if mm > 15:
            continue
        c = int(cnt)
        med_valid += c
        if any(not (ge < js - 2 or gs > je + 2) for js, je, _ in all_junc):
            med_junc_overlap += c

    # 5. Large deletions (<= -31 nt) breakpoint profile & junction enrichment
    vec_ends = [(0, 4, "VEC5:AATG"), (272, 276, "VEC3:GCTT")]
    all_j_plus_vec = all_junc + vec_ends
    large_df = fs[fs["delta"] <= -31]
    large_valid = 0
    large_both_junc = 0
    large_one_junc = 0
    large_breakpoint_profile = np.zeros(L + 1, dtype=int)
    for seq, cnt in zip(large_df["nt_seq"], large_df["count"]):
        gs, ge, mm = _find_best_single_gap(seq, ref_list)
        if mm > 15:
            continue
        c = int(cnt)
        large_valid += c
        large_breakpoint_profile[min(L, gs)] += c
        large_breakpoint_profile[min(L, ge)] += c
        s_hit = any(js - 3 <= gs <= je + 3 for js, je, _ in all_j_plus_vec)
        e_hit = any(js - 3 <= ge <= je + 3 for js, je, _ in all_j_plus_vec)
        if s_hit and e_hit:
            large_both_junc += c
        elif s_hit or e_hit:
            large_one_junc += c

    # 6. Major mis-ligation species + deep forensics of the -111 nt L1M0_R mispriming chimera
    d111 = fs[fs["delta"] == -111]
    d111_reads = int(d111["count"].sum())
    ctga_cnt = 0
    caga_cnt = 0
    t227c_d111 = 0
    for seq, cnt in zip(d111["nt_seq"], d111["count"]):
        s = seq.upper()
        c = int(cnt)
        if len(s) >= 120:
            j4 = s[91:95]
            if j4 == "CTGA":
                ctga_cnt += c
            elif j4 == "CAGA":
                caga_cnt += c
            if s[227 - 111] == "C":
                t227c_d111 += c

    fl = df[~df["is_frameshift"] & (df["fate"] != "ambiguous_N")]
    fl_tot = int(fl["count"].sum())
    t227c_fl = sum(
        int(c) for s, c in zip(fl["nt_seq"], fl["count"])
        if isinstance(s, str) and len(s) == L and s.upper()[227] == "C"
    )

    major_species = [
        {
            "delta_nt": -111,
            "reads": d111_reads,
            "pct_all_reads": round(d111_reads / total_reads * 100.0, 2),
            "junction_pair": "L1 F2 (CAGA) x L2 F5 (CTGA)",
            "pryor_offtarget_count": int(mat.loc["CAGA", rev_comp("CTGA")]),
            "mechanism": "L1M0_R internal mispriming at nt 221-231 + CAGA/CTGA mismatch ligation",
        },
        {
            "delta_nt": -182,
            "reads": int(fs.loc[fs["delta"] == -182, "count"].sum()),
            "pct_all_reads": round(float(fs.loc[fs["delta"] == -182, "count"].sum()) / total_reads * 100.0, 2),
            "junction_pair": "L1 F1 (GAGA) -> L1 F6 (GATT)",
            "pryor_offtarget_count": int(mat.loc["GAGA", rev_comp("GATT")]),
            "mechanism": "Intra-L1 fragment skip (F2-F5 skipped)",
        },
        {
            "delta_nt": -171,
            "reads": int(fs.loc[fs["delta"] == -171, "count"].sum()),
            "pct_all_reads": round(float(fs.loc[fs["delta"] == -171, "count"].sum()) / total_reads * 100.0, 2),
            "junction_pair": "Vec5 (AATG) -> L3 F5 (ATGA)",
            "pryor_offtarget_count": int(mat.loc["AATG", rev_comp("ATGA")]),
            "mechanism": "Shifted ATG microhomology skip (L3 F1-F4 skipped)",
        },
        {
            "delta_nt": -208,
            "reads": int(fs.loc[fs["delta"] == -208, "count"].sum()),
            "pct_all_reads": round(float(fs.loc[fs["delta"] == -208, "count"].sum()) / total_reads * 100.0, 2),
            "junction_pair": "Vec5 (AATG) -> L2 F5 (nt 208)",
            "pryor_offtarget_count": 0,
            "mechanism": "Vector-to-L2 F5 skip (F1-F4 skipped)",
        },
        {
            "delta_nt": -48,
            "reads": int(fs.loc[fs["delta"] == -48, "count"].sum()),
            "pct_all_reads": round(float(fs.loc[fs["delta"] == -48, "count"].sum()) / total_reads * 100.0, 2),
            "junction_pair": "L1 F5 (GATT) -> Vec3 (GCTT)",
            "pryor_offtarget_count": int(mat.loc["GATT", rev_comp("GCTT")]),
            "mechanism": "Top Pryor 2020 predicted off-target clash in manual L1 (F6 skipped)",
        },
    ]

    # 7. Retrospective audit of v1 prototype primers under nnk-oligo v2 check_orthogonality
    v1_p = pd.read_csv(v1_primers_csv)
    p_names = v1_p["primer_name"].tolist()
    p_seqs = v1_p["primer_seq"].str.upper().tolist()
    failed_v1_primers = []
    for i, (n, s) in enumerate(zip(p_names, p_seqs)):
        others = p_seqs[:i] + p_seqs[i + 1 :]
        if not check_orthogonality(s, others, forbidden_templates=[pikd, pika_13], enzyme_spec=ENZYMES["BsaI"]):
            failed_v1_primers.append(n)

    # Symmetric audit of v2 auto-generated primers for AVR-PikD
    from nnk_oligo import generate_mutant_fragments, generate_primer_dataframe
    v2_mut_df = generate_mutant_fragments(auto_plan.fragments_df, pikd, max_muts=cfg.max_mutations_per_fragment)
    v2_primers_df = generate_primer_dataframe(
        v2_mut_df,
        pikd,
        name_prefix=cfg.primers.prefix,
        primer_length=cfg.primers.length,
        target_tm=cfg.primers.target_tm,
        tm_source=cfg.primers.tm_source,
        enzyme=cfg.enzyme,
        seed=cfg.primers.seed,
        extra_forbidden_seqs=[pika_13],
    )
    v2_seqs = v2_primers_df["primer_seq"].str.upper().tolist()
    v2_passed = sum(
        1
        for i, s in enumerate(v2_seqs)
        if check_orthogonality(s, v2_seqs[:i] + v2_seqs[i + 1 :], forbidden_templates=[pikd, pika_13], enzyme_spec=ENZYMES["BsaI"])
    )

    # 8. Empirical depletion at NNK-induced BsaI hazard codon 88 (K88E/M/Q/W)
    aa_counts: dict[tuple[int, str], int] = {}
    for aa_seq, cnt in zip(fl["aa_seq"], fl["count"]):
        if not isinstance(aa_seq, str) or len(aa_seq) != len(wt_aa):
            continue
        c = int(cnt)
        for pos1, (w, m) in enumerate(zip(wt_aa, aa_seq), start=1):
            if w != m and m != "*":
                aa_counts[(pos1, m)] = aa_counts.get((pos1, m), 0) + c

    nnk_codons = [a + b + c for a in "ACGT" for b in "ACGT" for c in "GT"]
    s0 = (88 - 1) * 3
    bsai_88, non_bsai_88 = set(), set()
    for cod in nnk_codons:
        aa = CODON_TABLE[cod]
        if aa == "*" or aa == wt_aa[87]:
            continue
        win = pikd[max(0, s0 - 6) : s0] + cod + pikd[s0 + 3 : min(L, s0 + 9)]
        if "GGTCTC" in win or "GAGACC" in win:
            bsai_88.add(aa)
        else:
            non_bsai_88.add(aa)
    blocked_88 = sorted(bsai_88 - non_bsai_88)
    non_blocked_88_counts = [aa_counts.get((88, a), 0) for a in sorted(non_bsai_88)]
    site88_median = float(np.median(non_blocked_88_counts))
    codon88_bsai_depletion = {
        "site": "K88",
        "non_bsai_median_reads": round(site88_median, 1),
        "blocked_subs": {
            f"K88{aa}": {
                "reads": int(aa_counts.get((88, aa), 0)),
                "ratio_vs_site_median": round(float(aa_counts.get((88, aa), 0)) / max(1.0, site88_median), 2),
            }
            for aa in blocked_88
        },
        "mean_blocked_ratio": round(
            float(np.mean([aa_counts.get((88, aa), 0) / max(1.0, site88_median) for aa in blocked_88])), 2
        ),
    }

    return {
        "total_extracted_reads": total_reads,
        "total_indel_reads": fs_reads,
        "total_indel_pct": round(fs_reads / total_reads * 100.0, 2),
        "indel_breakdown": indel_breakdown,
        "pikh1_oxo_baseline": pikh_breakdown,
        "del1_valid_reads": del1_valid,
        "del1_in_gg_junction_pct": round(del1_in_junc / max(1, del1_valid) * 100.0, 1),
        "del1_gg_junction_enrichment": round((del1_in_junc / max(1, del1_valid)) / (len(all_junc_nt) / L), 2),
        "del1_homopolymer_pct": round(del1_homopoly / max(1, del1_valid) * 100.0, 1),
        "med_del_valid_reads": med_valid,
        "med_del_gg_junction_overlap_pct": round(med_junc_overlap / max(1, med_valid) * 100.0, 1),
        "large_del_valid_reads": large_valid,
        "large_del_both_endpoints_at_junc_pct": round(large_both_junc / max(1, large_valid) * 100.0, 1),
        "large_del_any_endpoint_at_junc_pct": round((large_both_junc + large_one_junc) / max(1, large_valid) * 100.0, 1),
        "d111_chimera_forensics": {
            "reads": d111_reads,
            "ctga_reads": ctga_cnt,
            "caga_reads": caga_cnt,
            "ctga_pct": round(ctga_cnt / max(1, ctga_cnt + caga_cnt) * 100.0, 1),
            "caga_pct": round(caga_cnt / max(1, ctga_cnt + caga_cnt) * 100.0, 1),
            "t227c_in_d111_pct": round(t227c_d111 / max(1, d111_reads) * 100.0, 2),
            "t227c_in_full_length_pct": round(t227c_fl / max(1, fl_tot) * 100.0, 3),
            "t227c_enrichment_fold": round((t227c_d111 / max(1, d111_reads)) / max(1e-6, t227c_fl / max(1, fl_tot)), 1),
        },
        "major_species": major_species,
        "v1_vs_v2_upgrades": {
            "v1_manual_fidelities": v1_fidelities,
            "v2_auto_fidelities": v2_fidelities,
            "v1_primers_total": len(p_names),
            "v1_primers_passed_v2_check": len(p_names) - len(failed_v1_primers),
            "v1_primers_failed_v2_check": len(failed_v1_primers),
            "v1_failed_primer_names": failed_v1_primers,
            "v2_primers_total": len(v2_seqs),
            "v2_primers_passed_v2_check": v2_passed,
            "codon88_bsai_depletion": codon88_bsai_depletion,
        },
        # Raw arrays for plotting (stripped before JSON serialization)
        "_arrays": {
            "del1_profile": del1_profile,
            "large_breakpoint_profile": large_breakpoint_profile,
            "junctions_by_lib": junctions_by_lib,
            "codon88_non_bsai_counts": non_blocked_88_counts,
        },
    }
