"""
Retrospective `gg-nnk` v2 quality-control audit of the real experimentally ordered
v1 AVR-PikA/D oligo pool, fragment split, IDT Excel order, and 16-primer matrix.

Reads the 4 archived experimental v1 files in `paper/references/v1_experimental/`:
  - `AVR-Pik_fragments.xlsx` (21 rows: 18 AVR-PikD + 3 AVR-PikA F2)
  - `all_oligos_3-libs_no_stop.csv` (2,185 oligos: 1,880 AVR-PikD + 305 AVR-PikA)
  - `all_oligos_3-libs_idt_no_stop.xlsx` (2,185 IDT oPool order rows)
  - `primers.csv` (16 experimental primers: 7 Fwd + 9 Rev)

Runs every `gg-nnk` v2 validation check (order consistency, length bounds,
16 x 5 primer orthogonality & template-mispriming audit, amplification specificity,
6/6 sub-library in silico Golden Gate CDS & plasmid assembly, Pryor 2020 overhang
off-target clash profiling, mutant alignment, and NNK-induced BsaI hazard scanning)
and exports tidy JSON/CSV tables for Supplemental Figure S1 and the manuscript.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from Bio import SeqIO

from gg_nnk import (
    DesignConfig,
    load_reference_fastas,
    plan_fragments,
)
from gg_nnk.design import load_fidelity_matrix, score_overhang_set
from gg_nnk.handles import calc_local_tm, check_orthogonality
from gg_nnk.models import get_enzyme, rev_comp, translate_dna
from gg_nnk.mutate import _resolve_fragment_positions, scan_type_iis_hazards
from gg_nnk.validate import (
    assemble_sublibrary_insilico,
    circular_sequences_equal,
    digest_acceptor_vector,
    verify_library,
)


def _enrich_v1_oligos(
    oligo_df: pd.DataFrame,
    ref_seq_by_lib: dict[int, str],
) -> pd.DataFrame:
    """
    Attach exact `ref_start_nt` and 1-indexed `mut_codons` columns to a legacy v1
    oligo DataFrame so `gg-nnk` v2's `verify_library` and `scan_type_iis_hazards`
    report exact global codon coordinates.
    """
    df = oligo_df.copy().reset_index(drop=True)

    # Resolve exact start position per (library, frag) using the WT rows for each library
    pos_map: dict[tuple[int, int], int] = {}
    for lib_id, ref_seq in sorted(ref_seq_by_lib.items()):
        wt_lib = df[(df["library"] == lib_id) & (df["n_mut_codons"] == 0)].copy()
        coords = _resolve_fragment_positions(wt_lib, ref_seq)
        for (_, row), (start_nt, _) in zip(wt_lib.iterrows(), coords):
            pos_map[(int(row["library"]), int(row["frag"]))] = int(start_nt)

    ref_starts: list[int] = []
    mut_codons_list: list[str] = []
    for _, row in df.iterrows():
        lib_id = int(row["library"])
        frag_id = int(row["frag"])
        start_nt = pos_map[(lib_id, frag_id)]
        ref_starts.append(start_nt)

        mseq = str(row["mut_seq"]).upper()
        wt_seq = ref_seq_by_lib[lib_id].upper()
        codons_1idx: list[str] = []
        for i in range(0, len(mseq) - 2):
            global_nt = start_nt + i
            if global_nt % 3 != 0:
                continue
            tri = mseq[i : i + 3]
            if any(ch not in "ACGT" for ch in tri) or tri != wt_seq[global_nt : global_nt + 3]:
                codons_1idx.append(str(global_nt // 3 + 1))
        mut_codons_list.append(",".join(codons_1idx))

    df["ref_start_nt"] = ref_starts
    df["mut_codons"] = mut_codons_list
    return df


def audit_primer_matrix_detailed(
    primer_df: pd.DataFrame,
    templates: dict[str, str],
    enzyme: str = "BsaI",
    max_shared_kmer: int = 8,
    max_3p_kmer: int = 5,
    max_template_kmer: int = 9,
    max_template_3p_kmer: int = 6,
) -> list[dict[str, Any]]:
    """
    Decompose `gg_nnk.handles.check_orthogonality` into its 5 individual rules for
    every primer so each PASS/FAIL cell can be audited and plotted with exact hit text.
    """
    spec = get_enzyme(enzyme)
    seqs = primer_df["primer_seq"].astype(str).str.upper().tolist()
    names = primer_df["primer_name"].astype(str).tolist()
    template_seqs = list(templates.values())

    records: list[dict[str, Any]] = []
    for idx, (_, prow) in enumerate(primer_df.iterrows()):
        name = names[idx]
        short_name = name.replace("AVR-Pik_NNK_", "")
        seq = seqs[idx]
        rev_s = rev_comp(seq)

        # Rule 1: Self-complementarity
        self_hits: list[str] = []
        for i in range(len(seq) - max_shared_kmer + 1):
            kmer = seq[i : i + max_shared_kmer]
            if kmer in rev_s:
                self_hits.append(f"{max_shared_kmer}-mer:{kmer}")
        if seq[-max_3p_kmer:] in rev_s:
            self_hits.append(f"3'{max_3p_kmer}-mer:{seq[-max_3p_kmer:]}")
        pass_self = len(self_hits) == 0

        # Rule 2: Type IIS enzyme site safety (internal or handle-site junction)
        enz_hits: list[str] = []
        sf, sr = spec.site_f, spec.site_r
        if sf in seq or sr in seq:
            enz_hits.append(f"internal_{spec.name}")
        fwd_junc = seq + sf
        rev_junc = sr + rev_s
        if fwd_junc.count(sf) != 1 or sr in fwd_junc:
            enz_hits.append(f"fwd_junction_{spec.name}")
        if rev_junc.count(sr) != 1 or sf in rev_junc:
            enz_hits.append(f"rev_junction_{spec.name}")
        pass_enz = len(enz_hits) == 0

        # Rule 3: Template mispriming (internal 9-mer or 3' 6-mer on + or - strand)
        tmpl_hits: list[str] = []
        tmpl_hit_summary = ""
        for tname, tseq in templates.items():
            t_u = tseq.upper()
            t_rc = rev_comp(t_u)
            for strand, target in [("+", t_u), ("-", t_rc)]:
                for i in range(len(seq) - max_template_kmer + 1):
                    kmer = seq[i : i + max_template_kmer]
                    pos = target.find(kmer)
                    if pos != -1:
                        tmpl_hits.append(f"{tname}({strand}) {max_template_kmer}-mer {kmer}@{pos}")
                tail = seq[-max_template_3p_kmer:]
                pos = target.find(tail)
                if pos != -1:
                    # Convert minus-strand coordinate back to plus-strand 0-based interval
                    if strand == "+":
                        nt_label = f"nt {pos + 1}-{pos + max_template_3p_kmer}"
                    else:
                        p_end = len(t_u) - pos
                        p_start = p_end - max_template_3p_kmer + 1
                        nt_label = f"nt {p_start}-{p_end}"
                    tmpl_hits.append(f"{tname}({strand}) 3'6-mer {tail} ({nt_label})")
                    if not tmpl_hit_summary:
                        tmpl_hit_summary = f"3'6-mer {tail} ({strand}, {nt_label})"
        pass_tmpl = len(tmpl_hits) == 0

        # Rule 4 & Rule 5: Pairwise homology & pairwise cross-dimer against all other primers
        homol_hits: list[str] = []
        homol_partners: list[str] = []
        xdimer_hits: list[str] = []
        xdimer_partners: list[str] = []
        for j, other_seq in enumerate(seqs):
            if j == idx:
                continue
            other_short = names[j].replace("AVR-Pik_NNK_", "")
            rev_o = rev_comp(other_seq)

            # Homology
            h_found = False
            for i in range(len(seq) - max_shared_kmer + 1):
                kmer = seq[i : i + max_shared_kmer]
                if kmer in other_seq:
                    homol_hits.append(f"{other_short}:{max_shared_kmer}-mer({kmer})")
                    h_found = True
            if seq[-max_3p_kmer:] in other_seq:
                homol_hits.append(f"{other_short}:self3'({seq[-max_3p_kmer:]})")
                h_found = True
            if other_seq[-max_3p_kmer:] in seq:
                homol_hits.append(f"{other_short}:other3'({other_seq[-max_3p_kmer:]})")
                h_found = True
            if h_found:
                homol_partners.append(other_short)

            # Cross-dimer
            x_found = False
            for i in range(len(seq) - max_shared_kmer + 1):
                kmer = seq[i : i + max_shared_kmer]
                if kmer in rev_o:
                    xdimer_hits.append(f"{other_short}:{max_shared_kmer}-mer({kmer})")
                    x_found = True
            if seq[-max_3p_kmer:] in rev_o:
                xdimer_hits.append(f"{other_short}:self3'({seq[-max_3p_kmer:]})")
                x_found = True
            if other_seq[-max_3p_kmer:] in rev_s:
                xdimer_hits.append(f"{other_short}:other3'({other_seq[-max_3p_kmer:]})")
                x_found = True
            if x_found:
                xdimer_partners.append(other_short)

        pass_homol = len(homol_hits) == 0
        pass_xdimer = len(xdimer_hits) == 0

        # Exact equivalence check against gg_nnk.handles.check_orthogonality
        others = [seqs[j] for j in range(len(seqs)) if j != idx]
        overall_v2 = check_orthogonality(
            seq,
            others,
            forbidden_templates=template_seqs,
            enzyme_spec=spec,
            max_shared_kmer=max_shared_kmer,
            max_3p_kmer=max_3p_kmer,
            max_template_kmer=max_template_kmer,
            max_template_3p_kmer=max_template_3p_kmer,
        )
        overall_rules = pass_self and pass_enz and pass_tmpl and pass_homol and pass_xdimer
        assert overall_v2 == overall_rules, f"Rule decomposition mismatch on {name}"

        records.append(
            {
                "primer_name": name,
                "short_name": short_name,
                "role": "Fwd" if pd.notna(prow["frag"]) else "Rev",
                "primer_seq": seq,
                "length_nt": len(seq),
                "v1_tm_c": float(prow["tm"]),
                "v2_local_q5_tm_c": round(float(calc_local_tm(seq, conc_nm=500, polymerase="q5")), 2),
                "pass_self_dimer": pass_self,
                "pass_enzyme_site": pass_enz,
                "pass_template_mispriming": pass_tmpl,
                "pass_pairwise_homology": pass_homol,
                "pass_pairwise_cross_dimer": pass_xdimer,
                "overall_pass": overall_v2,
                "template_hit_summary": tmpl_hit_summary,
                "template_hits": "; ".join(dict.fromkeys(tmpl_hits)),
                "homology_partners": ", ".join(dict.fromkeys(homol_partners)),
                "homology_hits": "; ".join(dict.fromkeys(homol_hits)),
                "cross_dimer_partners": ", ".join(dict.fromkeys(xdimer_partners)),
            }
        )
    return records


def audit_overhang_clashes(
    v1_frags_pikd: pd.DataFrame,
    pikd_seq: str,
    design_yaml: Path,
    enzyme: str = "BsaI",
) -> dict[str, Any]:
    """
    Compute Pryor 2020 fidelity and enumerate all off-target overhang ligation clashes
    for the manual v1 fragment split vs. the automated `gg-nnk` v2 planner.
    """
    mat = load_fidelity_matrix(enzyme)

    def _profile_overhang_set(oh_list: list[str]) -> dict[str, Any]:
        uniq = list(dict.fromkeys(o.upper() for o in oh_list))
        fid = round(float(score_overhang_set(uniq, matrix=mat, enzyme=enzyme)), 4)

        # Pairwise off-target ligation counts between distinct overhang junctions (A != B)
        # or self-palindrome ligation (A with A itself instead of rc(A)).
        clashes: list[dict[str, Any]] = []
        total_offtarget = 0
        total_correct = 0
        for oh in uniq:
            total_correct += int(mat[oh][rev_comp(oh)])

        for i in range(len(uniq)):
            a = uniq[i]
            ra = rev_comp(a)
            # Self-clash (a with a, or ra with ra)
            self_cnt = int(mat[a][a]) + int(mat[ra][ra])
            if self_cnt > 0:
                total_offtarget += self_cnt
                clashes.append(
                    {
                        "pair": f"{a}×{a}",
                        "oh_a": a,
                        "oh_b": a,
                        "offtarget_count": self_cnt,
                        "breakdown": f"{a}/{a}={int(mat[a][a])}, {ra}/{ra}={int(mat[ra][ra])}",
                    }
                )
            for j in range(i + 1, len(uniq)):
                b = uniq[j]
                rb = rev_comp(b)
                # All 4 mis-ligation orientations between junction i and junction j
                c1 = int(mat[a][b])
                c2 = int(mat[a][rb])
                c3 = int(mat[ra][b])
                c4 = int(mat[ra][rb])
                tot = c1 + c2 + c3 + c4
                if tot > 0:
                    total_offtarget += tot
                    parts = []
                    for lbl, val in [
                        (f"{a}/{b}", c1),
                        (f"{a}/{rb}", c2),
                        (f"{ra}/{b}", c3),
                        (f"{ra}/{rb}", c4),
                    ]:
                        if val > 0:
                            parts.append(f"{lbl}={val}")
                    clashes.append(
                        {
                            "pair": f"{a}×{b}",
                            "oh_a": a,
                            "oh_b": b,
                            "offtarget_count": tot,
                            "breakdown": ", ".join(parts),
                        }
                    )
        clashes.sort(key=lambda d: (-d["offtarget_count"], d["pair"]))
        return {
            "overhangs": uniq,
            "fidelity": fid,
            "total_correct_counts": total_correct,
            "total_offtarget_counts": total_offtarget,
            "clashes": clashes,
        }

    v1_by_lib: dict[str, Any] = {}
    for lib_id, grp in v1_frags_pikd.groupby("library", sort=True):
        ohs: list[str] = []
        for _, row in grp.sort_values("frag").iterrows():
            ohs.append(str(row["5'-oh"]).upper())
            ohs.append(str(row["3'-oh"]).upper())
        v1_by_lib[f"L{int(lib_id)}"] = _profile_overhang_set(ohs)

    cfg = DesignConfig.from_yaml(design_yaml)
    auto_plan = plan_fragments(pikd_seq, cfg)
    v2_by_lib: dict[str, Any] = {}
    for lib_id, grp in auto_plan.fragments_df.groupby("library", sort=True):
        ohs = []
        for _, row in grp.sort_values("frag").iterrows():
            ohs.append(str(row["5'-oh"]).upper())
            ohs.append(str(row["3'-oh"]).upper())
        v2_by_lib[f"L{int(lib_id)}"] = _profile_overhang_set(ohs)

    return {"v1_manual": v1_by_lib, "v2_auto_planner": v2_by_lib}


def run_v1_experimental_qc_audit(
    v1_dir: Path,
    ref_dir: Path,
    design_yaml: Path,
    golden_plasmid_gb: Path,
    out_json: Path | None = None,
    out_primer_csv: Path | None = None,
) -> dict[str, Any]:
    """Run the complete v2 QC audit on the 4 archived experimental v1 AVR-PikA/D files."""
    frags_xlsx = v1_dir / "AVR-Pik_fragments.xlsx"
    oligos_csv = v1_dir / "all_oligos_3-libs_no_stop.csv"
    idt_xlsx = v1_dir / "all_oligos_3-libs_idt_no_stop.xlsx"
    primers_csv = v1_dir / "primers.csv"

    frags_raw = pd.read_excel(frags_xlsx)
    oligos_raw = pd.read_csv(oligos_csv)
    idt_raw = pd.read_excel(idt_xlsx)
    primers_raw = pd.read_csv(primers_csv)

    refs = load_reference_fastas(
        [
            ref_dir / "avr-pikd.fasta",
            ref_dir / "avr-pika_l1_l3.fasta",
            ref_dir / "avr-pika_l2.fasta",
        ]
    )
    pikd_seq = refs["avr-pikd"].upper()
    pika_l1_l3 = refs["avr-pika_l1_l3"].upper()
    pika_l2 = refs["avr-pika_l2"].upper()
    wt_aa = translate_dna(pikd_seq)

    cfg = DesignConfig.from_yaml(design_yaml)
    vec_path = cfg.resolve_path(cfg.acceptor_vector)
    assert vec_path is not None and vec_path.exists()
    vec_digest = digest_acceptor_vector(vec_path, enzyme=cfg.enzyme)
    golden_rec = SeqIO.read(str(golden_plasmid_gb), "genbank")
    golden_seq = str(golden_rec.seq).upper()

    # 1. Order consistency & composition across all 2,185 oligos
    idt_exact_match = (
        "Sequence" in idt_raw.columns
        and len(idt_raw) == len(oligos_raw)
        and idt_raw["Sequence"].astype(str).equals(oligos_raw["full_oligo"].astype(str))
    )
    lengths = oligos_raw["full_oligo"].astype(str).str.len()

    # Check fragments.xlsx matches all 21 WT rows in all_oligos_3-libs_no_stop.csv
    wt_rows = oligos_raw[oligos_raw["n_mut_codons"] == 0][
        ["library", "frag", "origin", "mut_seq", "5'-oh", "3'-oh"]
    ].sort_values(["origin", "library", "frag"]).reset_index(drop=True)
    frags_cmp = frags_raw[
        ["library", "frag", "origin", "mut_seq", "5'-oh", "3'-oh"]
    ].sort_values(["origin", "library", "frag"]).reset_index(drop=True)
    fragments_wt_match = wt_rows.equals(frags_cmp)

    # Counts by (library, n_mut_codons) and by origin
    counts_by_lib_mut: dict[str, dict[str, int]] = {}
    for lib_id in sorted(oligos_raw["library"].unique()):
        sub = oligos_raw[oligos_raw["library"] == lib_id]
        counts_by_lib_mut[f"L{int(lib_id)}"] = {
            f"M{int(m)}": int((sub["n_mut_codons"] == m).sum())
            for m in sorted(sub["n_mut_codons"].unique())
        }

    order_summary = {
        "total_oligos": int(len(oligos_raw)),
        "avrpikd_oligos": int((oligos_raw["origin_code"] == "D").sum()),
        "avrpika_f2_oligos": int((oligos_raw["origin_code"] == "A").sum()),
        "idt_excel_rows": int(len(idt_raw)),
        "idt_excel_exact_match": bool(idt_exact_match),
        "fragments_xlsx_rows": int(len(frags_raw)),
        "fragments_wt_exact_match": bool(fragments_wt_match),
        "total_bases": int(lengths.sum()),
        "min_length_nt": int(lengths.min()),
        "median_length_nt": int(lengths.median()),
        "max_length_nt": int(lengths.max()),
        "n_over_150nt": int((lengths > 150).sum()),
        "n_over_350nt": int((lengths > 350).sum()),
        "counts_by_lib_mut": counts_by_lib_mut,
        "lengths_by_lib": {
            f"L{int(lib_id)}": oligos_raw.loc[oligos_raw["library"] == lib_id, "full_oligo"]
            .astype(str)
            .str.len()
            .tolist()
            for lib_id in sorted(oligos_raw["library"].unique())
        },
        "lengths_by_origin": {
            "AVR-PikD": oligos_raw.loc[oligos_raw["origin_code"] == "D", "full_oligo"]
            .astype(str)
            .str.len()
            .tolist(),
            "AVR-PikA": oligos_raw.loc[oligos_raw["origin_code"] == "A", "full_oligo"]
            .astype(str)
            .str.len()
            .tolist(),
        },
    }

    # 2. Enrich AVR-PikD (1,880 oligos) and composite AVR-PikA (1,880 oligos) and run v2 verify_library
    oligos_d = _enrich_v1_oligos(
        oligos_raw[oligos_raw["origin_code"] == "D"],
        {1: pikd_seq, 2: pikd_seq, 3: pikd_seq},
    )
    primers_d = primers_raw[primers_raw["origin"] != "A"].reset_index(drop=True)
    qc_d = verify_library(oligos_d, primers_d, pikd_seq, cfg)

    # Composite AVR-PikA pool: AVR-PikD F1/F3/F4/F5/F6 + AVR-PikA F2 across L1, L2, L3
    oligos_a_raw = pd.concat(
        [
            oligos_raw[(oligos_raw["origin_code"] == "D") & (oligos_raw["frag"] != 2)],
            oligos_raw[(oligos_raw["origin_code"] == "A") & (oligos_raw["frag"] == 2)],
        ],
        ignore_index=True,
    )
    oligos_a = _enrich_v1_oligos(
        oligos_a_raw,
        {1: pika_l1_l3, 2: pika_l2, 3: pika_l1_l3},
    )

    # 3. Verify all 6 sub-library in silico Golden Gate assemblies (AVR-PikD L1-L3 + AVR-PikA L1-L3)
    assembly_checks: list[dict[str, Any]] = []
    for allele, df_al, ref_map in [
        ("AVR-PikD", oligos_d, {1: pikd_seq, 2: pikd_seq, 3: pikd_seq}),
        ("AVR-PikA", oligos_a, {1: pika_l1_l3, 2: pika_l2, 3: pika_l1_l3}),
    ]:
        for lib_id in [1, 2, 3]:
            wt_sub = df_al[(df_al["library"] == lib_id) & (df_al["n_mut_codons"] == 0)]
            res = assemble_sublibrary_insilico(
                wt_sub,
                enzyme=cfg.enzyme,
                vec_5p_oh=vec_digest["vec_5p_oh"],
                vec_3p_oh=vec_digest["vec_3p_oh"],
                vector_digest=vec_digest,
            )
            cds_match = res["assembled_cds"] == ref_map[lib_id]
            plasmid_match = (
                circular_sequences_equal(res["assembled_plasmid"], golden_seq)
                if allele == "AVR-PikD" and res["assembled_plasmid"] is not None
                else None
            )
            assembly_checks.append(
                {
                    "allele": allele,
                    "library": lib_id,
                    "n_fragments": len(res["frag_order"]),
                    "overhangs": res["overhangs"],
                    "predicted_fidelity": res["predicted_fidelity"],
                    "cds_exact_match": bool(cds_match),
                    "golden_plasmid_exact_match": plasmid_match,
                }
            )

    # 4. Verify amplification specificity across ALL 16 primers & ALL 2,185 oligos
    spec_checks: list[dict[str, Any]] = []
    for _, prow in primers_raw.iterrows():
        handle = str(prow["handle_seq"]).upper()
        matched = oligos_raw[oligos_raw["full_oligo"].astype(str).str.contains(handle, regex=False)]
        if pd.notna(prow["frag"]):
            expected = {(int(prow["frag"]), str(prow["origin"]))}
            got = {
                (int(r["frag"]), str(r["origin_code"]))
                for _, r in matched[["frag", "origin_code"]].drop_duplicates().iterrows()
            }
            ok = got == expected
        else:
            expected = {(int(prow["lib"]), int(prow["muts"]))}
            got = {
                (int(r["library"]), int(r["n_mut_codons"]))
                for _, r in matched[["library", "n_mut_codons"]].drop_duplicates().iterrows()
            }
            ok = got == expected
        spec_checks.append(
            {
                "primer_name": str(prow["primer_name"]),
                "matched_oligos": int(len(matched)),
                "specificity_pass": bool(ok),
            }
        )

    # 5. Detailed 16-primer x 5-rule orthogonality audit
    primer_audit = audit_primer_matrix_detailed(
        primers_raw,
        templates={
            "AVR-PikD": pikd_seq,
            "AVR-PikA_L1L3": pika_l1_l3,
            "AVR-PikA_L2": pika_l2,
        },
        enzyme=cfg.enzyme,
    )
    n_primers_pass = sum(1 for r in primer_audit if r["overall_pass"])
    n_primers_fail = len(primer_audit) - n_primers_pass

    # 6. Pryor 2020 overhang clash profile (v1 manual vs v2 auto-planner)
    frags_pikd = frags_raw[frags_raw["origin"] == "AVR-PikD"].copy()
    overhang_audit = audit_overhang_clashes(frags_pikd, pikd_seq, design_yaml, enzyme=cfg.enzyme)

    # 7. Exact NNK-induced BsaI hazards on the enriched v1 oligos (1-NNK vs 2-NNK)
    haz_d_1mut = scan_type_iis_hazards(
        oligos_d[oligos_d["n_mut_codons"] == 1], pikd_seq, enzyme=cfg.enzyme
    )
    haz_d_all = scan_type_iis_hazards(oligos_d, pikd_seq, enzyme=cfg.enzyme)

    # Also scan AVR-PikA F2 1-mut oligos (for L1/L3 and L2 separately) to see if PikA adds any unique hazard
    haz_a_1mut_extra = []
    seen_d_1mut_keys = {(h.nt_start, h.strand, h.context_seq) for h in haz_d_1mut}
    for lib_id, ref_s in [(1, pika_l1_l3), (2, pika_l2), (3, pika_l1_l3)]:
        sub_a1 = oligos_a[
            (oligos_a["library"] == lib_id)
            & (oligos_a["frag"] == 2)
            & (oligos_a["n_mut_codons"] == 1)
        ]
        for h in scan_type_iis_hazards(sub_a1, ref_s, enzyme=cfg.enzyme):
            k = (h.nt_start, h.strand, h.context_seq)
            if k not in seen_d_1mut_keys:
                seen_d_1mut_keys.add(k)
                haz_a_1mut_extra.append(h)

    # Aggregate 1-NNK hazards by mutated codon (the codon that actually carries NNK in the hazard window)
    # Using exact scan of 1-mut oligos so we attribute cleavage probability cleanly to the exact mutated codon
    per_codon_1nnk: dict[int, dict[str, Any]] = {}
    spec = get_enzyme(cfg.enzyme)
    site_len = len(spec.site_f)
    from gg_nnk.models import iupac_match_probability

    for _, row in oligos_d[oligos_d["n_mut_codons"] == 1].iterrows():
        c_1idx = int(str(row["mut_codons"]))
        oh5 = str(row["5'-oh"]).upper()
        mseq = str(row["mut_seq"]).upper()
        oh3 = str(row["3'-oh"]).upper()
        insert = oh5 + mseq + oh3
        ref_start = int(row["ref_start_nt"])
        # Sum cleavage probabilities across all windows containing NNK in this 1-mut oligo
        # (different sub-libraries covering the same codon have identical local sequence -> take max)
        site_hits: list[dict[str, Any]] = []
        tot_p = 0.0
        for i in range(0, len(insert) - site_len + 1):
            win = insert[i : i + site_len]
            if all(ch in "ACGT" for ch in win):
                continue
            for strand, motif in [("+", spec.site_f), ("-", spec.site_r)]:
                p = iupac_match_probability(win, motif)
                if p > 0.0:
                    tot_p += p
                    site_hits.append(
                        {
                            "global_nt": ref_start + (i - len(oh5)),
                            "strand": strand,
                            "window": win,
                            "cleavage_pct": round(p * 100.0, 2),
                        }
                    )
        if tot_p > 0.0:
            prev = per_codon_1nnk.get(c_1idx)
            if prev is None or tot_p > prev["total_cleavage_prob"]:
                aa = wt_aa[c_1idx - 1]
                per_codon_1nnk[c_1idx] = {
                    "codon_1idx": c_1idx,
                    "wt_residue": f"{aa}{c_1idx}",
                    "wt_codon": pikd_seq[3 * (c_1idx - 1) : 3 * c_1idx],
                    "total_cleavage_prob": round(tot_p, 6),
                    "total_cleavage_pct": round(tot_p * 100.0, 2),
                    "affected_oligos_in_32": int(round(tot_p * 32)),
                    "strands": sorted({h["strand"] for h in site_hits}),
                    "windows": [h["window"] for h in site_hits],
                }

    # Map auto-suggestions from scan_type_iis_hazards onto per_codon_1nnk
    sugg_by_win = {(h.nt_start, h.strand, h.context_seq): h.suggestion for h in haz_d_1mut}
    for rec in per_codon_1nnk.values():
        suggs = []
        for h in haz_d_1mut:
            if rec["codon_1idx"] in h.codon_positions_1idx and h.context_seq in rec["windows"]:
                suggs.append(h.suggestion)
        rec["suggestion"] = suggs[0] if suggs else ""

    codon_1nnk_list = [per_codon_1nnk[c] for c in sorted(per_codon_1nnk)]

    # 2-NNK-only hazards (deduplicated windows from scan_type_iis_hazards not present in 1-NNK set)
    keys_1 = {(h.nt_start, h.strand, h.context_seq) for h in haz_d_1mut}
    haz_d_2mut_only = [h for h in haz_d_all if (h.nt_start, h.strand, h.context_seq) not in keys_1]
    haz_2nnk_list = [
        {
            "nt_start": h.nt_start,
            "strand": h.strand,
            "codons_1idx": h.codon_positions_1idx,
            "center_codon": float(np.mean(h.codon_positions_1idx)),
            "window": h.context_seq,
            "cleavage_pct": round(h.cleavage_fraction * 100.0, 4),
        }
        for h in haz_d_2mut_only
    ]

    bsai_hazard_summary = {
        "wt_internal_bsai_sites": sum(1 for h in haz_d_all if h.kind == "wt_internal"),
        "n_1nnk_hazard_windows_avrpikd": len(haz_d_1mut),
        "n_1nnk_hazard_codons_avrpikd": len(codon_1nnk_list),
        "n_1nnk_extra_windows_avrpika_f2": len(haz_a_1mut_extra),
        "n_2nnk_only_hazard_windows_avrpikd": len(haz_d_2mut_only),
        "n_total_hazard_windows_avrpikd": len(haz_d_all),
        "per_codon_1nnk_hazards": codon_1nnk_list,
        "per_window_2nnk_only_hazards": haz_2nnk_list,
        "avrpika_extra_1nnk_hazards": [
            {
                "nt_start": h.nt_start,
                "strand": h.strand,
                "codons_1idx": h.codon_positions_1idx,
                "context_seq": h.context_seq,
                "cleavage_pct": round(h.cleavage_fraction * 100.0, 2),
            }
            for h in haz_a_1mut_extra
        ],
    }

    # Summarize v2 verify_library output on AVR-PikD
    v2_verify_summary = {
        "passed": qc_d.passed,
        "n_errors": len(qc_d.errors),
        "n_warnings": len(qc_d.warnings),
        "error_categories": {
            cat: sum(1 for e in qc_d.errors if e.check == cat)
            for cat in sorted({e.check for e in qc_d.errors})
        },
        "warning_categories": {
            cat: sum(1 for w in qc_d.warnings if w.check == cat)
            for cat in sorted({w.check for w in qc_d.warnings})
        },
        "errors": [
            {"check": e.check, "message": e.message} for e in qc_d.errors
        ],
    }

    result = {
        "order_summary": order_summary,
        "assembly_checks": assembly_checks,
        "all_6_assemblies_pass": all(a["cds_exact_match"] for a in assembly_checks),
        "all_3_pikd_plasmids_pass": all(
            a["golden_plasmid_exact_match"] is True
            for a in assembly_checks
            if a["allele"] == "AVR-PikD"
        ),
        "primer_specificity_all_pass": all(s["specificity_pass"] for s in spec_checks),
        "primer_specificity": spec_checks,
        "primer_orthogonality_summary": {
            "total_primers": len(primer_audit),
            "n_pass": n_primers_pass,
            "n_fail": n_primers_fail,
            "v1_length_nt": int(primers_raw["primer_seq"].astype(str).str.len().iloc[0]),
            "v1_target_tm_c": float(primers_raw["tm"].iloc[0]),
            "v2_local_q5_tm_range_c": [
                min(r["v2_local_q5_tm_c"] for r in primer_audit),
                max(r["v2_local_q5_tm_c"] for r in primer_audit),
            ],
        },
        "primer_audit": primer_audit,
        "overhang_audit": overhang_audit,
        "bsai_hazards": bsai_hazard_summary,
        "v2_verify_library_avrpikd": v2_verify_summary,
    }

    if out_json is not None:
        out_json.parent.mkdir(parents=True, exist_ok=True)
        # Drop raw length arrays from compact JSON? Keep them in a separate key or compact list
        clean_json = json.loads(json.dumps(result))
        clean_json["order_summary"].pop("lengths_by_lib", None)
        clean_json["order_summary"].pop("lengths_by_origin", None)
        out_json.write_text(json.dumps(clean_json, indent=2), encoding="utf-8")

    if out_primer_csv is not None:
        out_primer_csv.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(primer_audit).to_csv(out_primer_csv, index=False)

    return result


if __name__ == "__main__":
    repo = Path(__file__).resolve().parents[2]
    audit = run_v1_experimental_qc_audit(
        v1_dir=repo / "paper/references/v1_experimental",
        ref_dir=repo / "paper/references",
        design_yaml=repo / "examples/avr_pik/design.yaml",
        golden_plasmid_gb=repo / "examples/avr_pik/pJOG417-CEN_stop_AVR-PikD.gb",
        out_json=repo / "paper/data/processed/v1_qc_audit.json",
        out_primer_csv=repo / "paper/data/processed/v1_primer_audit.csv",
    )
    print("Order:", audit["order_summary"]["total_oligos"], "oligos, IDT exact:", audit["order_summary"]["idt_excel_exact_match"])
    print("Assemblies 6/6 CDS:", audit["all_6_assemblies_pass"], "| 3/3 PikD plasmids:", audit["all_3_pikd_plasmids_pass"])
    print("Primer specificity 16/16:", audit["primer_specificity_all_pass"])
    print("Primer orthogonality:", audit["primer_orthogonality_summary"])
    print("v2 verify_library (PikD):", audit["v2_verify_library_avrpikd"]["passed"], audit["v2_verify_library_avrpikd"]["error_categories"], audit["v2_verify_library_avrpikd"]["warning_categories"])
    print("BsaI 1-NNK codons:", len(audit["bsai_hazards"]["per_codon_1nnk_hazards"]), "| 2-NNK-only windows:", audit["bsai_hazards"]["n_2nnk_only_hazard_windows_avrpikd"])
    for h in audit["bsai_hazards"]["per_codon_1nnk_hazards"]:
        print(f"  {h['wt_residue']} ({h['wt_codon']}): {h['total_cleavage_pct']}% ({h['affected_oligos_in_32']}/32 NNK) {h['windows']}")
    print("\nOverhang clashes:")
    for lib, info in audit["overhang_audit"]["v1_manual"].items():
        print(f"  v1 {lib} fid={info['fidelity']} total_off={info['total_offtarget_counts']}: {info['clashes'][:4]}")
    for lib, info in audit["overhang_audit"]["v2_auto_planner"].items():
        print(f"  v2 {lib} fid={info['fidelity']} total_off={info['total_offtarget_counts']}")
