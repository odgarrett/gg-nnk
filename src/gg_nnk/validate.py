"""In silico Golden Gate assembly, primer-matrix auditing, and structured QC verification."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pandas as pd
from Bio import SeqIO

from .assemble import compare_pooling_costs
from .design import load_fidelity_matrix, score_overhang_set
from .handles import check_orthogonality
from .models import (
    DesignConfig,
    EnzymeSpec,
    IUPAC_BASES,
    QCIssue,
    QCReport,
    get_enzyme,
    rev_comp,
    translate_dna,
)
from .mutate import scan_type_iis_hazards


def circular_sequences_equal(seq_a: str, seq_b: str) -> bool:
    """Return True if two circular DNA sequences are identical up to origin rotation."""
    a = seq_a.upper()
    b = seq_b.upper()
    if len(a) != len(b):
        return False
    return b in (a + a) or rev_comp(b) in (a + a)


def digest_acceptor_vector(
    vector_path: str | Path,
    enzyme: str = "BsaI",
    spacer_len: int | None = None,
) -> dict[str, Any]:
    """
    Digest a circular GenBank/FASTA acceptor plasmid in silico with a Type IIS enzyme.

    Expects two convergent Type IIS sites flanking a stuffer cassette:
      - `site_r` (upstream of stuffer) cuts 5' of itself, exposing `vec_5p_oh` on the backbone.
      - `site_f` (downstream of stuffer) cuts 3' of itself, exposing `vec_3p_oh` on the backbone.
    """
    spec: EnzymeSpec = get_enzyme(enzyme)
    sp = spec.spacer_len if spacer_len is None else spacer_len
    oh_len = spec.overhang_len

    p = Path(vector_path)
    fmt = "genbank" if p.suffix.lower() in {".gb", ".gbk", ".genbank"} else "fasta"
    record = SeqIO.read(str(p), fmt)
    seq = str(record.seq).upper()
    n = len(seq)
    doubled = seq + seq

    site_f_pos: list[int] = []
    start = 0
    while True:
        idx = doubled.find(spec.site_f, start, n + len(spec.site_f) - 1)
        if idx == -1 or idx >= n:
            break
        site_f_pos.append(idx)
        start = idx + 1

    site_r_pos: list[int] = []
    start = 0
    while True:
        idx = doubled.find(spec.site_r, start, n + len(spec.site_r) - 1)
        if idx == -1 or idx >= n:
            break
        site_r_pos.append(idx)
        start = idx + 1

    if len(site_f_pos) != 1 or len(site_r_pos) != 1:
        raise ValueError(
            f"Acceptor vector '{p.name}' must contain exactly 1 '{spec.site_f}' and 1 '{spec.site_r}' "
            f"site for {spec.name} Golden Gate cloning; found {len(site_f_pos)} fwd and {len(site_r_pos)} rev."
        )

    pos_r = site_r_pos[0]
    pos_f = site_f_pos[0]

    # Overhang cut by upstream site_r: [pos_r - sp - oh_len : pos_r - sp]
    oh5_start = (pos_r - sp - oh_len) % n
    vec_5p_oh = doubled[oh5_start : oh5_start + oh_len]

    # Overhang cut by downstream site_f: [pos_f + len(site_f) + sp : pos_f + len(site_f) + sp + oh_len]
    oh3_start = (pos_f + len(spec.site_f) + sp) % n
    vec_3p_oh = doubled[oh3_start : oh3_start + oh_len]

    # Backbone runs from (oh3_start + oh_len) around the circle up to oh5_start
    bb_start = (oh3_start + oh_len) % n
    bb_len = (oh5_start - bb_start) % n
    backbone = doubled[bb_start : bb_start + bb_len]

    return {
        "vector_name": record.id,
        "vector_length": n,
        "vec_5p_oh": vec_5p_oh,
        "vec_3p_oh": vec_3p_oh,
        "backbone": backbone,
        "backbone_length": len(backbone),
    }


def digest_oligo(oligo_seq: str, enzyme: str = "BsaI", spacer_len: int | None = None) -> tuple[str, str, str]:
    """
    Digest a single dsDNA oligo amplicon with a Type IIS enzyme, returning (oh_5, core_seq, oh_3).

    Raises ValueError if the oligo does not have exactly one flanking site_f and one flanking site_r.
    """
    spec: EnzymeSpec = get_enzyme(enzyme)
    sp = spec.spacer_len if spacer_len is None else spacer_len
    oh_len = spec.overhang_len
    seq = oligo_seq.upper()

    pos_f = seq.find(spec.site_f)
    pos_r = seq.rfind(spec.site_r)
    if pos_f == -1 or pos_r == -1 or pos_f >= pos_r:
        raise ValueError(f"Oligo missing expected flanking {spec.name} sites.")

    oh5_start = pos_f + len(spec.site_f) + sp
    oh5_end = oh5_start + oh_len
    oh3_end = pos_r - sp
    oh3_start = oh3_end - oh_len
    if oh5_end > oh3_start:
        raise ValueError("Digested oligo overhangs overlap.")

    return seq[oh5_start:oh5_end], seq[oh5_end:oh3_start], seq[oh3_start:oh3_end]


def assemble_sublibrary_insilico(
    sublib_wt_df: pd.DataFrame,
    enzyme: str = "BsaI",
    vec_5p_oh: str = "AATG",
    vec_3p_oh: str = "GCTT",
    vector_digest: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """
    Digest all WT oligos in a sub-library and ligate them strictly by 4-nt overhang matching.

    Returns assembled CDS, full circular plasmid (if `vector_digest` provided), overhang chain,
    and predicted Pryor 2020 assembly fidelity.
    """
    pieces: dict[str, tuple[str, str, int]] = {}  # oh_5 -> (core, oh_3, frag_id)
    for _, row in sublib_wt_df.iterrows():
        oh5, core, oh3 = digest_oligo(str(row["full_oligo"]), enzyme=enzyme)
        if oh5 in pieces:
            raise ValueError(f"Duplicate 5' overhang '{oh5}' in sub-library {row['library']}.")
        pieces[oh5] = (core, oh3, int(row["frag"]))

    # Walk the ligation chain starting at vec_5p_oh
    cur_oh = vec_5p_oh.upper()
    overhang_chain = [cur_oh]
    assembled_parts: list[str] = []
    frag_order: list[int] = []
    visited: set[str] = set()

    while cur_oh != vec_3p_oh.upper():
        if cur_oh in visited:
            raise ValueError(f"Circular mis-ligation loop detected at overhang '{cur_oh}'.")
        if cur_oh not in pieces:
            raise ValueError(f"Broken Golden Gate chain: no fragment with 5' overhang '{cur_oh}'.")
        visited.add(cur_oh)
        core, next_oh, frag_id = pieces[cur_oh]
        if assembled_parts:
            assembled_parts.append(cur_oh)  # internal junction overhang is part of CDS
        assembled_parts.append(core)
        frag_order.append(frag_id)
        overhang_chain.append(next_oh)
        cur_oh = next_oh

    if len(frag_order) != len(pieces):
        raise ValueError(
            f"Only {len(frag_order)}/{len(pieces)} fragments incorporated into assembled CDS."
        )

    assembled_cds = "".join(assembled_parts)
    matrix = load_fidelity_matrix(enzyme)
    fidelity = score_overhang_set(overhang_chain, matrix=matrix, enzyme=enzyme)

    assembled_plasmid = None
    if vector_digest is not None:
        assembled_plasmid = (
            vector_digest["backbone"]
            + vector_digest["vec_5p_oh"]
            + assembled_cds
            + vector_digest["vec_3p_oh"]
        )

    return {
        "assembled_cds": assembled_cds,
        "assembled_plasmid": assembled_plasmid,
        "overhangs": overhang_chain,
        "frag_order": frag_order,
        "predicted_fidelity": round(fidelity, 4),
    }


def verify_library(
    oligo_df: pd.DataFrame,
    primer_df: pd.DataFrame,
    ref_seq: str,
    config: DesignConfig,
    idt_order_path: str | Path | None = None,
) -> QCReport:
    """
    Run full pre-order quality control on a generated oligo pool and primer matrix.

    Checks:
      1. IDT Excel order file matches `oligo_df['full_oligo']` (if provided).
      2. Oligo synthesis length bounds (<=350 nt hard max, <=150 nt low-indel target).
      3. 2D primer-matrix specificity (each Fwd/Rev pair uniquely amplifies one group)
         and full pairwise primer orthogonality (all P*(P-1)/2 pairs).
      4. In silico Golden Gate digestion & ligation for every sub-library (and full circular
         plasmid assembly if `config.acceptor_vector` is provided).
      5. Mutant oligo alignment: every non-WT oligo differs from `ref_seq` strictly at
         in-frame mutable codons with valid IUPAC symbols.
      6. Wild-type and NNK-induced Type IIS recognition site hazards.
    """
    ref_u = ref_seq.upper()
    spec = get_enzyme(config.enzyme)
    errors: list[QCIssue] = []
    warnings: list[QCIssue] = []

    # 1. IDT order file consistency
    if idt_order_path is not None:
        idt_p = Path(idt_order_path)
        if not idt_p.exists():
            errors.append(QCIssue("error", "order_file", f"IDT order file not found: {idt_p}"))
        else:
            idt_df = pd.read_excel(idt_p)
            if "Sequence" not in idt_df.columns or not idt_df["Sequence"].equals(oligo_df["full_oligo"]):
                errors.append(
                    QCIssue("error", "order_consistency", "IDT order Sequence column does not match oligo_df['full_oligo'].")
                )

    # 2. Oligo length bounds
    lengths = oligo_df["full_oligo"].str.len()
    max_len = int(lengths.max())
    min_len = int(lengths.min())
    if max_len > 350:
        errors.append(
            QCIssue("error", "oligo_length", f"Max oligo length {max_len} nt exceeds IDT oPool limit (350 nt).")
        )
    elif max_len > 150:
        warnings.append(
            QCIssue(
                "warning",
                "oligo_length",
                f"Max oligo length is {max_len} nt (>150 nt increases oligo synthesis deletion rates).",
            )
        )

    # 3. Primer matrix specificity & full pairwise + template-mispriming orthogonality
    primer_seqs = primer_df["primer_seq"].astype(str).str.upper().tolist()
    primer_names = primer_df["primer_name"].astype(str).tolist()
    for i in range(len(primer_seqs)):
        others = [primer_seqs[j] for j in range(len(primer_seqs)) if j != i]
        if not check_orthogonality(
            primer_seqs[i],
            others,
            forbidden_templates=[ref_u],
            enzyme_spec=spec,
        ):
            errors.append(
                QCIssue(
                    "error",
                    "primer_orthogonality",
                    f"Primer {primer_names[i]} ({primer_seqs[i]}) fails pairwise orthogonality, template-mispriming, or enzyme-site check.",
                )
            )

    # Check exact amplification specificity for each primer
    for _, prow in primer_df.iterrows():
        handle = str(prow["handle_seq"]).upper()
        matched = oligo_df[oligo_df["full_oligo"].str.contains(handle, regex=False)]
        if pd.notna(prow["frag"]):
            expected_frag = int(prow["frag"])
            got_frags = sorted(matched["frag"].unique().tolist())
            if got_frags != [expected_frag]:
                errors.append(
                    QCIssue(
                        "error",
                        "primer_specificity",
                        f"Forward primer {prow['primer_name']} matched fragments {got_frags}, expected [{expected_frag}].",
                    )
                )
        else:
            expected_pair = {(int(prow["lib"]), int(prow["muts"]))}
            got_pairs = {
                (int(r["library"]), int(r["n_mut_codons"]))
                for _, r in matched[["library", "n_mut_codons"]].drop_duplicates().iterrows()
            }
            if got_pairs != expected_pair:
                errors.append(
                    QCIssue(
                        "error",
                        "primer_specificity",
                        f"Reverse primer {prow['primer_name']} matched (lib, muts)={sorted(got_pairs)}, expected {sorted(expected_pair)}.",
                    )
                )

    # 4. In silico Golden Gate assembly (per sub-library)
    vector_digest = None
    vec_path = config.resolve_path(config.acceptor_vector) if config.acceptor_vector else None
    if vec_path is not None and vec_path.exists():
        try:
            vector_digest = digest_acceptor_vector(vec_path, enzyme=config.enzyme)
            if vector_digest["vec_5p_oh"] != config.vector_5p_oh.upper():
                errors.append(
                    QCIssue(
                        "error",
                        "vector_overhang",
                        f"Acceptor vector 5' overhang is {vector_digest['vec_5p_oh']}, config specifies {config.vector_5p_oh}.",
                    )
                )
            if vector_digest["vec_3p_oh"] != config.vector_3p_oh.upper():
                errors.append(
                    QCIssue(
                        "error",
                        "vector_overhang",
                        f"Acceptor vector 3' overhang is {vector_digest['vec_3p_oh']}, config specifies {config.vector_3p_oh}.",
                    )
                )
        except Exception as exc:
            errors.append(QCIssue("error", "acceptor_vector", str(exc)))

    sublib_fidelities: dict[int, float] = {}
    assembled_plasmids: dict[int, str] = {}
    wt_df = oligo_df[oligo_df["n_mut_codons"] == 0]
    for lib_id, grp in wt_df.groupby("library", sort=True):
        try:
            res = assemble_sublibrary_insilico(
                grp,
                enzyme=config.enzyme,
                vec_5p_oh=config.vector_5p_oh,
                vec_3p_oh=config.vector_3p_oh,
                vector_digest=vector_digest,
            )
            sublib_fidelities[int(lib_id)] = res["predicted_fidelity"]
            if res["assembled_cds"] != ref_u:
                errors.append(
                    QCIssue(
                        "error",
                        "insilico_assembly",
                        f"Sub-library {lib_id} assembled CDS (len {len(res['assembled_cds'])}) does not match reference CDS (len {len(ref_u)}).",
                    )
                )
            if res["predicted_fidelity"] < 0.90:
                warnings.append(
                    QCIssue(
                        "warning",
                        "ligase_fidelity",
                        f"Sub-library {lib_id} predicted T4 ligase fidelity is {res['predicted_fidelity']:.1%} (<90%).",
                    )
                )
            if res["assembled_plasmid"] is not None:
                assembled_plasmids[int(lib_id)] = res["assembled_plasmid"]
        except Exception as exc:
            errors.append(QCIssue("error", "insilico_assembly", f"Sub-library {lib_id}: {exc}"))

    # 5. Mutant oligo alignment check
    bad_mut_count = 0
    for _, row in oligo_df.iterrows():
        oh5, core, oh3 = digest_oligo(str(row["full_oligo"]), enzyme=config.enzyme)
        if oh5 != str(row["5'-oh"]).upper() or oh3 != str(row["3'-oh"]).upper() or core != str(row["mut_seq"]).upper():
            bad_mut_count += 1
            continue
        ref_start = int(row.get("ref_start_nt", -1))
        if ref_start >= 0:
            wt_slice = ref_u[ref_start : ref_start + len(core)]
            if len(wt_slice) != len(core):
                bad_mut_count += 1
                continue
            diff_codons: set[int] = set()
            for idx, (c_mut, c_wt) in enumerate(zip(core, wt_slice)):
                if c_mut not in IUPAC_BASES:
                    bad_mut_count += 1
                    break
                if c_mut != c_wt:
                    diff_codons.add((ref_start + idx) // 3)
            if len(diff_codons) != int(row["n_mut_codons"]):
                bad_mut_count += 1
    if bad_mut_count > 0:
        errors.append(
            QCIssue("error", "mutant_alignment", f"{bad_mut_count} oligos failed exact mutant alignment/frame check.")
        )

    # 6. Type IIS recognition-site hazard audit
    hazards = scan_type_iis_hazards(oligo_df, ref_u, enzyme=config.enzyme)
    for h in hazards:
        if h.kind == "wt_internal":
            errors.append(
                QCIssue(
                    "error",
                    "type_iis_wt",
                    f"WT CDS contains internal {h.enzyme} site ({h.strand}) at nt {h.nt_start} (codons {h.codon_positions_1idx}). {h.suggestion}",
                    details={"codons": h.codon_positions_1idx, "context": h.context_seq},
                )
            )
        else:
            warnings.append(
                QCIssue(
                    "warning",
                    "type_iis_nnk",
                    f"NNK-induced {h.enzyme} site ({h.strand}) at codons {h.codon_positions_1idx} "
                    f"({h.context_seq}, affects {h.cleavage_fraction:.2%} of oligos at this site). {h.suggestion}",
                    details={
                        "codons": h.codon_positions_1idx,
                        "context": h.context_seq,
                        "cleavage_fraction": h.cleavage_fraction,
                    },
                )
            )

    costs = compare_pooling_costs(oligo_df, primer_df, config.pricing)
    summary = {
        "library_name": config.name,
        "cds_length_nt": len(ref_u),
        "cds_length_aa": len(ref_u) // 3,
        "wt_protein_preview": translate_dna(ref_u)[:15] + "...",
        "n_sublibraries": int(oligo_df["library"].nunique()),
        "n_oligos": int(len(oligo_df)),
        "oligo_length_range_nt": f"{min_len}-{max_len}",
        "n_primers": int(len(primer_df)),
        "sublibrary_fidelities": sublib_fidelities,
        "acceptor_vector_verified": bool(assembled_plasmids),
        "estimated_cost_usd": costs["single_pool_total_usd"],
        "opool_cost_usd": costs["single_pool_opool_usd"],
        "primer_cost_usd": costs["single_pool_primers_usd"],
    }

    return QCReport(
        passed=len(errors) == 0,
        summary=summary,
        errors=errors,
        warnings=warnings,
    )
