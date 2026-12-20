"""Combinatorial degenerate-codon mutant fragment generation and Type IIS hazard scanning."""

from __future__ import annotations

from itertools import combinations

import pandas as pd

from .models import (
    CODON_TABLE,
    EnzymeSpec,
    TypeIISHazard,
    get_enzyme,
    iupac_match_probability,
    synonymous_codons,
)


def _resolve_fragment_positions(fragments_df: pd.DataFrame, ref_seq: str) -> list[tuple[int, int]]:
    """
    Determine exact (start_pos, end_pos) in `ref_seq` for each row of `fragments_df`.

    Uses running reconstruction per sub-library (handling repetitive domains like LRRs
    where `ref_seq.find()` could otherwise match the wrong repeat).
    """
    ref_u = ref_seq.upper()
    positions: dict[int, tuple[int, int]] = {}
    for lib_id, grp in fragments_df.groupby("library", sort=True):
        grp_sorted = grp.sort_values("frag")
        cursor = 0
        for idx_in_lib, (orig_idx, row) in enumerate(grp_sorted.iterrows()):
            mseq = str(row["mut_seq"]).upper()
            if idx_in_lib > 0:
                oh_5 = str(row["5'-oh"]).upper()
                if ref_u[cursor : cursor + len(oh_5)] == oh_5:
                    cursor += len(oh_5)
                else:
                    found = ref_u.find(mseq, cursor)
                    if found == -1:
                        raise ValueError(
                            f"Fragment L{lib_id}-F{row['frag']} does not match ref_seq near pos {cursor}."
                        )
                    cursor = found
            end = cursor + len(mseq)
            if ref_u[cursor:end] != mseq:
                found = ref_u.find(mseq)
                if found == -1:
                    raise ValueError(
                        f"Fragment L{lib_id}-F{row['frag']} inner sequence not found in reference."
                    )
                cursor, end = found, found + len(mseq)
            positions[orig_idx] = (cursor, end)
            cursor = end
    return [positions[i] for i in fragments_df.index]


def generate_mutant_fragments(
    fragments_df: pd.DataFrame,
    ref_seq: str,
    mutable_codons: list[int] | None = None,
    degenerate_codon: str = "NNK",
    codon_map: dict[int, str] | None = None,
    max_muts: int = 2,
) -> pd.DataFrame:
    """
    Generate 0-, 1-, ..., `max_muts`-codon degenerate mutant fragments.

    Parameters
    ----------
    fragments_df : DataFrame with columns ['library', 'frag', 'mut_seq', "5'-oh", "3'-oh"]
    ref_seq : full in-frame wild-type coding sequence (length divisible by 3)
    mutable_codons : optional list of 0-indexed codons allowed to mutate (default: all)
    degenerate_codon : default degenerate codon string (e.g. 'NNK', 'NNS', 'NDT')
    codon_map : optional per-codon (0-indexed) override map {codon_idx: 'NNK'}
    max_muts : maximum simultaneous mutated codons per fragment (default: 2)
    """
    ref_u = ref_seq.upper()
    n_codons = len(ref_u) // 3
    mutable_set = set(range(n_codons)) if mutable_codons is None else set(mutable_codons)
    default_deg = degenerate_codon.upper()
    cmap = codon_map or {c: default_deg for c in mutable_set}

    coords = _resolve_fragment_positions(fragments_df, ref_u)
    library_records: list[dict] = []

    for (_, row), (start_pos, _) in zip(fragments_df.iterrows(), coords):
        lib_id = int(row["library"])
        frag_id = int(row["frag"])
        inner_seq = str(row["mut_seq"]).upper()
        oh_5 = str(row["5'-oh"]).upper()
        oh_3 = str(row["3'-oh"]).upper()

        # In-frame codon starts strictly within inner_seq and within mutable_set
        mutable_local: list[tuple[int, int]] = []  # (local_nt_idx, global_codon_idx)
        for i in range(0, len(inner_seq) - 2):
            global_nt = start_pos + i
            if global_nt % 3 == 0:
                codon_idx = global_nt // 3
                if codon_idx in mutable_set:
                    mutable_local.append((i, codon_idx))

        def _make_record(seq: str, mut_count: int, mutated_global_codons: tuple[int, ...]) -> dict:
            return {
                "library": lib_id,
                "frag": frag_id,
                "mut_seq": seq,
                "n_mut_codons": mut_count,
                "mut_codons": ",".join(str(c + 1) for c in mutated_global_codons),
                "5'-oh": oh_5,
                "3'-oh": oh_3,
                "ref_start_nt": start_pos,
            }

        # Wild-type fragment (n_mut_codons = 0)
        library_records.append(_make_record(inner_seq, 0, ()))

        # Combinatorial 1..max_muts degenerate replacements
        for k in range(1, min(max_muts, len(mutable_local)) + 1):
            for combo in combinations(mutable_local, k):
                chars = list(inner_seq)
                global_codons: list[int] = []
                for local_i, global_c in combo:
                    deg = cmap.get(global_c, default_deg)
                    chars[local_i : local_i + 3] = list(deg)
                    global_codons.append(global_c)
                library_records.append(_make_record("".join(chars), k, tuple(global_codons)))

    return pd.DataFrame(library_records)


def _suggest_synonymous_fix(
    ref_seq: str,
    window_start: int,
    site_len: int,
    enzyme_spec: EnzymeSpec,
    mutated_codons_0idx: set[int],
) -> str:
    """Suggest a synonymous codon change on an adjacent WT codon to remove a Type IIS hazard."""
    affected_codons = sorted(
        {
            nt // 3
            for nt in range(max(0, window_start), min(len(ref_seq), window_start + site_len))
            if (nt // 3) * 3 + 3 <= len(ref_seq)
        }
    )
    for c_idx in affected_codons:
        if c_idx in mutated_codons_0idx:
            continue
        wt_codon = ref_seq[3 * c_idx : 3 * c_idx + 3]
        aa = CODON_TABLE.get(wt_codon)
        if not aa:
            continue
        for alt in synonymous_codons(aa):
            if alt == wt_codon:
                continue
            # Build patched window with NNK at mutated codons and alt at c_idx
            patched = list(ref_seq)
            patched[3 * c_idx : 3 * c_idx + 3] = list(alt)
            for mc in mutated_codons_0idx:
                patched[3 * mc : 3 * mc + 3] = list("NNK")
            sub_start = max(0, 3 * c_idx - site_len + 1)
            sub_end = min(len(ref_seq), 3 * c_idx + 3 + site_len - 1)
            region = "".join(patched[sub_start:sub_end])
            # Check that neither strand matches after substitution
            still_hits = False
            for pos in range(0, len(region) - site_len + 1):
                win = region[pos : pos + site_len]
                if (
                    iupac_match_probability(win, enzyme_spec.site_f) > 0
                    or iupac_match_probability(win, enzyme_spec.site_r) > 0
                ):
                    still_hits = True
                    break
            if not still_hits:
                return f"Swap WT codon {c_idx + 1} ({aa}: {wt_codon} -> {alt}) to eliminate internal {enzyme_spec.name} site."
    return f"Consider using an alternative Type IIS enzyme or silent flanking mutation near codons {[c + 1 for c in affected_codons]}."


def scan_type_iis_hazards(
    mut_df: pd.DataFrame,
    ref_seq: str,
    enzyme: str = "BsaI",
) -> list[TypeIISHazard]:
    """
    Detect both wild-type internal Type IIS recognition sites and NNK-induced
    probabilistic recognition sites inside `5'-oh + mut_seq + 3'-oh`.
    """
    spec: EnzymeSpec = get_enzyme(enzyme)
    ref_u = ref_seq.upper()
    site_len = len(spec.site_f)
    hazards: list[TypeIISHazard] = []

    # 1. Check WT reference sequence directly
    for strand, motif in [("+", spec.site_f), ("-", spec.site_r)]:
        start = 0
        while True:
            pos = ref_u.find(motif, start)
            if pos == -1:
                break
            codons_1idx = sorted({(nt // 3) + 1 for nt in range(pos, pos + site_len)})
            suggestion = _suggest_synonymous_fix(ref_u, pos, site_len, spec, set())
            hazards.append(
                TypeIISHazard(
                    kind="wt_internal",
                    enzyme=spec.name,
                    strand=strand,  # type: ignore[arg-type]
                    nt_start=pos,
                    codon_positions_1idx=codons_1idx,
                    context_seq=ref_u[max(0, pos - 3) : min(len(ref_u), pos + site_len + 3)],
                    cleavage_fraction=1.0,
                    suggestion=suggestion,
                )
            )
            start = pos + 1

    # 2. Check every mutant fragment's insert (5'-oh + mut_seq + 3'-oh) for NNK-induced sites
    # Deduplicate by (global_nt, strand, win) so double-mutant oligos do not repeat the same single-site hazard
    seen_nnk: set[tuple[int, str, str]] = set()
    for _, row in mut_df.iterrows():
        if int(row["n_mut_codons"]) == 0:
            continue
        oh_5 = str(row["5'-oh"]).upper()
        mseq = str(row["mut_seq"]).upper()
        oh_3 = str(row["3'-oh"]).upper()
        insert = oh_5 + mseq + oh_3
        ref_start = int(row.get("ref_start_nt", 0))
        mut_codons_str = str(row.get("mut_codons", "")).strip()
        mut_codons_0idx = (
            {int(x) - 1 for x in mut_codons_str.split(",") if x} if mut_codons_str else set()
        )

        for i in range(0, len(insert) - site_len + 1):
            win = insert[i : i + site_len]
            # Only care about windows that actually include a degenerate base
            if all(ch in "ACGT" for ch in win):
                continue
            for strand, motif in [("+", spec.site_f), ("-", spec.site_r)]:
                prob = iupac_match_probability(win, motif)
                if prob > 0.0:
                    global_nt = ref_start + (i - len(oh_5))
                    key = (global_nt, strand, win)
                    if key in seen_nnk:
                        continue
                    seen_nnk.add(key)
                    codons_1idx = sorted(
                        {
                            (nt // 3) + 1
                            for nt in range(max(0, global_nt), min(len(ref_u), global_nt + site_len))
                        }
                    )
                    suggestion = _suggest_synonymous_fix(
                        ref_u, max(0, global_nt), site_len, spec, mut_codons_0idx
                    )
                    hazards.append(
                        TypeIISHazard(
                            kind="nnk_induced",
                            enzyme=spec.name,
                            strand=strand,  # type: ignore[arg-type]
                            nt_start=global_nt,
                            codon_positions_1idx=codons_1idx,
                            context_seq=win,
                            cleavage_fraction=prob,
                            suggestion=suggestion,
                            library=int(row["library"]),
                            frag=int(row["frag"]),
                        )
                    )
    return hazards
