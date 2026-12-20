"""Orthogonal 2D primer-matrix handle generation with bug fixes and offline Tm support."""

from __future__ import annotations

import random
import time
from typing import Iterable, Literal

import numpy as np
import pandas as pd
import requests
from Bio.SeqUtils import MeltingTemp as mt

from .models import EnzymeSpec, get_enzyme, rev_comp


def calc_local_tm(
    sequence: str,
    conc_nm: int = 500,
    polymerase: str = "q5",
    offset: float = 0.0,
) -> float:
    """
    Calculate nearest-neighbor primer melting temperature locally (offline).

    Uses SantaLucia (1998) DNA_NN4 parameters with Owczarzy (2008) salt correction
    configured for standard Q5 (2.0 mM Mg2+, 0.8 mM dNTPs) or Taq (1.5 mM Mg2+).
    """
    poly = polymerase.lower()
    if poly == "q5":
        # Q5 High-Fidelity buffer: ~50 mM monovalent, 2.0 mM Mg2+, 0.8 mM total dNTPs
        raw_tm = float(
            mt.Tm_NN(
                sequence.upper(),
                nn_table=mt.DNA_NN4,
                dnac1=conc_nm,
                dnac2=0.0,
                Na=50.0,
                Mg=2.0,
                dNTPs=0.8,
                saltcorr=7,
            )
        )
    else:
        raw_tm = float(
            mt.Tm_NN(
                sequence.upper(),
                nn_table=mt.DNA_NN4,
                dnac1=conc_nm,
                dnac2=0.0,
                Na=50.0,
                Mg=1.5,
                dNTPs=0.8,
                saltcorr=7,
            )
        )
    return raw_tm + offset


def get_neb_tm(
    sequence: str,
    conc_nm: int = 500,
    polymerase: str = "q5",
    offset: float = 0.0,
    timeout: float = 5.0,
) -> float | None:
    """Query the NEB Tm Calculator REST API for primer Tm."""
    try:
        url = f"https://tmapi.neb.com/tm/{polymerase}/{conc_nm}/{sequence.upper()}"
        r = requests.get(url, timeout=timeout)
        if r.status_code == 200:
            data = r.json()
            raw_tm = data.get("data", {}).get("tm1")
            if raw_tm is not None:
                return float(raw_tm) + offset
    except Exception:
        return None
    return None


def compute_tm(
    sequence: str,
    conc_nm: int = 500,
    polymerase: str = "q5",
    offset: float = 0.0,
    tm_source: Literal["local", "neb"] = "local",
) -> float | None:
    """Dispatch Tm computation to either local NN calculation or NEB API."""
    if tm_source == "neb":
        tm_val = get_neb_tm(sequence, conc_nm=conc_nm, polymerase=polymerase, offset=offset)
        time.sleep(0.2)
        return tm_val
    return calc_local_tm(sequence, conc_nm=conc_nm, polymerase=polymerase, offset=offset)


def check_orthogonality(
    new_seq: str,
    existing_seqs: Iterable[str],
    forbidden_templates: Iterable[str] = (),
    enzyme_spec: EnzymeSpec | None = None,
    max_shared_kmer: int = 8,
    max_3p_kmer: int = 5,
    max_template_kmer: int = 9,
    max_template_3p_kmer: int = 6,
) -> bool:
    """
    Check candidate primer for self-structure, pairwise orthogonality, off-target
    template binding, and accidental Type IIS enzyme site creation.

    Rejects if:
    1. Self-complementarity: shared `max_shared_kmer`-mer or 3' `max_3p_kmer`-mer
       between `new_seq` and `rev_comp(new_seq)`.
    2. Pairwise homology or cross-dimer complementarity with ANY sequence in
       `existing_seqs` (fixing the earlier loop-indentation bug where only the
       last primer in the set was checked for cross-dimers).
    3. Off-target annealing to any sequence (or RC) in `forbidden_templates`.
    4. Contains `enzyme_spec.site_f`/`site_r`, or creates one at the handle-enzyme junction.
    """
    seq = new_seq.upper()
    rev_new = rev_comp(seq)

    # 1. Self-complementarity (hairpins & homodimers)
    for i in range(len(seq) - max_shared_kmer + 1):
        if seq[i : i + max_shared_kmer] in rev_new:
            return False
    if seq[-max_3p_kmer:] in rev_new:
        return False

    # 2. Enzyme site safety (internal or across handle-enzyme junction)
    if enzyme_spec is not None:
        sf, sr = enzyme_spec.site_f, enzyme_spec.site_r
        # Check handle itself, forward junction (handle + site_f), and reverse junction (site_r + rc(handle))
        if sf in seq or sr in seq:
            return False
        fwd_junc = seq + sf
        rev_junc = sr + rev_new
        if fwd_junc.count(sf) != 1 or sr in fwd_junc:
            return False
        if rev_junc.count(sr) != 1 or sf in rev_junc:
            return False

    # 3. Off-target template binding (e.g., coding sequence / vector flanks)
    for tmpl in forbidden_templates:
        t_u = tmpl.upper()
        t_rc = rev_comp(t_u)
        for target in (t_u, t_rc):
            for i in range(len(seq) - max_template_kmer + 1):
                if seq[i : i + max_template_kmer] in target:
                    return False
            if seq[-max_template_3p_kmer:] in target:
                return False

    # 4. Pairwise homology and cross-dimer checks against ALL existing primers
    for ex in existing_seqs:
        ex_u = ex.upper()
        rev_ex = rev_comp(ex_u)

        # Homology check (prevents mispriming onto another primer's handle)
        for i in range(len(seq) - max_shared_kmer + 1):
            if seq[i : i + max_shared_kmer] in ex_u:
                return False
        if seq[-max_3p_kmer:] in ex_u or ex_u[-max_3p_kmer:] in seq:
            return False

        # Cross-dimer complementarity check (properly inside the loop!)
        for i in range(len(seq) - max_shared_kmer + 1):
            if seq[i : i + max_shared_kmer] in rev_ex:
                return False
        if seq[-max_3p_kmer:] in rev_ex or ex_u[-max_3p_kmer:] in rev_new:
            return False

    return True


def generate_candidate_seq(
    length: int = 20,
    target_gc_count: int = 10,
    rng: random.Random | None = None,
) -> str:
    """
    Generate a random primer with exact `target_gc_count`, no homopolymers > 3,
    and a single 3' G/C clamp (avoiding strong 3' GC runs like GGGG/GCGC).
    """
    r = rng if rng is not None else random
    gc_count = max(1, min(length - 1, int(target_gc_count)))
    at_count = length - gc_count

    for _ in range(2000):
        # Reserve 1 G/C for the 3' clamp; sample exact remaining GC and AT bases
        clamp = r.choice(("G", "C"))
        gc_pool = [r.choice(("G", "C")) for _ in range(gc_count - 1)]
        at_pool = [r.choice(("A", "T")) for _ in range(at_count)]
        prefix = gc_pool + at_pool
        r.shuffle(prefix)
        seq = "".join(prefix) + clamp

        # No homopolymer runs >= 4
        if any(b * 4 in seq for b in ("A", "C", "G", "T")):
            continue
        # Avoid excessive 3' GC clamp (>3 G/C in last 5 nt) to reduce mispriming
        if sum(b in "GC" for b in seq[-5:]) > 3:
            continue
        return seq

    raise RuntimeError(
        f"Could not generate candidate sequence of length={length}, target_gc={target_gc_count}."
    )


def optimize_primer(
    target_tm: float,
    tm_offset: float,
    primer_length: int,
    primer_conc: int,
    polymerase: str,
    existing_seqs: Iterable[str],
    forbidden_templates: Iterable[str] = (),
    enzyme_spec: EnzymeSpec | None = None,
    tm_source: Literal["local", "neb"] = "local",
    tm_tolerance: float = 0.5,
    rng: random.Random | None = None,
    max_attempts: int = 250,
) -> tuple[str, float]:
    """Iteratively search for an orthogonal primer matching `target_tm` within `tm_tolerance`."""
    r = rng if rng is not None else random.Random()
    min_gc = max(4, int(round(0.25 * primer_length)))
    max_gc = min(primer_length - 2, int(round(0.75 * primer_length)))
    current_gc = int(round(0.5 * primer_length))

    history: set[str] = set()
    best_seq: str | None = None
    best_tm: float = 0.0
    best_err: float = float("inf")

    attempts = 0
    while attempts < max_attempts:
        seq = generate_candidate_seq(length=primer_length, target_gc_count=current_gc, rng=r)
        if seq in history:
            continue
        history.add(seq)

        if not check_orthogonality(
            seq,
            existing_seqs=existing_seqs,
            forbidden_templates=forbidden_templates,
            enzyme_spec=enzyme_spec,
        ):
            continue

        tm = compute_tm(
            seq,
            conc_nm=primer_conc,
            polymerase=polymerase,
            offset=tm_offset,
            tm_source=tm_source,
        )
        if tm is None:
            attempts += 1
            continue

        diff = tm - target_tm
        if abs(diff) < best_err:
            best_err = abs(diff)
            best_seq = seq
            best_tm = tm

        if abs(diff) <= tm_tolerance:
            return seq, tm

        attempts += 1
        if diff > 0:
            current_gc = max(min_gc, current_gc - 1)
        else:
            current_gc = min(max_gc, current_gc + 1)

    if best_seq is None:
        raise RuntimeError("Failed to find any valid orthogonal primer within attempt budget.")
    return best_seq, best_tm


def generate_primer_dataframe(
    mut_df: pd.DataFrame,
    ref_seq: str,
    name_prefix: str = "NNK_",
    target_tm: float = 60.0,
    tm_offset: float = 0.0,
    primer_length: int = 20,
    primer_conc: int = 500,
    polymerase: str = "q5",
    enzyme: str = "BsaI",
    tm_source: Literal["local", "neb"] = "local",
    tm_tolerance: float = 0.5,
    seed: int = 42,
    extra_forbidden_seqs: Iterable[str] = (),
    verbose: bool = False,
) -> pd.DataFrame:
    """
    Generate the 2D orthogonal primer matrix:
      - Forward primers: 1 per fragment ID (`{prefix}F{frag}_F`)
      - Reverse primers: 1 per (sub-library, mutation-tier) pair (`{prefix}L{lib}M{muts}_R`)
    """
    rng = random.Random(seed)
    enzyme_spec = get_enzyme(enzyme)
    forbidden = [ref_seq.upper()] + [s.upper() for s in extra_forbidden_seqs]
    primer_data: list[dict] = []
    existing_seqs: list[str] = []

    # Forward primers grouped by fragment
    fwd_groups = sorted(mut_df["frag"].unique().tolist())
    for frag_num in fwd_groups:
        seq, tm = optimize_primer(
            target_tm=target_tm,
            tm_offset=tm_offset,
            primer_length=primer_length,
            primer_conc=primer_conc,
            polymerase=polymerase,
            existing_seqs=existing_seqs,
            forbidden_templates=forbidden,
            enzyme_spec=enzyme_spec,
            tm_source=tm_source,
            tm_tolerance=tm_tolerance,
            rng=rng,
        )
        existing_seqs.append(seq)
        primer_name = f"{name_prefix}F{int(frag_num)}_F"
        if verbose:
            print(f"  {primer_name}: {seq} (Tm={tm:.1f} C)")
        primer_data.append(
            {
                "primer_name": primer_name,
                "primer_seq": seq,
                "tm": round(tm, 1),
                "handle_seq": seq,
                "frag": int(frag_num),
                "lib": np.nan,
                "muts": np.nan,
            }
        )

    # Reverse primers grouped by (library, n_mut_codons)
    rev_groups = (
        mut_df[["library", "n_mut_codons"]]
        .drop_duplicates()
        .sort_values(["library", "n_mut_codons"])
    )
    for _, row in rev_groups.iterrows():
        lib_num = int(row["library"])
        n_mut = int(row["n_mut_codons"])
        seq, tm = optimize_primer(
            target_tm=target_tm,
            tm_offset=tm_offset,
            primer_length=primer_length,
            primer_conc=primer_conc,
            polymerase=polymerase,
            existing_seqs=existing_seqs,
            forbidden_templates=forbidden,
            enzyme_spec=enzyme_spec,
            tm_source=tm_source,
            tm_tolerance=tm_tolerance,
            rng=rng,
        )
        existing_seqs.append(seq)
        primer_name = f"{name_prefix}L{lib_num}M{n_mut}_R"
        if verbose:
            print(f"  {primer_name}: {seq} (Tm={tm:.1f} C)")
        primer_data.append(
            {
                "primer_name": primer_name,
                "primer_seq": seq,
                "tm": round(tm, 1),
                "handle_seq": rev_comp(seq),
                "frag": np.nan,
                "lib": lib_num,
                "muts": n_mut,
            }
        )

    cols = ["primer_name", "primer_seq", "tm", "handle_seq", "frag", "lib", "muts"]
    return pd.DataFrame(primer_data)[cols]
