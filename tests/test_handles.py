"""Regression tests for orthogonal 2D primer-matrix generation and bug fixes."""

import random

from nnk_oligo.handles import (
    calc_local_tm,
    check_orthogonality,
    generate_candidate_seq,
    generate_primer_dataframe,
)
from nnk_oligo.models import get_enzyme, rev_comp
from nnk_oligo.mutate import generate_mutant_fragments
import pandas as pd


def test_check_orthogonality_catches_cross_dimer_with_first_primer_regression():
    """
    Regression test for the historical indentation bug where cross-dimer checks
    only ran against the last sequence in `existing_seqs`.
    """
    p1 = "GCTAGCTAGTCATACGTTCG"
    p2 = "CCAATTGGACGTACGTATCG"
    # Craft candidate whose 3' 5-mer is reverse-complement of p1's 3' 5-mer (cross-dimer with p1, NOT p2)
    p1_3p_rc = rev_comp(p1[-5:])
    bad_candidate = "TTGACCAATCTTATG" + p1_3p_rc

    # p1 is FIRST, p2 is LAST -> old buggy code missed cross-dimer against p1!
    assert check_orthogonality(bad_candidate, [p1, p2]) is False


def test_generate_candidate_seq_exact_gc_and_constraints():
    rng = random.Random(123)
    for target_gc in (8, 10, 12):
        seq = generate_candidate_seq(length=20, target_gc_count=target_gc, rng=rng)
        assert len(seq) == 20
        assert sum(b in "GC" for b in seq) == target_gc
        assert seq[-1] in "GC"
        assert not any(b * 4 in seq for b in "ACGT")


def test_primer_matrix_all_pairs_orthogonal_and_deterministic():
    ref_seq = "GAAACCGGTAACAAGTACATTGAAAAGAGAGCCATCGACTTGTCCAGAGAAAGAGATCCAAATTTCTTTGATCATCCAGGTATC"
    frag_df = pd.DataFrame(
        [
            {"library": 1, "frag": 1, "mut_seq": ref_seq[:40], "5'-oh": "AATG", "3'-oh": ref_seq[40:44]},
            {"library": 1, "frag": 2, "mut_seq": ref_seq[44:], "5'-oh": ref_seq[40:44], "3'-oh": "GCTT"},
        ]
    )
    mut_df = generate_mutant_fragments(frag_df, ref_seq, max_muts=2)

    p_df1 = generate_primer_dataframe(mut_df, ref_seq, target_tm=60.0, seed=7)
    p_df2 = generate_primer_dataframe(mut_df, ref_seq, target_tm=60.0, seed=7)
    assert p_df1["primer_seq"].equals(p_df2["primer_seq"])

    seqs = p_df1["primer_seq"].tolist()
    spec = get_enzyme("BsaI")
    for i, s in enumerate(seqs):
        others = [seqs[j] for j in range(len(seqs)) if j != i]
        assert check_orthogonality(s, others, forbidden_templates=[ref_seq], enzyme_spec=spec)
        tm = calc_local_tm(s)
        assert abs(tm - 60.0) <= 0.6
