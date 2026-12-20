"""Tests for combinatorial mutant fragment generation and Type IIS hazard scanning."""

from math import comb

import pandas as pd

from nnk_oligo.models import CODON_TABLE, translate_dna
from nnk_oligo.mutate import generate_mutant_fragments, scan_type_iis_hazards


def test_exact_oligo_counts_full_and_targeted():
    # 12 codons = 36 nt single fragment
    ref_seq = "GAAACCGGTAACAAGTACATTGAAAAGAGAGCCATC"
    frag_df = pd.DataFrame(
        [{"library": 1, "frag": 1, "mut_seq": ref_seq, "5'-oh": "AATG", "3'-oh": "GCTT"}]
    )

    full_df = generate_mutant_fragments(frag_df, ref_seq, max_muts=2)
    assert len(full_df) == 1 + 12 + comb(12, 2)
    assert (full_df["n_mut_codons"] == 0).sum() == 1
    assert (full_df["n_mut_codons"] == 1).sum() == 12
    assert (full_df["n_mut_codons"] == 2).sum() == comb(12, 2)

    # Targeted 4 sites -> 1 + 4 + C(4,2) = 11 oligos
    targ_df = generate_mutant_fragments(frag_df, ref_seq, mutable_codons=[1, 3, 7, 10], max_muts=2)
    assert len(targ_df) == 1 + 4 + comb(4, 2)


def test_repetitive_sequence_fragment_positioning():
    # Repeat identical 24-nt unit twice (like LRR repeats)
    unit = "CTGGAAGAGTTGAACTTGGCTGGT"
    ref_seq = unit + "AACA" + unit
    frag_df = pd.DataFrame(
        [
            {"library": 1, "frag": 1, "mut_seq": unit, "5'-oh": "AATG", "3'-oh": "AACA"},
            {"library": 1, "frag": 2, "mut_seq": unit, "5'-oh": "AACA", "3'-oh": "GCTT"},
        ]
    )
    # Only mutate codon 10 (in fragment 2, NOT fragment 1!)
    mut_df = generate_mutant_fragments(frag_df, ref_seq, mutable_codons=[10], max_muts=2)
    f1 = mut_df[mut_df["frag"] == 1]
    f2 = mut_df[mut_df["frag"] == 2]
    assert len(f1) == 1  # WT only in frag 1
    assert len(f2) == 2  # WT + 1 single mutant in frag 2
    assert int(f2["ref_start_nt"].iloc[0]) == len(unit) + 4


def test_type_iis_scanner_catches_wt_and_nnk_induced_bsai():
    # Codon 1 = GGT (Gly), Codon 2 = ACC (Thr) -> WT safe, but NNK at codon 2 can form GGTCTC (1/32)
    # Codon 3 = GGT, Codon 4 = CTC -> WT internal BsaI site GGTCTC!
    ref_seq = "GGTACCGGTCTCGAAAAG"
    frag_df = pd.DataFrame(
        [{"library": 1, "frag": 1, "mut_seq": ref_seq, "5'-oh": "AATG", "3'-oh": "GCTT"}]
    )
    mut_df = generate_mutant_fragments(frag_df, ref_seq, max_muts=1)
    hazards = scan_type_iis_hazards(mut_df, ref_seq, enzyme="BsaI")

    wt_haz = [h for h in hazards if h.kind == "wt_internal"]
    nnk_haz = [h for h in hazards if h.kind == "nnk_induced"]
    assert len(wt_haz) == 1
    assert wt_haz[0].codon_positions_1idx == [3, 4]
    # Check that NNK at codon 2 with WT GGT at codon 1 is detected (1/32 = 0.03125)
    assert any(h.codon_positions_1idx == [1, 2] and abs(h.cleavage_fraction - 1 / 32) < 1e-6 for h in nnk_haz)

    # Check suggested synonymous swap preserves translation
    assert "->" in nnk_haz[0].suggestion
    orig_aa = translate_dna(ref_seq)
    assert orig_aa == "GTGL" + "EK"
