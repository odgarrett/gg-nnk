"""Tests for automated Golden Gate fragment planning and T4 ligase overhang fidelity."""

from pathlib import Path

from nnk_oligo.design import (
    evaluate_fragment_plan_coverage,
    load_fidelity_matrix,
    load_fragments_table,
    plan_fragments,
    score_overhang_set,
)
from nnk_oligo.models import DesignConfig

REPO_ROOT = Path(__file__).resolve().parents[1]


def test_fidelity_matrix_loads_and_rejects_palindromes_and_collisions():
    mat = load_fidelity_matrix("BsaI")
    assert mat.shape == (256, 256)
    # Palindrome GATC must score 0.0
    assert score_overhang_set(["AATG", "GATC", "GCTT"], enzyme="BsaI") == 0.0
    # Reverse complement collision (AATG and CATT) must score 0.0
    assert score_overhang_set(["AATG", "CATT", "GCTT"], enzyme="BsaI") == 0.0
    # Well-separated non-palindromic overhangs must have high fidelity (>0.95)
    fid = score_overhang_set(["AATG", "GCTT", "TGGT", "CGAC", "ATGA"], enzyme="BsaI")
    assert fid > 0.95


def test_plan_avrpik_full_gene_3x_stagger():
    cfg = DesignConfig.from_yaml(REPO_ROOT / "examples/avr_pik/design.yaml")
    seq = cfg.resolve_sequence()
    plan = plan_fragments(seq, cfg)

    assert plan.n_sublibraries == 3
    assert plan.mode == "staggered_3x"
    assert plan.single_codon_coverage == 1.0
    assert plan.pairwise_codon_coverage == 1.0
    assert plan.uncovered_codons == []
    assert all(f >= 0.95 for f in plan.sublibrary_fidelities.values())


def test_plan_lrr_targeted_uses_conserved_junctions_single_sublibrary():
    cfg = DesignConfig.from_yaml(REPO_ROOT / "examples/lrr_targeted/design.yaml")
    seq = cfg.resolve_sequence()
    plan = plan_fragments(seq, cfg)

    assert plan.n_sublibraries == 1
    assert plan.mode == "targeted_conserved_junctions"
    assert plan.single_codon_coverage == 1.0
    assert plan.pairwise_codon_coverage == 1.0
    assert plan.sublibrary_fidelities[1] >= 0.95


def test_recovered_experimental_avrpik_fragments_coverage():
    cfg = DesignConfig.from_yaml(REPO_ROOT / "examples/avr_pik/design.yaml")
    seq = cfg.resolve_sequence()
    frag_df = load_fragments_table(str(REPO_ROOT / "examples/avr_pik/fragments.csv"))
    s_cov, p_cov, uncov = evaluate_fragment_plan_coverage(frag_df, seq, list(range(len(seq) // 3)))
    assert s_cov == 1.0
    assert p_cov == 1.0
    assert uncov == []
