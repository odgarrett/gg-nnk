"""Tests for automated Golden Gate fragment planning and T4 ligase overhang fidelity."""

from pathlib import Path

from gg_nnk.design import (
    evaluate_fragment_plan_coverage,
    load_fidelity_matrix,
    load_fragments_table,
    plan_fragments,
    score_overhang_set,
)
from gg_nnk.models import DesignConfig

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


def test_all_five_pryor2020_enzymes_load_and_aliases_resolve():
    import pytest
    from gg_nnk.models import ENZYMES, get_enzyme

    assert set(ENZYMES.keys()) == {"BsaI", "BsmBI", "Esp3I", "BbsI", "SapI"}
    assert load_fidelity_matrix("BsaI").shape == (256, 256)
    assert load_fidelity_matrix("BsmBI").shape == (256, 256)
    assert load_fidelity_matrix("Esp3I").shape == (256, 256)
    assert load_fidelity_matrix("BbsI").shape == (256, 256)
    assert load_fidelity_matrix("SapI").shape == (64, 64)

    # Esp3I now uses its own Table S3 matrix (distinct from BsmBI Table S2)
    assert not load_fidelity_matrix("Esp3I").equals(load_fidelity_matrix("BsmBI"))

    # Commercial / isoschizomer aliases
    assert get_enzyme("BsaI-HFv2").name == "BsaI"
    assert get_enzyme("BsmBI-v2").name == "BsmBI"
    assert get_enzyme("BbsI-HF").name == "BbsI"
    assert get_enzyme("BpiI").name == "BbsI"
    assert get_enzyme("LguI").name == "SapI"

    # SapI rejects 4-nt overhangs cleanly
    with pytest.raises(ValueError, match="3-nt"):
        score_overhang_set(["AATG", "GCTT"], enzyme="SapI")


def test_end_to_end_bbsi_2nt_spacer_and_sapi_3nt_overhang():
    from gg_nnk import (
        assemble_oligos,
        generate_mutant_fragments,
        generate_primer_dataframe,
        simulate_library,
        verify_library,
    )

    base_cfg = DesignConfig.from_yaml(REPO_ROOT / "examples/avr_pik/design.yaml")
    seq = base_cfg.resolve_sequence()

    # 1. BbsI (GAAGAC 2/6 -> 2-nt spacer, 4-nt overhangs)
    bbsi_cfg = DesignConfig(
        name="avrpik_bbsi",
        sequence=seq,
        enzyme="BbsI",
        vector_5p_oh="AATG",
        vector_3p_oh="GCTT",
        max_mutations_per_fragment=1,
    )
    assert bbsi_cfg.resolve_spacer() == "AA"
    bbsi_plan = plan_fragments(seq, bbsi_cfg)
    assert bbsi_plan.single_codon_coverage == 1.0
    assert bbsi_plan.pairwise_codon_coverage == 1.0
    assert all(f >= 0.95 for f in bbsi_plan.sublibrary_fidelities.values())
    bbsi_mut = generate_mutant_fragments(bbsi_plan.fragments_df, seq, max_muts=1)
    bbsi_primers = generate_primer_dataframe(bbsi_mut, seq, enzyme="BbsI", seed=42)
    bbsi_oligos = assemble_oligos(bbsi_mut, bbsi_primers, enzyme="BbsI")
    bbsi_qc = verify_library(bbsi_oligos, bbsi_primers, seq, bbsi_cfg)
    assert bbsi_qc.passed, bbsi_qc.summary_text()

    # 2. SapI (GCTCTTC 1/4 -> 1-nt spacer, 3-nt overhangs)
    sapi_cfg = DesignConfig(
        name="avrpik_sapi",
        sequence=seq,
        enzyme="SapI",
        vector_5p_oh="ATG",
        vector_3p_oh="GCT",
        max_mutations_per_fragment=1,
    )
    assert sapi_cfg.resolve_spacer() == "A"
    sapi_plan = plan_fragments(seq, sapi_cfg)
    assert sapi_plan.single_codon_coverage == 1.0
    assert sapi_plan.pairwise_codon_coverage == 1.0
    assert all(len(oh) == 3 for oh in sapi_plan.fragments_df["5'-oh"])
    assert all(len(oh) == 3 for oh in sapi_plan.fragments_df["3'-oh"])
    assert all(f >= 0.90 for f in sapi_plan.sublibrary_fidelities.values())
    sapi_mut = generate_mutant_fragments(sapi_plan.fragments_df, seq, max_muts=1)
    sapi_primers = generate_primer_dataframe(sapi_mut, seq, enzyme="SapI", seed=42)
    sapi_oligos = assemble_oligos(sapi_mut, sapi_primers, enzyme="SapI")
    sapi_qc = verify_library(sapi_oligos, sapi_primers, seq, sapi_cfg)
    assert sapi_qc.passed, sapi_qc.summary_text()

    # Verify SapI simulation runs cleanly end-to-end
    sapi_sim = simulate_library(sapi_oligos, seq, ratios=(0.7, 0.3, 0.0), n_transformants=1000, n_reads=1000, seed=7)
    assert sapi_sim.metrics["frameshift_indel_frac"] == 0.0
    assert sapi_sim.metrics["length_aa"] == len(seq) // 3

    # 3. Esp3I (dedicated Table S3 matrix)
    esp_cfg = DesignConfig(
        name="avrpik_esp3i",
        sequence=seq,
        enzyme="Esp3I",
        vector_5p_oh="AATG",
        vector_3p_oh="GCTT",
        max_mutations_per_fragment=1,
    )
    esp_plan = plan_fragments(seq, esp_cfg)
    assert esp_plan.single_codon_coverage == 1.0
    assert all(f >= 0.95 for f in esp_plan.sublibrary_fidelities.values())

