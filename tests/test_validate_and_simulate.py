"""End-to-end validation (exact AVR-PikD plasmid reconstruction) and simulator tests."""

from pathlib import Path

from Bio import SeqIO

from gg_nnk.assemble import assemble_oligos, compare_pooling_costs
from gg_nnk.design import load_fragments_table, plan_fragments
from gg_nnk.handles import generate_primer_dataframe
from gg_nnk.models import DesignConfig
from gg_nnk.mutate import generate_mutant_fragments
from gg_nnk.simulate import simulate_library
from gg_nnk.validate import (
    assemble_sublibrary_insilico,
    circular_sequences_equal,
    digest_acceptor_vector,
    verify_library,
)

REPO_ROOT = Path(__file__).resolve().parents[1]


def test_golden_plasmid_reconstruction_exact_match():
    """
    Digesting pJOG417-CEN_stop.gb + the 6 WT oligos of each sub-library from the recovered
    experimental AVR-PikD fragment sheet must reconstruct pJOG417-CEN_stop_AVR-PikD.gb
    base-for-base (up to circular rotation).
    """
    cfg = DesignConfig.from_yaml(REPO_ROOT / "examples/avr_pik/design.yaml")
    seq = cfg.resolve_sequence()
    frag_df = load_fragments_table(str(REPO_ROOT / "examples/avr_pik/fragments.csv"))
    mut_df = generate_mutant_fragments(frag_df, seq, max_muts=2)
    primer_df = generate_primer_dataframe(mut_df, seq, name_prefix="AVR_", seed=42)
    oligo_df = assemble_oligos(mut_df, primer_df, enzyme="BsaI", spacer="A")

    vdig = digest_acceptor_vector(REPO_ROOT / "examples/avr_pik/pJOG417-CEN_stop.gb", enzyme="BsaI")
    assert vdig["vec_5p_oh"] == "AATG"
    assert vdig["vec_3p_oh"] == "GCTT"

    ref_plasmid = str(
        SeqIO.read(str(REPO_ROOT / "examples/avr_pik/pJOG417-CEN_stop_AVR-PikD.gb"), "genbank").seq
    ).upper()

    for lib_id in (1, 2, 3):
        wt_sub = oligo_df[(oligo_df["library"] == lib_id) & (oligo_df["n_mut_codons"] == 0)]
        res = assemble_sublibrary_insilico(wt_sub, enzyme="BsaI", vector_digest=vdig)
        assert res["assembled_cds"] == seq
        assert circular_sequences_equal(res["assembled_plasmid"], ref_plasmid)

    report = verify_library(oligo_df, primer_df, seq, cfg)
    assert report.passed, report.summary_text()


def test_simulator_edit_distance_matches_analytical_expectation():
    cfg = DesignConfig.from_yaml(REPO_ROOT / "examples/avr_pik/design.yaml")
    seq = cfg.resolve_sequence()
    plan = plan_fragments(seq, cfg)
    mut_df = generate_mutant_fragments(plan.fragments_df, seq, max_muts=2)
    primer_df = generate_primer_dataframe(mut_df, seq, seed=42)
    oligo_df = assemble_oligos(mut_df, primer_df, enzyme="BsaI", spacer="A")

    # 6 fragments at (0.6, 0.2, 0.2): expected mutated codons = 6 * (0.2 + 0.4) = 3.60.
    # Because NNK hits WT codon ~1.6/32 (~5%) of the time, expected AA muts is ~3.42.
    sim_60 = simulate_library(oligo_df, seq, ratios=(0.6, 0.2, 0.2), n_transformants=10_000, n_reads=10_000, seed=1)
    sim_80 = simulate_library(oligo_df, seq, ratios=(0.8, 0.1, 0.1), n_transformants=10_000, n_reads=10_000, seed=1)

    assert 3.1 <= sim_60.metrics["mean_aa_muts"] <= 3.7
    assert 1.5 <= sim_80.metrics["mean_aa_muts"] <= 2.0
    assert sim_60.metrics["mean_aa_muts"] > sim_80.metrics["mean_aa_muts"]

    costs = compare_pooling_costs(oligo_df, primer_df, pricing="idt_uc")
    assert costs["single_pool_total_usd"] < costs["separate_pools_total_usd"]


def test_verify_library_catches_template_mispriming_primer():
    """verify_library must reject an externally supplied primer whose 3' 6-mer matches the target CDS."""
    cfg = DesignConfig.from_yaml(REPO_ROOT / "examples/avr_pik/design.yaml")
    seq = cfg.resolve_sequence()
    plan = plan_fragments(seq, cfg)
    mut_df = generate_mutant_fragments(plan.fragments_df, seq, max_muts=2)
    primer_df = generate_primer_dataframe(mut_df, seq, name_prefix="AVR_", seed=42)

    # Inject a reverse primer whose 3' 6-mer matches the reverse complement of an internal CDS stretch
    bad_primers = primer_df.copy()
    bad_idx = bad_primers[bad_primers["lib"].notna()].index[0]
    from gg_nnk.models import rev_comp
    evil_3p = rev_comp(seq[30:36])  # exact 6-nt 3' match to top strand of ref_seq
    evil_seq = bad_primers.loc[bad_idx, "primer_seq"][:-6] + evil_3p
    bad_primers.loc[bad_idx, "primer_seq"] = evil_seq
    bad_primers.loc[bad_idx, "handle_seq"] = rev_comp(evil_seq)

    bad_oligos = assemble_oligos(mut_df, bad_primers, enzyme="BsaI", spacer="A")
    report = verify_library(bad_oligos, bad_primers, seq, cfg)
    assert not report.passed
    assert any(e.check == "primer_orthogonality" for e in report.errors)

