"""Thin, composable CLI (`nnk-oligo`) designed for both bench researchers and AI agents."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

from .assemble import assemble_oligos, compare_pooling_costs, export_order_files
from .design import load_fragments_table, plan_fragments
from .handles import generate_primer_dataframe
from .models import DesignConfig
from .mutate import generate_mutant_fragments
from .plots import plot_library_dashboard
from .qc import analyze_amplicon_fastq, load_reference_fastas
from .simulate import simulate_library
from .validate import verify_library


def _cmd_plan(args: argparse.Namespace) -> int:
    cfg = DesignConfig.from_yaml(args.config)
    seq = cfg.resolve_sequence()
    plan = plan_fragments(seq, cfg)

    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    plan.fragments_df.to_csv(out_path, index=False)

    payload = {
        "name": cfg.name,
        "mode": plan.mode,
        "n_sublibraries": plan.n_sublibraries,
        "sublibrary_fidelities": plan.sublibrary_fidelities,
        "single_codon_coverage": plan.single_codon_coverage,
        "pairwise_codon_coverage": plan.pairwise_codon_coverage,
        "fragments_csv": str(out_path),
    }
    if args.json:
        print(json.dumps(payload, indent=2))
    else:
        print(f"Planned '{cfg.name}' ({plan.mode}) -> {out_path}")
        print(f"  Sub-libraries: {plan.n_sublibraries} | Fidelities: {plan.sublibrary_fidelities}")
        print(f"  Coverage: single={plan.single_codon_coverage:.1%}, pairwise={plan.pairwise_codon_coverage:.1%}")
    return 0


def _cmd_build(args: argparse.Namespace) -> int:
    cfg = DesignConfig.from_yaml(args.config)
    seq = cfg.resolve_sequence()
    n_codons = len(seq) // 3
    mutable_codons = cfg.resolve_mutable_codons(n_codons)
    codon_map = cfg.resolve_codon_map(n_codons)

    if args.fragments:
        frag_df = load_fragments_table(args.fragments)
    elif cfg.fragments_override:
        frag_path = cfg.resolve_path(cfg.fragments_override)
        assert frag_path is not None
        frag_df = load_fragments_table(str(frag_path))
    else:
        plan = plan_fragments(seq, cfg)
        frag_df = plan.fragments_df

    mut_df = generate_mutant_fragments(
        frag_df,
        seq,
        mutable_codons=mutable_codons,
        codon_map=codon_map,
        max_muts=cfg.max_mutations_per_fragment,
    )
    primer_df = generate_primer_dataframe(
        mut_df,
        seq,
        name_prefix=cfg.primers.prefix,
        target_tm=cfg.primers.target_tm,
        tm_offset=cfg.primers.tm_offset,
        primer_length=cfg.primers.length,
        primer_conc=cfg.primers.conc_nm,
        polymerase=cfg.primers.polymerase,
        enzyme=cfg.enzyme,
        tm_source=cfg.primers.tm_source,
        tm_tolerance=cfg.primers.tm_tolerance,
        seed=cfg.primers.seed,
    )
    oligo_df = assemble_oligos(mut_df, primer_df, enzyme=cfg.enzyme, spacer=cfg.spacer)

    out_dir = Path(args.output)
    paths = export_order_files(oligo_df, primer_df, out_dir=out_dir, pool_name=cfg.pool_name)
    frag_df.to_csv(out_dir / "fragments.csv", index=False)
    costs = compare_pooling_costs(oligo_df, primer_df, pricing=cfg.pricing)
    (out_dir / "cost_summary.json").write_text(json.dumps(costs, indent=2), encoding="utf-8")

    payload = {
        "name": cfg.name,
        "outputs": {k: str(v) for k, v in paths.items()},
        "costs": costs,
    }
    if args.json:
        print(json.dumps(payload, indent=2))
    else:
        print(f"Built library '{cfg.name}' in {out_dir}")
        print(f"  Oligos: {costs['n_oligos']:,} ({costs['total_bases']:,} bases) | Primers: {costs['n_primers_2d']}")
        print(
            f"  Single-pool cost ({costs['pricing_schedule']}): ${costs['single_pool_total_usd']:,.2f} "
            f"(oPool ${costs['single_pool_opool_usd']:,.2f} + primers ${costs['single_pool_primers_usd']:,.2f})"
        )
    return 0


def _cmd_verify(args: argparse.Namespace) -> int:
    cfg = DesignConfig.from_yaml(args.config)
    seq = cfg.resolve_sequence()
    out_dir = Path(args.output_dir)

    oligo_df = pd.read_csv(out_dir / "oligo_df.csv")
    primer_df = pd.read_csv(out_dir / "primers.csv")
    idt_xlsx = out_dir / "idt_oligo_order.xlsx"

    report = verify_library(
        oligo_df,
        primer_df,
        seq,
        cfg,
        idt_order_path=idt_xlsx if idt_xlsx.exists() else None,
    )
    report_path = out_dir / "qc_report.json"
    report_path.write_text(report.to_json(), encoding="utf-8")

    if args.json:
        print(report.to_json())
    else:
        print(report.summary_text())
        print(f"\nSaved structured report -> {report_path}")
    return 0 if report.passed else 1


def _cmd_simulate(args: argparse.Namespace) -> int:
    cfg = DesignConfig.from_yaml(args.config)
    seq = cfg.resolve_sequence()
    in_dir = Path(args.input_dir)
    oligo_df = pd.read_csv(in_dir / "oligo_df.csv")
    frag_path = in_dir / "fragments.csv"
    frag_df = pd.read_csv(frag_path) if frag_path.exists() else None

    parts = [float(x) for x in args.ratios.split(":")]
    if len(parts) != 3:
        raise ValueError("--ratios must have 3 colon-separated numbers, e.g. '60:20:20'")
    ratios = (parts[0], parts[1], parts[2])

    sim = simulate_library(
        oligo_df,
        seq,
        ratios=ratios,
        n_transformants=args.transformants,
        n_reads=args.reads,
        p_del_per_nt=args.del_rate,
        seed=args.seed,
        name=f"{cfg.name}_sim_{args.ratios.replace(':', '_')}",
    )

    out_dir = Path(args.output)
    out_dir.mkdir(parents=True, exist_ok=True)
    sim.variant_df.to_csv(out_dir / "simulated_variants.csv", index=False)
    (out_dir / "simulation_metrics.json").write_text(json.dumps(sim.metrics, indent=2), encoding="utf-8")
    plot_library_dashboard(sim, fragments_df=frag_df, save_path=str(out_dir / "simulation_dashboard.png"))

    if args.json:
        print(json.dumps(sim.metrics, indent=2))
    else:
        m = sim.metrics
        print(f"Simulated {m['total_reads']:,} reads ({args.ratios} WT:1M:2M) -> {out_dir}")
        print(
            f"  Mean AA muts: {m['mean_aa_muts']:.2f} | Missense: {m['missense_frac']:.1%} | "
            f"WT: {m['wt_frac']:.1%} | Stop: {m['premature_stop_frac']:.1%} | "
            f"AA completeness: {m['aa_completeness_all_reads']:.1%} (N_eff={m['effective_alphabet_neff']:.1f})"
        )
    return 0


def _cmd_qc(args: argparse.Namespace) -> int:
    refs = load_reference_fastas(args.ref)
    summary, stats = analyze_amplicon_fastq(
        r1_path=args.r1,
        r2_path=args.r2,
        ref_seqs=refs,
        flank_5p=args.flank5,
        flank_3p=args.flank3,
        name=args.name,
        max_flank_mismatches=args.max_flank_mm,
        max_reads=args.max_reads,
    )
    frag_df = pd.read_csv(args.fragments) if args.fragments else None

    out_dir = Path(args.output)
    out_dir.mkdir(parents=True, exist_ok=True)
    summary.variant_df.to_csv(out_dir / "variant_counts.csv.gz", index=False, compression="gzip")
    summary.aa_counts.to_csv(out_dir / "aa_substitution_counts.csv")
    (out_dir / "qc_metrics.json").write_text(json.dumps(summary.metrics, indent=2), encoding="utf-8")
    plot_library_dashboard(summary, fragments_df=frag_df, save_path=str(out_dir / "qc_dashboard.png"))

    if args.json:
        print(json.dumps(summary.metrics, indent=2))
    else:
        m = summary.metrics
        print(f"Amplicon-EZ QC '{args.name}' -> {out_dir}")
        print(
            f"  Pairs: {stats['total_pairs']:,} | Merged: {stats['merged_pairs']:,} | "
            f"Extracted CDS: {stats['flanks_extracted']:,}"
        )
        print(
            f"  Mean AA muts: {m['mean_aa_muts']:.2f} | Missense: {m['missense_frac']:.1%} | "
            f"WT: {m['wt_frac']:.1%} | Stop: {m['premature_stop_frac']:.1%} | "
            f"Indel/FS: {m['frameshift_indel_frac']:.1%}"
        )
        print(
            f"  AA completeness: {m['observed_aa_subs_all_reads']:,}/{m['possible_single_aa_subs']:,} "
            f"({m['aa_completeness_all_reads']:.2%}) | N_eff={m['effective_alphabet_neff']:.2f}"
        )
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="nnk-oligo",
        description="Single-pool multiplexed NNK Golden Gate mutagenesis library toolkit.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_plan = sub.add_parser("plan", help="Plan Golden Gate fragments & overhangs from design.yaml.")
    p_plan.add_argument("config", help="Path to design.yaml")
    p_plan.add_argument("-o", "--output", default="outputs/fragments.csv", help="Output fragments CSV")
    p_plan.add_argument("--json", action="store_true", help="Emit JSON summary")
    p_plan.set_defaults(func=_cmd_plan)

    p_build = sub.add_parser("build", help="Generate mutant oligos, 2D primer matrix, and IDT order sheet.")
    p_build.add_argument("config", help="Path to design.yaml")
    p_build.add_argument("-f", "--fragments", default=None, help="Optional custom fragments CSV/XLSX")
    p_build.add_argument("-o", "--output", default="outputs", help="Output directory")
    p_build.add_argument("--json", action="store_true", help="Emit JSON summary")
    p_build.set_defaults(func=_cmd_build)

    p_ver = sub.add_parser("verify", help="Run in silico Golden Gate, orthogonality, and Type IIS QC.")
    p_ver.add_argument("output_dir", help="Directory created by `nnk-oligo build`")
    p_ver.add_argument("-c", "--config", required=True, help="Path to design.yaml")
    p_ver.add_argument("--json", action="store_true", help="Emit JSON QC report")
    p_ver.set_defaults(func=_cmd_verify)

    p_sim = sub.add_parser("simulate", help="Simulate library assembly and Amplicon-EZ sequencing.")
    p_sim.add_argument("input_dir", help="Directory created by `nnk-oligo build`")
    p_sim.add_argument("-c", "--config", required=True, help="Path to design.yaml")
    p_sim.add_argument("--ratios", default="60:20:20", help="WT:1-mut:2-mut mixing ratio")
    p_sim.add_argument("--transformants", type=int, default=50_000, help="Transformants to simulate")
    p_sim.add_argument("--reads", type=int, default=50_000, help="Sequencing reads to sample")
    p_sim.add_argument("--del-rate", type=float, default=0.0, help="Per-nt synthesis deletion rate")
    p_sim.add_argument("--seed", type=int, default=42, help="Random seed")
    p_sim.add_argument("-o", "--output", default="outputs/sim", help="Output directory")
    p_sim.add_argument("--json", action="store_true", help="Emit JSON summary")
    p_sim.set_defaults(func=_cmd_simulate)

    p_qc = sub.add_parser("qc", help="Analyze paired-end Amplicon-EZ FASTQ reads.")
    p_qc.add_argument("--r1", required=True, help="Path to R1 FASTQ(.gz)")
    p_qc.add_argument("--r2", required=True, help="Path to R2 FASTQ(.gz)")
    p_qc.add_argument("--ref", nargs="+", required=True, help="One or more WT CDS FASTA files")
    p_qc.add_argument("--flank5", required=True, help="5' flanking anchor immediately upstream of CDS")
    p_qc.add_argument("--flank3", required=True, help="3' flanking anchor immediately downstream of CDS")
    p_qc.add_argument("--name", default="amplicon_ez", help="Library name")
    p_qc.add_argument("--fragments", default=None, help="Optional fragments.csv to overlay GG junctions")
    p_qc.add_argument("--max-flank-mm", type=int, default=1, help="Allowed mismatches in flank anchors")
    p_qc.add_argument("--max-reads", type=int, default=None, help="Optional read cap for quick testing")
    p_qc.add_argument("-o", "--output", default="outputs/qc", help="Output directory")
    p_qc.add_argument("--json", action="store_true", help="Emit JSON summary")
    p_qc.set_defaults(func=_cmd_qc)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    sys.exit(main())
