"""Full oligo assembly, IDT oPool pricing models, and order file export."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from .models import EnzymeSpec, get_enzyme


@dataclass(frozen=True)
class PricingSchedule:
    """Piecewise IDT oPool pricing schedule (USD) plus standard primer per-base cost."""

    name: str
    flat_max_bases: int
    flat_rate_usd: float
    tiers: tuple[tuple[int, int, float], ...]  # (lower_inclusive, upper_inclusive, usd_per_base)
    primer_usd_per_base: float = 0.20  # 25 nmol standard desalted primer (~$4/20-mer)


# Pricing tiers as of July 2026 (1 pmol unmodified IDT oPools)
PRICING_PRESETS: dict[str, PricingSchedule] = {
    "idt_standard": PricingSchedule(
        name="IDT Standard (List)",
        flat_max_bases=3300,
        flat_rate_usd=125.00,
        tiers=(
            (3301, 50_000, 0.038),
            (50_001, 100_000, 0.025),
            (100_001, 100_000_000, 0.013),
        ),
        primer_usd_per_base=0.25,
    ),
    "idt_uc": PricingSchedule(
        name="IDT Academic Discount (UC)",
        flat_max_bases=3300,
        flat_rate_usd=118.75,
        tiers=(
            (3301, 50_000, 0.019),
            (50_001, 100_000, 0.0125),
            (100_001, 100_000_000, 0.0065),
        ),
        primer_usd_per_base=0.14,
    ),
}


def get_pricing_schedule(preset: str | PricingSchedule = "idt_uc") -> PricingSchedule:
    if isinstance(preset, PricingSchedule):
        return preset
    key = preset.strip().lower()
    if key not in PRICING_PRESETS:
        raise ValueError(f"Unknown pricing preset '{preset}'. Options: {sorted(PRICING_PRESETS)}")
    return PRICING_PRESETS[key]


def calculate_idt_opool_cost(
    num_bases: int,
    pricing: str | PricingSchedule = "idt_uc",
) -> float:
    """Return total IDT oPool cost (USD) for a single pool containing `num_bases` bases."""
    if num_bases <= 0:
        return 0.0
    sched = get_pricing_schedule(pricing)
    if num_bases <= sched.flat_max_bases:
        return sched.flat_rate_usd

    cost = sched.flat_rate_usd
    for lower, upper, rate in sched.tiers:
        if num_bases < lower:
            break
        bases_in_tier = min(num_bases, upper) - lower + 1
        cost += bases_in_tier * rate
    return round(cost, 2)


def calculate_primer_cost(
    primer_df: pd.DataFrame,
    pricing: str | PricingSchedule = "idt_uc",
) -> float:
    """Return total cost (USD) for ordering standard amplification primers."""
    sched = get_pricing_schedule(pricing)
    total_nt = int(primer_df["primer_seq"].str.len().sum())
    return round(total_nt * sched.primer_usd_per_base, 2)


def compare_pooling_costs(
    oligo_df: pd.DataFrame,
    primer_df: pd.DataFrame,
    pricing: str | PricingSchedule = "idt_uc",
) -> dict[str, float | int]:
    """
    Summarize single-pool 2D primer-matrix synthesis costs and compare against
    ordering separate oPools per `(library, n_mut_codons)` tier at the same stagger.
    """
    sched = get_pricing_schedule(pricing)
    lengths = oligo_df["full_oligo"].str.len()
    total_bases = int(lengths.sum())

    single_opool = calculate_idt_opool_cost(total_bases, sched)
    primer_cost = calculate_primer_cost(primer_df, sched)
    single_total = round(single_opool + primer_cost, 2)

    # Separate per-tier pools: each (library, n_mut_codons) ordered as a distinct pool
    sep_pool_cost = 0.0
    n_sep_pools = 0
    for _, grp in oligo_df.groupby(["library", "n_mut_codons"]):
        grp_bases = int(grp["full_oligo"].str.len().sum())
        sep_pool_cost += calculate_idt_opool_cost(grp_bases, sched)
        n_sep_pools += 1

    n_frags = int(oligo_df["frag"].nunique())
    primer_len = int(primer_df["primer_seq"].str.len().median()) if len(primer_df) else 20
    sep_primer_cost = round(2 * n_frags * primer_len * sched.primer_usd_per_base, 2)
    sep_total = round(sep_pool_cost + sep_primer_cost, 2)

    return {
        "pricing_schedule": sched.name,
        "n_oligos": int(len(oligo_df)),
        "total_bases": total_bases,
        "n_primers_2d": int(len(primer_df)),
        "single_pool_opool_usd": single_opool,
        "single_pool_primers_usd": primer_cost,
        "single_pool_total_usd": single_total,
        "separate_pools_count": n_sep_pools,
        "separate_pools_total_usd": sep_total,
        "savings_vs_separate_pools_usd": round(sep_total - single_total, 2),
        "fold_reduction_vs_separate_pools": round(sep_total / single_total, 2) if single_total > 0 else 1.0,
    }


def attach_handles(mut_df: pd.DataFrame, primer_df: pd.DataFrame) -> pd.DataFrame:
    """Map 5' (fragment) and 3' (sub-library + mutation tier) handles onto mutant oligos."""
    df = mut_df.copy()

    fwd_df = primer_df[primer_df["frag"].notna()].copy()
    fwd_map = {int(k): v for k, v in zip(fwd_df["frag"], fwd_df["handle_seq"])}

    rev_df = primer_df[primer_df["lib"].notna()].copy()
    rev_map = {
        (int(lib), int(m)): h
        for lib, m, h in zip(rev_df["lib"], rev_df["muts"], rev_df["handle_seq"])
    }

    df["5'-handle"] = [fwd_map[int(f)] for f in df["frag"]]
    df["3'-handle"] = [
        rev_map[(int(lib), int(m))] for lib, m in zip(df["library"], df["n_mut_codons"])
    ]
    return df


def build_full_oligo(row: pd.Series, gg_f: str, gg_r: str, spacer: str) -> str:
    """Assemble a single full-length ssODN ready for IDT oPool synthesis."""
    seq = str(row["mut_seq"]).upper()
    oh_5 = str(row["5'-oh"]).upper()
    oh_3 = str(row["3'-oh"]).upper()
    h5 = str(row["5'-handle"]).upper()
    h3 = str(row["3'-handle"]).upper()
    return f"{h5}{gg_f}{spacer}{oh_5}{seq}{oh_3}{spacer}{gg_r}{h3}"


def assemble_oligos(
    mut_df: pd.DataFrame,
    primer_df: pd.DataFrame,
    enzyme: str = "BsaI",
    spacer: str | None = None,
) -> pd.DataFrame:
    """Attach handles and assemble complete oligo sequences."""
    spec: EnzymeSpec = get_enzyme(enzyme)
    sp = ("A" * spec.spacer_len) if spacer is None else spacer.upper()
    if len(sp) != spec.spacer_len:
        raise ValueError(
            f"Enzyme {spec.name} requires spacer length {spec.spacer_len}, got '{spacer}'."
        )
    df = attach_handles(mut_df, primer_df)
    df["full_oligo"] = [
        build_full_oligo(row, spec.site_f, spec.site_r, sp) for _, row in df.iterrows()
    ]
    df["oligo_length"] = df["full_oligo"].str.len()
    return df


def export_order_files(
    oligo_df: pd.DataFrame,
    primer_df: pd.DataFrame,
    out_dir: str | Path,
    pool_name: str = "Pool1",
) -> dict[str, Path]:
    """Write IDT oPool Excel order sheet, primer CSV, and full annotated oligo metadata CSV."""
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    oligo_csv = out_path / "oligo_df.csv"
    primer_csv = out_path / "primers.csv"
    idt_xlsx = out_path / "idt_oligo_order.xlsx"

    oligo_df.to_csv(oligo_csv, index=False)
    primer_df.to_csv(primer_csv, index=False)

    idt_df = pd.DataFrame({"Pool name": pool_name, "Sequence": oligo_df["full_oligo"]})
    idt_df.to_excel(idt_xlsx, index=False)

    return {
        "oligo_df": oligo_csv,
        "primers": primer_csv,
        "idt_order": idt_xlsx,
    }
