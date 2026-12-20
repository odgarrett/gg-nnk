"""Tests for paired-end Amplicon-EZ merging, multi-allele assignment, and QC metrics."""

import gzip
from pathlib import Path

from nnk_oligo.models import rev_comp
from nnk_oligo.qc import analyze_amplicon_fastq, merge_paired_read


def _write_fastq_gz(path: Path, records: list[tuple[str, str, str]]) -> None:
    with gzip.open(path, "wt", encoding="ascii") as fh:
        for name, seq, qual in records:
            fh.write(f"@{name}\n{seq}\n+\n{qual}\n")


def test_merge_paired_read_q_weighted_resolution():
    full = "ACGTACGTGAATTAATGGAAACCGGTAACAAGTACATTGAAAAGAGAGCCATCGACTTGTCCGCTTAATCGAACGT"
    r1 = full[:55]
    r2_fwd = full[20:]
    # Introduce a low-Q sequencing error in r1 at overlap position 30
    r1_err = r1[:30] + ("T" if r1[30] != "T" else "A") + r1[31:]
    q1 = "I" * 30 + "#" + "I" * (len(r1) - 31)  # Q=2 at pos 30
    q2 = "I" * len(r2_fwd)

    merged, mean_q = merge_paired_read(r1_err, q1, rev_comp(r2_fwd), q2[::-1])
    assert merged == full
    assert mean_q > 35.0


def test_analyze_amplicon_fastq_multi_allele_and_fates(tmp_path: Path):
    # Two alleles differing at codon 4 (CAT vs AAC)
    ref_d = "GAAACCGGTCATAAATTTCCAGGTATC"
    ref_a = "GAAACCGGTAACAAATTTCCAGGTATC"
    flank5 = "GAATTAATG"
    flank3 = "GCTTAATCGA"

    # Build synthetic reads: 2 WT PikD, 2 WT PikA, 1 missense PikD, 1 stop PikD, 1 frameshift
    reads = [
        ref_d,  # WT PikD
        ref_d,  # WT PikD
        ref_a,  # WT PikA
        ref_a,  # WT PikA
        "GAAACCGGTCATAAATTTCCAGGTATG",  # missense I9M on PikD
        "GAAACCGGTCATAAATAGCCAGGTATC",  # premature stop F6* on PikD
        ref_d[:10] + ref_d[11:],        # 1-nt deletion frameshift
    ]

    r1_recs, r2_recs = [], []
    for i, cds in enumerate(reads):
        amp = "GCTAGCTAGC" + flank5 + cds + flank3 + "TTCGATCGAT"
        r1 = amp[: len(amp) - 8]
        r2 = rev_comp(amp[8:])
        r1_recs.append((f"read{i}", r1, "I" * len(r1)))
        r2_recs.append((f"read{i}", r2, "I" * len(r2)))

    r1_p = tmp_path / "test_R1.fastq.gz"
    r2_p = tmp_path / "test_R2.fastq.gz"
    _write_fastq_gz(r1_p, r1_recs)
    _write_fastq_gz(r2_p, r2_recs)

    summary, stats = analyze_amplicon_fastq(
        r1_p,
        r2_p,
        ref_seqs={"PikD": ref_d, "PikA": ref_a},
        flank_5p=flank5,
        flank_3p=flank3,
        name="synthetic_multi",
    )
    assert stats["flanks_extracted"] == 7
    m = summary.metrics
    assert abs(m["wt_frac"] - 4 / 7) < 1e-3
    assert abs(m["missense_frac"] - 1 / 7) < 1e-3
    assert abs(m["premature_stop_frac"] - 1 / 7) < 1e-3
    assert abs(m["frameshift_indel_frac"] - 1 / 7) < 1e-3
    assert summary.aa_counts.loc[9, "M"] == 1
    assert summary.aa_counts.loc[6, "*"] == 1
