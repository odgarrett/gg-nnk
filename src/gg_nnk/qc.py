"""Pure-Python Q-score-weighted paired-end Amplicon-EZ merger and multi-allele QC analyzer."""

from __future__ import annotations

import gzip
from collections import Counter
from pathlib import Path
from typing import Mapping

from Bio import SeqIO

from .models import rev_comp
from .simulate import LibrarySummary, summarize_variant_counts


def _open_fastq(path: str | Path):
    p = Path(path)
    if p.suffix == ".gz":
        return gzip.open(p, "rt", encoding="ascii")
    return p.open("rt", encoding="ascii")


def _find_anchor(seq: str, anchor: str, max_mismatches: int = 1) -> int:
    """Find `anchor` in `seq` (exact first, then fuzzy Hamming scan up to `max_mismatches`)."""
    idx = seq.find(anchor)
    if idx != -1 or max_mismatches <= 0:
        return idx
    a_len = len(anchor)
    best_pos = -1
    best_mm = max_mismatches + 1
    for i in range(0, len(seq) - a_len + 1):
        mm = 0
        for a, b in zip(seq[i : i + a_len], anchor):
            if a != b:
                mm += 1
                if mm >= best_mm:
                    break
        if mm < best_mm:
            best_mm = mm
            best_pos = i
            if best_mm == 1:
                return best_pos
    return best_pos


def merge_paired_read(
    r1_seq: str,
    r1_qual: str,
    r2_seq: str,
    r2_qual: str,
    min_overlap: int = 20,
    max_mismatch_rate: float = 0.20,
    min_consensus_q: int = 20,
) -> tuple[str, float] | None:
    """
    Merge overlapping paired-end Illumina reads (R1 and reverse-complemented R2)
    using k-mer seed offset voting followed by Q-score-weighted consensus calling.

    Returns (merged_seq, mean_q) or None if no valid overlap is found.
    """
    s1 = r1_seq.upper()
    s2 = rev_comp(r2_seq.upper())
    q1 = r1_qual
    q2 = r2_qual[::-1]
    l1, l2 = len(s1), len(s2)
    if l1 < min_overlap or l2 < min_overlap:
        return None

    # Fast seed voting on 12-mers from the overlapping region (offset = pos_in_s1 - pos_in_s2)
    # Index EVERY position in s2 (step=1) and probe s1 every 4 bp so ALL offsets mod 4 match!
    k = 12
    s2_index: dict[str, int] = {}
    for j in range(0, l2 - k + 1):
        kmer = s2[j : j + k]
        if "N" not in kmer and kmer not in s2_index:
            s2_index[kmer] = j

    offset_votes: Counter[int] = Counter()
    for i in range(0, l1 - k + 1, 4):
        j = s2_index.get(s1[i : i + k])
        if j is not None:
            offset_votes[i - j] += 1

    if not offset_votes:
        return None

    # Evaluate top 2 candidate offsets
    best_offset: int | None = None
    best_score = -1.0
    for offset, _ in offset_votes.most_common(2):
        ov_start_1 = max(0, offset)
        ov_start_2 = max(0, -offset)
        ov_len = min(l1 - ov_start_1, l2 - ov_start_2)
        if ov_len < min_overlap:
            continue
        seg1 = s1[ov_start_1 : ov_start_1 + ov_len]
        seg2 = s2[ov_start_2 : ov_start_2 + ov_len]
        mismatches = sum(a != b for a, b in zip(seg1, seg2))
        mm_rate = mismatches / ov_len
        if mm_rate <= max_mismatch_rate:
            score = ov_len * (1.0 - mm_rate)
            if score > best_score:
                best_score = score
                best_offset = offset

    if best_offset is None:
        return None

    # Build consensus across the full merged span
    ov_start_1 = max(0, best_offset)
    ov_start_2 = max(0, -best_offset)
    ov_len = min(l1 - ov_start_1, l2 - ov_start_2)

    prefix_seq = s1[:ov_start_1] if best_offset >= 0 else s2[:ov_start_2]
    prefix_q = q1[:ov_start_1] if best_offset >= 0 else q2[:ov_start_2]

    mid_chars: list[str] = []
    mid_qs: list[int] = []
    for idx in range(ov_len):
        b1 = s1[ov_start_1 + idx]
        b2 = s2[ov_start_2 + idx]
        p1 = ord(q1[ov_start_1 + idx]) - 33
        p2 = ord(q2[ov_start_2 + idx]) - 33
        if b1 == b2:
            mid_chars.append(b1)
            mid_qs.append(min(41, p1 + p2))
        elif b1 == "N" and b2 != "N":
            mid_chars.append(b2)
            mid_qs.append(p2)
        elif b2 == "N" and b1 != "N":
            mid_chars.append(b1)
            mid_qs.append(p1)
        elif p1 > p2:
            mid_chars.append(b1 if p1 >= min_consensus_q else "N")
            mid_qs.append(p1 - p2)
        elif p2 > p1:
            mid_chars.append(b2 if p2 >= min_consensus_q else "N")
            mid_qs.append(p2 - p1)
        else:
            mid_chars.append("N")
            mid_qs.append(0)

    end_1 = ov_start_1 + ov_len
    end_2 = ov_start_2 + ov_len
    suffix_seq = s2[end_2:] if end_1 == l1 else s1[end_1:]
    suffix_q = q2[end_2:] if end_1 == l1 else q1[end_1:]

    merged = prefix_seq + "".join(mid_chars) + suffix_seq
    all_q_sum = (
        sum(ord(c) - 33 for c in prefix_q)
        + sum(mid_qs)
        + sum(ord(c) - 33 for c in suffix_q)
    )
    mean_q = all_q_sum / max(1, len(merged))
    return merged, mean_q


def load_reference_fastas(paths: str | Path | list[str | Path] | Mapping[str, str | Path]) -> dict[str, str]:
    """Load one or more reference CDS FASTA files into a `{name: dna_seq}` mapping."""
    refs: dict[str, str] = {}
    if isinstance(paths, (str, Path)):
        p_list = [Path(paths)]
        for p in p_list:
            for rec in SeqIO.parse(str(p), "fasta"):
                refs[rec.id or p.stem] = str(rec.seq).upper()
    elif isinstance(paths, Mapping):
        for name, val in paths.items():
            if isinstance(val, str) and not Path(val).exists() and set(val.upper()) <= set("ACGT"):
                refs[name] = val.upper()
            else:
                rec = next(SeqIO.parse(str(val), "fasta"))
                refs[name] = str(rec.seq).upper()
    else:
        for p in paths:
            pp = Path(p)
            for rec in SeqIO.parse(str(pp), "fasta"):
                refs[rec.id or pp.stem] = str(rec.seq).upper()
    return refs


def analyze_amplicon_fastq(
    r1_path: str | Path,
    r2_path: str | Path,
    ref_seqs: str | Mapping[str, str],
    flank_5p: str,
    flank_3p: str,
    name: str = "amplicon_ez",
    primary_ref_name: str | None = None,
    min_overlap: int = 20,
    min_mean_q: float = 25.0,
    max_flank_mismatches: int = 1,
    max_reads: int | None = None,
) -> tuple[LibrarySummary, dict[str, int]]:
    """
    Merge paired-end Amplicon-EZ FASTQ reads, extract the flanked CDS region, and summarize variants.

    Supports single-reference and multi-allele libraries (e.g., pooled AVR-PikA + AVR-PikD).
    Returns `(LibrarySummary, read_processing_stats)`.
    """
    f5 = flank_5p.upper()
    f3 = flank_3p.upper()
    cds_counts: Counter[str] = Counter()
    stats = {
        "total_pairs": 0,
        "merged_pairs": 0,
        "passed_q_filter": 0,
        "flanks_extracted": 0,
        "unmerged": 0,
        "low_quality": 0,
        "missing_flanks": 0,
    }

    with _open_fastq(r1_path) as fh1, _open_fastq(r2_path) as fh2:
        while True:
            h1 = fh1.readline()
            h2 = fh2.readline()
            if not h1 or not h2:
                break
            s1 = fh1.readline().strip()
            fh1.readline()
            q1 = fh1.readline().strip()
            s2 = fh2.readline().strip()
            fh2.readline()
            q2 = fh2.readline().strip()

            stats["total_pairs"] += 1
            if max_reads is not None and stats["total_pairs"] > max_reads:
                stats["total_pairs"] -= 1
                break

            res = merge_paired_read(s1, q1, s2, q2, min_overlap=min_overlap)
            if res is None:
                stats["unmerged"] += 1
                continue
            stats["merged_pairs"] += 1

            merged_seq, mean_q = res
            if mean_q < min_mean_q:
                stats["low_quality"] += 1
                continue
            stats["passed_q_filter"] += 1

            p5 = _find_anchor(merged_seq, f5, max_mismatches=max_flank_mismatches)
            if p5 == -1:
                stats["missing_flanks"] += 1
                continue
            cds_start = p5 + len(f5)
            p3_rel = _find_anchor(merged_seq[cds_start:], f3, max_mismatches=max_flank_mismatches)
            if p3_rel == -1:
                stats["missing_flanks"] += 1
                continue

            cds = merged_seq[cds_start : cds_start + p3_rel]
            if not cds:
                stats["missing_flanks"] += 1
                continue
            stats["flanks_extracted"] += 1
            cds_counts[cds] += 1

    summary = summarize_variant_counts(
        cds_counts,
        ref_seqs=ref_seqs,
        name=name,
        primary_ref_name=primary_ref_name,
    )
    summary.metrics["read_processing"] = stats
    return summary, stats
