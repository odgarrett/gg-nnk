# AGENTS.md — Operating Guide for AI Coding Agents

This repository provides `gg-nnk`, a pure-Python CLI and library for designing, checking, simulating, and analyzing single-pool multiplexed NNK Golden Gate mutagenesis libraries.

## Environment Setup
```bash
uv sync --extra dev --extra paper   # recommended (~2-5 s)
# or: pip install -e ".[dev,paper]"
```
Always prefer `.venv/bin/gg-nnk` and `.venv/bin/pytest` once synced.

## Repository Boundary
- **Reusable tool:** `src/gg_nnk/`, `notebooks/`, `examples/`, `tests/`
- **Manuscript benchmarks:** `paper/` (`paper/` imports `gg_nnk`, **never** the reverse; do not hardcode AVR-Pik or Pikh-1 logic inside `src/gg_nnk/`).

## Standard CLI Workflow (Prefer CLI + `--json` Over Editing Notebooks)
```bash
# Plan fragments & Golden Gate overhangs (uses bundled Pryor 2020 T4 ligase matrices)
gg-nnk plan design.yaml -o outputs/fragments.csv --json

# Build mutant oligos, 2D primer set, IDT order Excel, and cost summary
gg-nnk build design.yaml -o outputs/ --json

# Run pre-order in silico checks (writes outputs/qc_report.json)
gg-nnk verify outputs/ -c design.yaml --json

# Simulate assembly & sequencing at desired WT:1-mut:2-mut mixing ratios
gg-nnk simulate outputs/ -c design.yaml --ratios 60:20:20 --reads 50000 -o outputs/sim --json

# Analyze paired-end Amplicon-EZ FASTQ reads
gg-nnk qc --r1 R1.fastq.gz --r2 R2.fastq.gz --ref ref.fasta \
  --flank5 GAATTAATG --flank3 GCTTAATCGA --name my_lib -o outputs/qc --json
```

## Key `design.yaml` Fields
- `sequence`: inline DNA, FASTA path, or GenBank path (+ optional `feature_label`). Length must be divisible by 3.
- `enzyme`: `"BsaI"` (default), `"BsmBI"`, `"Esp3I"`, `"BbsI"` (2-nt spacer), or `"SapI"` (3-nt overhangs) — also accepts aliases `"BsaI-HFv2"`, `"BsmBI-v2"`, `"BbsI-HF"`, `"BpiI"`, `"LguI"`.
- `mutable_sites`: `"all"` (full-gene scan), list of 1-indexed codons/ranges (`[2, 3, "45-52"]`), or mask string (`"..X.XX.."`).
- `stagger`: `"auto"` (tries 1 sub-library with conserved-region junctions for targeted designs like LRRs; otherwise 3 staggered sub-libraries) or explicit integer (`1`, `3`, `4`).
- `fragments_override`: optional path to a hand-curated `fragments.csv` (`library,frag,mut_seq,5'-oh,3'-oh`).
- `primers.tm_source`: `"local"` (offline nearest-neighbor calculation, default) or `"neb"` (live NEB API).

## Biological Requirements & Resolving QC Reports
When `gg-nnk verify --json` runs, inspect `passed`, `errors`, and `warnings`:
- **`errors` (must be 0 before ordering):**
  - `insilico_assembly` / `vector_overhang`: assembled WT fragments must reconstruct `ref_seq` identically in-frame and match `acceptor_vector` Type IIS overhangs.
  - `primer_orthogonality` / `primer_specificity`: every `(Fwd_f, Rev_{L,m})` pair must uniquely amplify one `(library, frag, n_mut_codons)` group with zero shared 8-mers, 3' 5-mer self/cross-dimers, or CDS template mispriming.
  - `type_iis_wt`: wild-type CDS contains an internal BsaI/BsmBI site — apply the suggested silent codon swap in the input sequence or switch enzymes.
- **`warnings` (review before ordering):**
  - `type_iis_nnk`: an NNK codon next to WT bases can occasionally form a Type IIS site (e.g., 3.12% of oligos at that position). Read `suggestion` in `qc_report.json` to apply a silent WT codon swap if the affected substitution matters biologically.
  - `oligo_length`: oligos >150 nt have higher synthesis deletion rates; lower `fragment_length_nt` if needed.

## Verification
```bash
.venv/bin/pytest -v
```
