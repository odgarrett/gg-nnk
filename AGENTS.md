# AGENTS.md — Operating Guide for AI Coding Agents

This repository provides `nnk-oligo`, a pure-Python CLI and library for designing, verifying, simulating, and analyzing single-pool multiplexed NNK Golden Gate mutagenesis libraries.

## Environment Setup
```bash
uv sync --extra dev --extra paper   # recommended (locked, ~2-5 s)
# or: pip install -e ".[dev,paper]"
```
Always prefer `.venv/bin/nnk-oligo` and `.venv/bin/pytest` once synced.

## Repository Boundary (Strict One-Way Dependency)
- **Reusable tool:** `src/nnk_oligo/`, `notebooks/`, `examples/`, `tests/`
- **Manuscript benchmarks:** `paper/` (`paper/` imports `nnk_oligo`, **never** the reverse; do not hardcode AVR-Pik or Pikh-1 logic inside `src/nnk_oligo/`).

## Standard CLI Workflow (Prefer CLI + `--json` Over Editing Notebooks)
```bash
# 1. Plan fragments & Golden Gate overhangs (uses offline Pryor 2020 T4 ligase matrices)
nnk-oligo plan design.yaml -o outputs/fragments.csv --json

# 2. Build mutant oligos, 2D orthogonal primer matrix, IDT order Excel, and cost summary
nnk-oligo build design.yaml -o outputs/ --json

# 3. Run hard pass/fail in silico validation (writes outputs/qc_report.json)
nnk-oligo verify outputs/ -c design.yaml --json

# 4. Simulate assembly & sequencing at desired WT:1-mut:2-mut mixing ratios
nnk-oligo simulate outputs/ -c design.yaml --ratios 60:20:20 --reads 50000 -o outputs/sim --json

# 5. Analyze empirical paired-end Amplicon-EZ FASTQ reads
nnk-oligo qc --r1 R1.fastq.gz --r2 R2.fastq.gz --ref ref.fasta \
  --flank5 GAATTAATG --flank3 GCTTAATCGA --name my_lib -o outputs/qc --json
```

## Key `design.yaml` Fields
- `sequence`: inline DNA, FASTA path, or GenBank path (+ optional `feature_label`). Length must be divisible by 3.
- `mutable_sites`: `"all"` (full-gene scan), list of 1-indexed codons/ranges (`[2, 3, "45-52"]`), or mask string (`"..X.XX.."`).
- `stagger`: `"auto"` (attempts 1 sub-library with conserved-region junctions for targeted designs like LRRs; otherwise 3 staggered sub-libraries) or explicit integer (`1`, `3`, `4`).
- `fragments_override`: optional path to hand-curated `fragments.csv` (`library,frag,mut_seq,5'-oh,3'-oh`).
- `primers.tm_source`: `"local"` (deterministic offline nearest-neighbor, default) or `"neb"` (live NEB API).

## Biological Invariants & Resolving QC Reports
When `nnk-oligo verify --json` runs, inspect `passed`, `errors`, and `warnings`:
1. **`errors` (must be 0 before ordering):**
   - `insilico_assembly` / `vector_overhang`: assembled WT fragments must reconstruct `ref_seq` identically in-frame and match `acceptor_vector` Type IIS overhangs.
   - `primer_orthogonality` / `primer_specificity`: every `(Fwd_f, Rev_{L,m})` pair must uniquely amplify one `(library, frag, n_mut_codons)` group with zero shared 8-mers or 3' 5-mer self/cross-dimers.
   - `type_iis_wt`: wild-type CDS contains an internal BsaI/BsmBI site — apply the suggested synonymous codon swap in the input sequence or switch enzymes.
2. **`warnings` (review before ordering):**
   - `type_iis_nnk`: an NNK codon adjacent to WT bases can probabilistically form a Type IIS site (e.g., 3.12% of oligos at that position). Read `suggestion` in `qc_report.json` to apply a silent WT codon swap if the affected substitution matters biologically.
   - `oligo_length`: oligos >150 nt have higher synthesis deletion rates; lower `fragment_length_nt` if needed.

## Verification
```bash
.venv/bin/pytest -v
```
