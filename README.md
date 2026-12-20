# GG-NNK (`gg-nnk`)

Open-source toolkit for designing, verifying, simulating, and analyzing **single-pool multiplexed NNK Golden Gate combinatorial mutagenesis libraries**.

Implements and extends **single-pool combinatorial NNK Golden Gate mutagenesis** (building on the tiled NNK Golden Gate framework introduced by [Frei et al., *Nat. Biomed. Eng.*, 2025](https://www.nature.com/articles/s41551-025-01353-4)):

* **Single-pool 2D primer-matrix multiplexing:** Forward handles encode fragment identity ($F$ primers) and reverse handles encode `(sub-library, mutation tier)` ($L \times M$ primers), allowing all $F \times L \times M$ sub-pools to be ordered inside **one IDT oPool**.
* **Automated overhang & stagger planning:** Uses bundled experimental T4 DNA ligase 4-nt overhang fidelity matrices ([Pryor et al., *PLOS ONE*, 2020](https://doi.org/10.1371/journal.pone.0238592)) to design **3 staggered sub-libraries** for full-gene scans (preserving 100% single and pairwise co-mutability) — or **1 sub-library with conserved-region junctions** for targeted variable-site scans (e.g., LRR surface residues or antibody CDRs).
* **Pre-order verification & edit-distance simulation:** Checks full pairwise primer orthogonality, scans for wild-type and **NNK-induced internal Type IIS cut sites** (suggesting synonymous fixes), performs in silico Golden Gate assembly into your GenBank acceptor vector, and simulates edit-distance distributions and amino acid completeness before ordering.
* **Integrated Amplicon-EZ QC:** Pure-Python Q-score-weighted paired-end merging, multi-allele reference assignment, and unified diagnostic plots matching simulation outputs 1-to-1.

---

## Installation

Recommended (`uv`, locked & ~5 s install):

```bash
uv sync --extra dev --extra paper
```

Or standard `pip` inside any `.venv` or `conda` environment:

```bash
pip install -e .
# With notebooks, pytest, and paper figure dependencies:
pip install -e ".[dev,paper]"
```

---

## Quickstart (CLI & AI Agents)

Every library is driven by a single declarative `design.yaml` (see [`examples/avr_pik/design.yaml`](examples/avr_pik/design.yaml) and [`examples/lrr_targeted/design.yaml`](examples/lrr_targeted/design.yaml)):

```bash
# 1. Auto-plan fragments & high-fidelity Golden Gate overhangs
gg-nnk plan examples/avr_pik/design.yaml -o outputs/avr_pik/fragments.csv

# 2. Generate mutant oligos, 2D primer matrix, IDT order Excel, and cost breakdown
gg-nnk build examples/avr_pik/design.yaml -o outputs/avr_pik

# 3. Verify orthogonality, Type IIS hazards, and in silico Golden Gate assembly into acceptor vector
gg-nnk verify outputs/avr_pik -c examples/avr_pik/design.yaml

# 4. Simulate assembly & sequencing at desired WT:1-mut:2-mut molar mixing ratios
gg-nnk simulate outputs/avr_pik -c examples/avr_pik/design.yaml --ratios 60:20:20 -o outputs/avr_pik/sim

# 5. Analyze empirical Amplicon-EZ paired-end FASTQ reads
gg-nnk qc \
  --r1 paper/data/raw/AVR-Pik-NNK-L1-3-full_R1.fastq.gz \
  --r2 paper/data/raw/AVR-Pik-NNK-L1-3-full_R2.fastq.gz \
  --ref paper/references/avr-pikd.fasta paper/references/avr-pika_l1_l3.fasta paper/references/avr-pika_l2.fasta \
  --flank5 GAATTAATG --flank3 GCTTAATCGA \
  --name AVR-Pik_NNK -o outputs/qc_avrpik
```

All CLI subcommands support `--json` for structured machine-readable output. See [`CODE_WALKTHROUGH.md`](CODE_WALKTHROUGH.md) for a step-by-step code & algorithm audit guide, [`AGENTS.md`](AGENTS.md) if you are running `gg-nnk` with an AI coding agent, and [`PROTOCOL.md`](PROTOCOL.md) for the companion bench protocol.

---

## Interactive Notebook Workflow

Three focused Jupyter notebooks wrap the exact same Python API:

1. [`notebooks/01_design_and_order.ipynb`](notebooks/01_design_and_order.ipynb) — Plan fragments (full-gene 3× stagger or targeted LRR conserved-junction 1× mode), generate the 2D primer matrix, summarize single-pool IDT synthesis costs, and export `idt_oligo_order.xlsx` + `primers.csv`.
2. [`notebooks/02_validate_and_simulate.ipynb`](notebooks/02_validate_and_simulate.ipynb) — Run step-by-step in silico Golden Gate digestion/ligation verification, audit NNK-induced Type IIS hazards, and simulate assembly/sequencing heatmaps, positional coverage, edit-distance histograms, and early-stop fractions across mixing ratios.
3. [`notebooks/03_sequencing_qc.ipynb`](notebooks/03_sequencing_qc.ipynb) — Walk through Amplicon-EZ paired-end analysis on the example libraries with direct *Simulated vs. Observed* comparison.

---

## Repository Layout

```text
├── pyproject.toml           # Packages ONLY src/gg_nnk/ (lean install)
├── CODE_WALKTHROUGH.md      # Full step-by-step code logic & algorithm audit guide
├── AGENTS.md                # Guide for AI coding agents using `gg-nnk`
├── PROTOCOL.md              # Wet-lab bench protocol
├── src/gg_nnk/              # Core reusable library & CLI (zero study hardcoding)
├── notebooks/               # User-facing 3-notebook workflow
├── examples/                # Ready-to-run configs (avr_pik & lrr_targeted)
├── tests/                   # Automated pytest suite
└── paper/                   # Self-contained preprint data, benchmarks & figure scripts
```

To reproduce the preprint analyses (AVR-PikA/D NNK vs. Pikh-1 oxo-epPCR vs. simulated GeneMorph II, formal information-density math, technoeconomic break-even phase diagram, empirical indel forensics, and retrospective v1 experimental QC audit), see [`paper/README.md`](paper/README.md) and [`paper/PAPER_CODE_WALKTHROUGH.md`](paper/PAPER_CODE_WALKTHROUGH.md).