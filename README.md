# GG-NNK (`gg-nnk`)

Open-source toolkit for designing, checking, simulating, and analyzing **single-pool multiplexed NNK Golden Gate combinatorial mutagenesis libraries**.

Implements and extends **single-pool combinatorial NNK Golden Gate mutagenesis** (building on the tiled NNK Golden Gate framework introduced by [Frei et al., *Nat. Biomed. Eng.*, 2025](https://www.nature.com/articles/s41551-025-01353-4)):

* **Single-pool 2D primer multiplexing:** Forward primer handles identify the fragment ($F$ primers) and reverse primer handles identify the `(sub-library, mutation tier)` ($L \times M$ primers), so every fragment and mutation tier can be ordered together inside **one IDT oPool**.
* **Automated fragment splitting & overhang selection:** Uses all five bundled experimental T4 DNA ligase overhang fidelity matrices from [Pryor et al., *PLOS ONE*, 2020](https://doi.org/10.1371/journal.pone.0238592) (**BsaI-HFv2**, **BsmBI-v2**, **Esp3I**, **BbsI-HF** with 2-nt spacer, and **SapI** with 3-nt overhangs) to design **3 staggered sub-libraries** for full-gene scans (keeping 100% single and pairwise codon coverage) — or **1 sub-library with conserved-region junctions** for targeted scans (e.g., LRR surface residues or antibody CDRs).
* **Pre-order verification & library simulation:** Checks every primer pair for cross-dimers and template mispriming, scans for wild-type and **NNK-induced internal Type IIS cut sites** (suggesting silent codon swaps), assembles the full plasmid in silico from your GenBank acceptor vector, and simulates mutation-count distributions and amino acid coverage before ordering.
* **Built-in Amplicon-EZ sequencing QC:** Pure-Python quality-weighted paired-end read merging, multi-allele reference matching, and diagnostic plots that match the simulation plots directly.

---

## Installation

Recommended (`uv`, ~5 s install):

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

## Quickstart (Command Line)

Every library is configured by a single `design.yaml` settings file (see [`examples/avr_pik/design.yaml`](examples/avr_pik/design.yaml) and [`examples/lrr_targeted/design.yaml`](examples/lrr_targeted/design.yaml)):

```bash
# Plan fragments & high-fidelity Golden Gate overhangs
gg-nnk plan examples/avr_pik/design.yaml -o outputs/avr_pik/fragments.csv

# Generate mutant oligos, 2D primers, IDT order Excel, and cost breakdown
gg-nnk build examples/avr_pik/design.yaml -o outputs/avr_pik

# Check primer orthogonality, Type IIS sites, and in silico Golden Gate assembly
gg-nnk verify outputs/avr_pik -c examples/avr_pik/design.yaml

# Simulate assembly & sequencing at chosen WT:1-mut:2-mut molar mixing ratios
gg-nnk simulate outputs/avr_pik -c examples/avr_pik/design.yaml --ratios 60:20:20 -o outputs/avr_pik/sim

# Analyze paired-end Amplicon-EZ FASTQ reads
gg-nnk qc \
  --r1 paper/data/raw/AVR-Pik-NNK-L1-3-full_R1.fastq.gz \
  --r2 paper/data/raw/AVR-Pik-NNK-L1-3-full_R2.fastq.gz \
  --ref paper/references/avr-pikd.fasta paper/references/avr-pika_l1_l3.fasta paper/references/avr-pika_l2.fasta \
  --flank5 GAATTAATG --flank3 GCTTAATCGA \
  --name AVR-Pik_NNK -o outputs/qc_avrpik
```

Every command supports `--json` to print results as JSON for scripts or AI agents. See [`CODE_WALKTHROUGH.md`](CODE_WALKTHROUGH.md) for a step-by-step walkthrough of how the code works, [`AGENTS.md`](AGENTS.md) if you are using an AI coding agent, and [`PROTOCOL.md`](PROTOCOL.md) for the bench protocol.

---

## Interactive Notebook Workflow

Three focused Jupyter notebooks run the exact same Python functions interactively:

* [`notebooks/01_design_and_order.ipynb`](notebooks/01_design_and_order.ipynb) — Plan fragments (full-gene 3× stagger or targeted conserved-junction 1× mode), generate the 2D primer set, estimate single-pool IDT synthesis costs, and export `idt_oligo_order.xlsx` + `primers.csv`.
* [`notebooks/02_validate_and_simulate.ipynb`](notebooks/02_validate_and_simulate.ipynb) — Run in silico Golden Gate digestion and ligation checks, scan for NNK-induced Type IIS cut sites, and simulate heatmaps, positional coverage, mutation-count histograms, and early-stop rates across mixing ratios.
* [`notebooks/03_sequencing_qc.ipynb`](notebooks/03_sequencing_qc.ipynb) — Walk through Amplicon-EZ paired-end analysis on the example libraries with direct *Simulated vs. Observed* comparison.

---

## Repository Layout

```text
├── pyproject.toml           # Installs only src/gg_nnk/
├── CODE_WALKTHROUGH.md      # Step-by-step walkthrough of the reusable package
├── AGENTS.md                # Guide for AI coding agents using `gg-nnk`
├── PROTOCOL.md              # Wet-lab bench protocol
├── src/gg_nnk/              # Core reusable library & CLI (general-purpose)
├── notebooks/               # Interactive 3-notebook workflow
├── examples/                # Ready-to-run examples (avr_pik & lrr_targeted)
├── tests/                   # Automated pytest suite
└── paper/                   # Preprint data, benchmarks & figure scripts
```

To reproduce the preprint analyses (AVR-PikA/D NNK vs. Pikh-1 oxo-epPCR vs. simulated GeneMorph II, information-density math, cost-vs-information phase diagram, empirical indel forensics, and retrospective v1 order audit), see [`paper/README.md`](paper/README.md) and [`paper/PAPER_CODE_WALKTHROUGH.md`](paper/PAPER_CODE_WALKTHROUGH.md).