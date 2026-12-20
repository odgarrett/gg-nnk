# Preprint Benchmarks & Figure Reproduction (`paper/`)

This directory holds all study-specific sequencing datasets, reference sequences, epPCR simulations, information-density calculations, and technoeconomic models used to benchmark **single-pool multiplexed NNK Golden Gate mutagenesis** (`gg-nnk`, building on [Frei et al., 2025](https://www.nature.com/articles/s41551-025-01353-4)) against error-prone PCR (empirical oxo-dNTP epPCR and simulated Agilent GeneMorph II Mutazyme II).

All scripts here import from the reusable `gg_nnk` package (never the reverse). For a step-by-step guide to every equation, simulation choice, and analysis script in `paper/analysis/`, see [`PAPER_CODE_WALKTHROUGH.md`](PAPER_CODE_WALKTHROUGH.md) (companion to [`../CODE_WALKTHROUGH.md`](../CODE_WALKTHROUGH.md) for the reusable package).

---

## Reproducing All Figures & Tables

```bash
uv sync --extra dev --extra paper
.venv/bin/python paper/analysis/build_figures.py
```

### Generated Outputs

* **Main Figures (`paper/figures/`, PDF + 300 DPI PNG):**
  * `fig1_cost_scaling` — Upfront IDT oPool + 2D primer cost scaling and component breakdown across protein lengths (50–350 aa) for full-gene 3× stagger (Academic & Standard IDT), targeted 30% sites (1× conserved junctions), and epPCR.
  * `fig2_simulation_titration` — Pre-order mutation-count titration simulations (80:10:10, 70:15:15, 60:20:20) and equimolar vs. skewed sub-library pooling (illustrating periodic Golden Gate junction coverage dips).
  * `fig3_avrpik_nnk_validation` — Empirical Amplicon-EZ QC of the AVR-PikA/D NNK *E. coli* library (99.89% single-AA coverage, uniform positional coverage across junctions, and Simulated vs. Observed mutation-count agreement).
  * `fig4_nnk_vs_eppcr_benchmark` — Side-by-side comparison of Empirical AVR-Pik NNK-GGA, Empirical Pikh-1 oxo-dNTP epPCR, and Simulated GeneMorph II (Mutazyme II), showing accessible AA heatmaps, 12-channel nucleotide substitution spectra, and variant fate breakdown.
  * `fig5_info_density_technoeconomics` — Per-site effective alphabet ($N_{\text{eff}} = 2^H$), sampling coverage curves vs. the single-nt genetic code ceiling, and the 2D **Cost per Unit of Information** phase diagram ($L_{\text{mut}}$ vs. total downstream screening spend $C_{\text{screen}}$) annotated with published screening cost benchmarks.
* **Supplemental Figures (`paper/figures/`, PDF + 300 DPI PNG):**
  * `figS1_indel_forensics_v1_to_v2` — **Supplemental Figure S1:** Empirical indel forensics of the prototype v1 AVR-PikA/D NNK library (size/origin breakdown, junction-locked large deletions vs. flat `-1 nt` synthesis background, molecular proof of the `-111 nt` `L1M0_R` mispriming chimera, and codon 88 NNK-BsaI depletion) paired directly with the safeguards delivered in `gg-nnk` v2.
  * `figS2_v1_order_qc_audit` — **Supplemental Figure S2:** Retrospective `gg-nnk` v2 QC audit of the 4 archived experimental v1 order files (`paper/references/v1_experimental/`): 16-primer × 5-rule orthogonality matrix (10/16 PASS, 6/16 FAIL), Pryor 2020 overhang off-target clash profile vs. v2 auto-plan, 2,185-oligo length distribution & integrity scorecard (2,185/2,185 IDT Excel match; 6/6 in silico CDS & 3/3 plasmid assemblies PASS), and codon-level NNK-induced BsaI cleavage hazard map.
* **Processed Data (`paper/data/processed/`):**
  * `summary_metrics.json` — Master summary of exact empirical, simulated, technoeconomic, indel-forensic, and retrospective v1 QC audit values cited in the manuscript.
  * `indel_forensics_summary.csv` — Indel size classes and top junction mis-ligation species in AVR-Pik NNK v1.
  * `v1_qc_audit.json` & `v1_primer_audit.csv` — Complete `gg-nnk` v2 QC audit summary and 16×5 per-primer rule matrix for the archived experimental v1 order.
  * `information_density_table.csv` — Shannon entropy, $N_{\text{eff}}$, stop/synonymous rates, and $k = 1, 2, 3$ combinatorial gains.
  * `cost_scaling_idt_uc.csv` & `cost_scaling_idt_standard.csv` — Full build-cost scaling tables.
  * `avrpik_nnk_variants.csv.gz` & `pikh1_oxo_eppcr_variants.csv.gz` — Processed variant count tables.
* **References & Provenance (`paper/references/`):**
  * `v1_experimental/` — Complete archived experimental v1 order files used to synthesize the empirical AVR-PikA/D NNK library (`AVR-Pik_fragments.xlsx`, `all_oligos_3-libs_no_stop.csv`, `all_oligos_3-libs_idt_no_stop.xlsx`, `primers.csv`).
  * `screening_cost_benchmarks.md` & `screening_cost_benchmarks.csv` — Peer-reviewed cost benchmarks for quantitative protein screens (droplet microfluidics, cDNA display DMS, YSD + FACS + NGS, Y2H + NGS, uSort-M clonal parsing, robotic plate + evSeq/LevSeq, mammalian multiwell/ELISA, and purified mammalian biophysical panels) used in Figure 5C.
  * `avr_pikd_fragments.csv` & `v1_prototype_primers.csv` — CSV exports of the manual fragment splits and 16 prototype 2D PCR handles (`16 nt`, $T_m = 54\,^\circ\text{C}$).

---

## Provenance of the Empirical AVR-Pik Library & Prototype-to-v2 Upgrades

The empirical AVR-PikA/D NNK Amplicon-EZ dataset was generated using the **prototype v1 notebook** (preserved in git history at commit `280c4d9`), which used manually split 3× staggered Golden Gate fragments (`paper/references/v1_experimental/AVR-Pik_fragments.xlsx`) and 16 automatically drawn 16-nt amplification handles (`paper/references/v1_experimental/primers.csv`) before the package rewrite.

Forensic analysis of the *E. coli* sequencing reads (`paper/analysis/indel_forensics.py`, **Supplemental Figure S1**) revealed that **63.5% of all observed indels** (13.0% of all 38,733 extracted CDS reads) were **junction-associated deletions $\ge 4$ nt**, whereas uniform `-1 nt` synthesis/PCR deletions accounted for only 3.7% of reads (`0.66×` depleted inside 4-nt GG overhangs; ~5–6% total small indels above the 2.2% Pikh-1 oxo-epPCR baseline). Four specific defects in the prototype build directly motivated the upgrades delivered in **`gg-nnk` v2** (audited end-to-end in **Supplemental Figure S2**):

| Empirical Defect in Prototype v1 Build | Quantitative Evidence (AVR-Pik Amplicon-EZ) | Upgrade Delivered in `gg-nnk` v2 |
|---|---|---|
| **Template-internal handle mispriming** (16-nt handles generated without checking binding to the target gene) | Reverse primer `AVR-Pik_NNK_L1M0_R` (`rc = GTCTGGCGATAGTCGA`) had a 9/10-bp match (exact 6-nt 3' match) to `AVR-Pik` nt 221–231 (`GTCTGGTGAT`), mispriming on L2 F5 and creating a **−111 nt cross-sublibrary chimera** (`1,221` reads = **3.15%** of all reads) with **~236× enrichment** of the primer-encoded `T227C` footprint (`19.2%` vs `0.08%`) and `51.4% CTGA / 48.6% CAGA` *E. coli* heteroduplex resolution. | `gg_nnk.handles.check_orthogonality` enforces 20-nt ($60\,^\circ\text{C}$) handles, blocks 6-nt 3' and 9-nt internal template matches, checks Type IIS junction sites, and screens every primer pair for cross-dimers — catching **6/16 v1 primers** while passing **15/15 (100%)** of v2 primers. |
| **Unoptimized manual Golden Gate overhangs** | Manual L1 overhangs had Pryor et al. (2020) fidelity `0.9434` (`GATT` × vector `GCTT`, off-target count = 9), driving fragment-skipping deletions (`-48 nt`, `-182 nt`, `-171 nt`, `-208 nt`; `81.0%` of deletions $\le -31$ nt have both endpoints at GG/vector junctions). | `gg_nnk.design.plan_fragments` uses bundled Pryor et al. (2020) 256×256 T4 ligase fidelity tables to lift AVR-Pik sub-library fidelities from **`0.943 / 0.958 / 0.988` → `1.000 / 1.000 / 1.000`** (`0` off-target clashes). |
| **Unequal sub-library ligation fidelity & pooling skew** | L3's higher manual fidelity (`0.9883`) produced slight L3 over-representation and subtle dips at all 5 L3 overhangs (including `GCAA` at codon 72, home of the only 2 missing AA substitutions `C72H`/`C72Q`). | Equalized `1.000` fidelities across sub-libraries, pre-order skewed-pooling simulations (`gg_nnk.simulate`), and Qubit-normalized equimolar pooling in `PROTOCOL.md`. |
| **Unflagged NNK-induced internal Type IIS cut sites** | At codon `K88`, the 4 amino-acid substitutions that strictly create an internal BsaI site under NNK were depleted **2–5×** vs. the non-BsaI site median (`63` reads): `K88Q` (`0.22×`), `K88M` (`0.29×`), `K88E` (`0.52×`), `K88W` (`0.54×`). | `gg_nnk.mutate.scan_type_iis_hazards` automatically flags both WT and probabilistic NNK-induced Type IIS sites during `gg-nnk verify` and proposes silent WT codon swaps before ordering. |
