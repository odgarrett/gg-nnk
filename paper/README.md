# Preprint Benchmarks & Figure Reproduction (`paper/`)

This directory contains all study-specific datasets, reference sequences, epPCR simulations, information-density math, and technoeconomic modeling used to benchmark **single-pool multiplexed NNK Golden Gate mutagenesis** (`nnk-oligo`, building on [Frei et al., 2025](https://www.nature.com/articles/s41551-025-01353-4)) against error-prone PCR (empirical oxo-dNTP epPCR and simulated Agilent GeneMorph II Mutazyme II).

All scripts here import from the reusable `nnk_oligo` package (strict one-way dependency).

---

## Reproducing All Preprint Figures & Tables

```bash
uv sync --extra dev --extra paper
.venv/bin/python paper/analysis/build_figures.py
```

### Generated Outputs

* **Figures (`paper/figures/`, PDF + 300 DPI PNG):**
  * `fig1_cost_scaling` — Upfront IDT oPool + 2D primer matrix cost scaling and component breakdown across protein lengths (50–350 aa) for full-gene 3× stagger (Academic & Standard IDT), targeted 30% sites (1× conserved junctions), and epPCR.
  * `fig2_simulation_titration` — Pre-order Monte Carlo edit-distance titration (80:10:10, 70:15:15, 60:20:20) and equimolar vs. skewed sub-library pooling (illustrating periodic GG junction coverage dips).
  * `fig3_avrpik_nnk_validation` — Empirical Amplicon-EZ QC of the AVR-PikA/D NNK *E. coli* library (99.89% single-AA completeness, flat positional coverage across GG junctions, and Simulated vs. Observed edit-distance agreement).
  * `fig4_nnk_vs_eppcr_benchmark` — Side-by-side comparison of Empirical AVR-Pik NNK-GGA, Empirical Pikh-1 oxo-dNTP epPCR, and Simulated GeneMorph II (Mutazyme II) including accessible AA heatmaps, 12-channel nucleotide substitution spectra, and variant fate breakdown.
  * `fig5_info_density_technoeconomics` — Per-site effective alphabet ($N_{\text{eff}} = 2^H$), sampling occupancy curves vs. the single-nt genetic code ceiling, and the empirically parameterized 2D **Cost per Unit of Information** Phase Diagram ($L_{\text{mut}}$ vs. total downstream screening spend $C_{\text{screen}}$), annotated with literature-grounded screening cost benchmarks.
  * `fig6_indel_forensics_v1_to_v2` — Empirical indel forensics of the v1 prototype AVR-PikA/D NNK library (size/origin split, junction-locked large deletions vs. flat `-1 nt` synthesis background, molecular proof of the `-111 nt` `L1M0_R` mispriming chimera, and codon 88 NNK-BsaI depletion) paired directly with the algorithmic upgrades delivered in `nnk-oligo` v2.
* **Processed Data (`paper/data/processed/`):**
  * `summary_metrics.json` — Master table of exact empirical, simulated, technoeconomic, and v1 prototype forensic values referenced in the manuscript.
  * `indel_forensics_summary.csv` — Breakdown of empirical indel size classes and top junction mis-ligation species in AVR-Pik NNK v1.
  * `information_density_table.csv` — Formal Shannon entropy, $N_{\text{eff}}$, stop/synonymous rates, and $k = 1, 2, 3$ combinatorial gains.
  * `cost_scaling_idt_uc.csv` & `cost_scaling_idt_standard.csv` — Full build-cost scaling tables.
  * `avrpik_nnk_variants.csv.gz` & `pikh1_oxo_eppcr_variants.csv.gz` — Processed variant count tables.
* **References & Provenance (`paper/references/`):**
  * `screening_cost_benchmarks.md` & `screening_cost_benchmarks.csv` — Primary peer-reviewed cost benchmarks for high-throughput quantitative protein screens (droplet microfluidics, pooled DMS/cDNA display, Y2H + NGS, uSort-M clonal parsing, robotic plate + evSeq/LevSeq, mammalian multiwell/ELISA, and purified mammalian biophysical panels) used to ground Figure 5C.
  * `avr_pikd_fragments.csv` & `v1_prototype_primers.csv` — Exact manual fragment splits and 16 prototype 2D PCR handles (`16 nt`, $T_m = 54\,^\circ\text{C}$) used to synthesize the empirical AVR-PikA/D NNK library.

---

## Provenance of the Empirical AVR-Pik Library & Prototype-to-v2 Upgrades

The empirical AVR-PikA/D NNK Amplicon-EZ dataset was generated using the **v1 prototype notebook** (preserved in git history at commit `280c4d9`), which used manually partitioned 3× staggered Golden Gate fragments (`paper/references/avr_pikd_fragments.csv`) and 16 automatically drawn 16-nt amplification handles (`paper/references/v1_prototype_primers.csv`) before the package refactor.

Deep forensic QC of the empirical *E. coli* sequencing reads (`paper/analysis/indel_forensics.py`, Figure 6) revealed that **63.5% of all observed indels** (13.0% of all 38,733 extracted CDS reads) were **junction-associated deletions $\ge 4$ nt**, whereas uniform `-1 nt` synthesis/PCR deletions accounted for only 3.7% of reads (`0.66×` depleted inside 4-nt GG overhangs; ~5–6% total small indels above the 2.2% Pikh-1 oxo-epPCR baseline). Four specific empirical failure modes directly motivated the algorithmic upgrades shipped in **`nnk-oligo` v2**:

| # | Empirical Defect in v1 Prototype Build | Quantitative Evidence (AVR-Pik Amplicon-EZ) | Upgrade Delivered in `nnk-oligo` v2 |
|---|---|---|---|
| **1** | **Template-internal handle mispriming** (16-nt handles generated without checking complementarity to the target CDS) | Prototype reverse primer `AVR-Pik_NNK_L1M0_R` (`rc = GTCTGGCGATAGTCGA`) had a 9/10-bp match (exact 6-nt 3' match) to `AVR-Pik` nt 221–231 (`GTCTGGTGAT`), mispriming on L2 F5 and creating a **−111 nt cross-sublibrary chimera** (`1,221` reads = **3.15%** of all reads) with **~236× enrichment** of the primer-encoded `T227C` footprint (`19.2%` vs `0.08%`) and `51.4% CTGA / 48.6% CAGA` *E. coli* heteroduplex resolution. | `nnk_oligo.handles.check_orthogonality` enforces 20-nt ($60\,^\circ\text{C}$) handles, blocks 6-nt 3' / 9-nt internal template matches, checks Type IIS junction sites, and fixes cross-dimer screening — retrospectively flagging **6/16 v1 primers** while passing **15/15 (100%)** of v2 auto-generated primers. |
| **2** | **Unoptimized manual Golden Gate overhangs** | Manual L1 overhangs had Pryor et al. (2020) fidelity `0.9434` (`GATT` × vector `GCTT`, off-target count = 9), driving empirical fragment-skipping deletions (`-48 nt`, `-182 nt`, `-171 nt`, `-208 nt`; `81.0%` of deletions $\le -31$ nt have both endpoints at GG/vector junctions). | `nnk_oligo.design.plan_fragments` uses bundled offline Pryor et al. (2020) 256×256 T4 ligase fidelity matrices to lift AVR-Pik sub-library fidelities from **`0.943 / 0.958 / 0.988` → `1.000 / 1.000 / 1.000`**. |
| **3** | **Unequal sub-library ligation fidelity & pooling skew** | L3's higher manual fidelity (`0.9883`) produced slight L3 over-representation and subtle dips at all 5 L3 overhangs (including `GCAA` at codon 72, home of the only 2 missing AA substitutions `C72H`/`C72Q`). | Equalized `1.000` fidelities across sub-libraries, pre-order skewed-pooling simulation diagnostics (`nnk_oligo.simulate`), and Qubit-normalized equimolar pooling in `PROTOCOL.md`. |
| **4** | **Unflagged NNK-induced internal Type IIS cut sites** | At codon `K88`, the 4 amino-acid substitutions that strictly create an internal BsaI site under NNK were empirically depleted **2–5×** vs. the non-BsaI site median (`63` reads): `K88Q` (`0.22×`), `K88M` (`0.29×`), `K88E` (`0.52×`), `K88W` (`0.54×`). | `nnk_oligo.validate.scan_type_iis_hazards` automatically flags both WT and probabilistic NNK-induced Type IIS hazards during `nnk-oligo verify` and proposes synonymous WT codon swaps before synthesis. |


