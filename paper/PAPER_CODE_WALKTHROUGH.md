# Manuscript Analysis Code Walkthrough & Audit Guide (`paper/analysis/`)

This document walks through the **manuscript-specific benchmark, modeling, forensic, and figure-generation codebase** inside [`paper/analysis/`](analysis/) — the companion to the core reusable package walkthrough in [`CODE_WALKTHROUGH.md`](../CODE_WALKTHROUGH.md).

It is written for a scientist with intermediate Python familiarity who wants to **audit every mathematical model, simulation assumption, empirical alignment heuristic, and figure panel** in the preprint before writing the Results/Methods sections or adapting the analyses to new datasets.

---

## Table of Contents

1. [Architecture & Strict One-Way Dependency](#1-architecture--strict-one-way-dependency)
2. [Module 1 — Formal Information Density & Sampling Theory (`info_density.py`)](#2-module-1--formal-information-density--sampling-theory-info_densitypy)
3. [Module 2 — Vectorized epPCR Library Simulator (`eppcr_models.py`)](#3-module-2--vectorized-eppcr-library-simulator-eppcr_modelspy)
4. [Module 3 — Cost Scaling & Technoeconomic Phase Diagram (`technoeconomic.py`)](#4-module-3--cost-scaling--technoeconomic-phase-diagram-technoeconomicpy)
5. [Module 4 — Empirical Indel Forensics & v1-to-v2 Attribution (`indel_forensics.py`)](#5-module-4--empirical-indel-forensics--v1-to-v2-attribution-indel_forensicspy)
6. [Module 5 — Retrospective v2 QC Audit of Archived v1 Experimental Order (`v1_qc_audit.py`)](#6-module-5--retrospective-v2-qc-audit-of-archived-v1-experimental-order-v1_qc_auditpy)
7. [Module 6 — Master Figure & Metrics Orchestrator (`build_figures.py`)](#7-module-6--master-figure--metrics-orchestrator-build_figurespy)
8. [Audit Notes: Key Modeling Assumptions & Caveats](#8-audit-notes-key-modeling-assumptions--caveats)

---

## 1. Architecture & Strict One-Way Dependency

The repository enforces a strict one-way boundary:
* **`src/gg_nnk/`** is the general-purpose, reusable package (zero hardcoded gene names, study costs, or benchmark datasets).
* **`paper/analysis/`** imports from `gg_nnk` — **never the reverse**. Every figure in `paper/figures/` and every processed table in `paper/data/processed/` is reproducibly generated from raw inputs by [`paper/analysis/build_figures.py`](analysis/build_figures.py).

```mermaid
flowchart TD
    RAW["paper/data/raw/<br/>AVR-Pik NNK & Pikh-1 oxo-epPCR FASTQ.gz"] --> BF["build_figures.py<br/>Master orchestrator"]
    REF["paper/references/<br/>FASTAs, v1_experimental/,<br/>screening_cost_benchmarks.csv"] --> BF
    PKG["src/gg_nnk/<br/>design, mutate, handles, assemble,<br/>validate, simulate, qc, plots"] --> BF

    BF --> ID["info_density.py<br/>Shannon H, N_eff = 2^H,<br/>1/2/3-nt Markov, Coupon Collector"]
    BF --> EP["eppcr_models.py<br/>Mutazyme II, Taq/Mn2+, oxo-dNTP<br/>Monte Carlo simulator"]
    BF --> TE["technoeconomic.py<br/>IDT cost scaling &<br/>Cost-per-Unit-of-Info phase diagram"]
    BF --> IF["indel_forensics.py<br/>-1 nt / gap alignment,<br/>-111 nt chimera, K88 BsaI depletion"]
    BF --> V1["v1_qc_audit.py<br/>Archived 2,185-oligo order,<br/>16x5 primer matrix, Pryor clashes"]

    ID & EP & TE & IF & V1 --> OUT["paper/figures/ (Figs 1–6 + Fig S1)<br/>paper/data/processed/ (summary_metrics.json + CSVs)"]
```

### Fast Partial Regeneration Flags (`build_figures.py`)
Running the full pipeline (`.venv/bin/python paper/analysis/build_figures.py`) parses both Amplicon-EZ FASTQ datasets (~287k paired reads total), runs all simulations, regenerates **Figures 1–6 + Supplemental Figure S1**, and writes `paper/data/processed/summary_metrics.json`. For rapid iteration on individual figures without re-parsing raw FASTQs, `build_figures.py` also supports four targeted flags:
* `--fig5-only`: Regenerates Figure 5 and `technoeconomic_highlights` from cached processed variant tables and `information_density_table.csv`.
* `--fig6-only`: Regenerates Figure 6, `indel_forensics_summary.csv`, and `v1_prototype_forensics`.
* `--figS1-only`: Regenerates Supplemental Figure S1, `v1_qc_audit.json`, `v1_primer_audit.csv`, and `v1_experimental_qc_audit`.
* `--fig125-only`: Regenerates Figures 1, 2, and 5 plus cost tables without re-parsing FASTQs.

---

## 2. Module 1 — Formal Information Density & Sampling Theory (`info_density.py`)

[`paper/analysis/info_density.py`](analysis/info_density.py) formalizes **why NNK mutagenesis carries dramatically higher information density per mutated residue than error-prone PCR**, using exact codon-table probability calculations (no Monte Carlo noise).

### 2.1 Mutational Spectra Constants
Three nucleotide substitution spectra are defined as 12-channel `(wt_base, mut_base) -> relative_weight` dictionaries:
* **`MUTAZYME_II_SPECTRUM`** & **`MUTAZYME_II_INDEL_SHARE = 5.5%`**: Transcribed directly from the Agilent GeneMorph II Instruction Manual (Cat #200550, Rev D0, Table II), splitting each complementary pair (e.g., `A→G / T→C = 17.5%`) equally across the two strands (`17.5 / 2`).
* **`TAQ_MN_SPECTRUM`** & **`TAQ_MN_INDEL_SHARE = 4.5%`**: Classic $\text{Taq}/\text{Mn}^{2+}$ bias (heavily skewed toward `A→T / T→A` at 40.9% and `A→G / T→C` at 27.6%).
* **`UNIFORM_NT_SPECTRUM`**: Theoretical unbiased single-nucleotide substitution (all 12 channels equal to `1.0`) — represents the **absolute upper bound** of any single-nucleotide-hit mutagenesis method under the standard genetic code.
* **`spectrum_from_nt_matrix(nt_matrix)`**: Converts the empirical `4×4` nucleotide substitution matrix measured by `gg_nnk.qc` (e.g., from our Pikh-1 oxo-dNTP epPCR dataset) into the exact same normalized 12-channel dict.

### 2.2 Per-Site Shannon Entropy ($H$) & Effective Alphabet ($N_{\text{eff}} = 2^H$)
Intuitively, why isn't "number of reachable amino acids" enough to compare libraries? Suppose a method can technically reach 10 amino acids at a site, but 90% of mutations produce Alanine and only 1% each go to the other 9. **Shannon entropy** and its exponentiated Hill number ($D_1$, or effective alphabet size $N_{\text{eff}}$) capture **both** reachability *and* evenness in intuitive units ("equivalent number of equally frequent amino acids"):

$$H = -\sum_{a \in \mathcal{A}} p_a \log_2 p_a \quad\text{(bits)}, \qquad N_{\text{eff}} = 2^H \quad\text{(effective amino acids)}$$

* **`degenerate_codon_stats(deg_codon, ref_seq)`**:
  1. Expands all concrete triplets in `deg_codon` (32 triplets for `NNK`, 64 for `NNN`) using `IUPAC_BASES` and `CODON_TABLE`.
  2. Computes `stop_hit_frac` (`1/32 = 3.125%` for `NNK` vs. `3/64 = 4.6875%` for `NNN`) and `sense_entropy_bits` / `sense_neff` across all 20 sense amino acids (`NNK`: $N_{\text{eff}} = 18.88$ out of 20; `NNN`: $17.85$).
  3. When `ref_seq` (AVR-PikD, 92 codons) is supplied, loops over every WT codon, removes `wt_aa` (which becomes a synonymous hit — `synonymous_hit_frac`), and computes the mean non-WT entropy and $N_{\text{eff}}$ across the actual protein (`NNK`: **19.00/19 reachable**, `nonwt_neff = 17.88` effective non-WT AAs!).
* **`single_nt_eppcr_stats(ref_seq, spectrum)`**:
  * For every WT codon in `ref_seq`, enumerates all **9 single-nucleotide neighbors** (3 codon positions × 3 alternative bases), weights each neighbor by `spectrum[(b_wt, b_mut)]`, separates hits into `synonymous`, `stop`, and `missense` (accumulating weights per target AA), and averages `reachable_nonwt_aas`, `synonymous_hit_frac`, `stop_hit_frac`, and `nonwt_entropy_bits` across the gene.
  * **Key quantitative finding:** Even an *ideally unbiased* single-nt polymerase can only reach **~5.7** non-WT amino acids per codon ($N_{\text{eff}} \approx 5.2$); GeneMorph II reaches **~5.7** ($N_{\text{eff}} \approx 4.9$), and empirical oxo-dNTP epPCR drops to **$N_{\text{eff}} \approx 2.9$** because 8-oxo-dGTP/dPTP overwhelmingly drive transitions!
* **`build_information_density_table(ref_seq, empirical_oxo_spectrum)`**:
  * Assembles the master comparison table (`information_density_table.csv`) and computes the combinatorial multi-mutant information gain for $k = 1, 2, 3$ simultaneous mutations:
    $$\text{Gain}(k) = \left(\frac{N_{\text{eff, NNK}}}{N_{\text{eff, epPCR}}}\right)^k$$
    At $k = 1$, NNK delivers **~3.6×** the effective AA diversity per site of GeneMorph II; at $k = 2$ (double mutants), **~13×**; at $k = 3$, **~47×**!

### 2.3 Exact 1/2/3-nt Within-Codon Markov Transition Vector (`single_mutant_probability_vector`)
A fair critique of a purely "single-nt hit" model is: *"Wait — at high mutation rates, epPCR can occasionally hit two nucleotides inside the same codon and access 2-nt-away amino acids!"*
`single_mutant_probability_vector(ref_seq, mode, spectrum, nt_mut_rate=0.007)` models this **analytically and exactly** for Figure 5B:
1. Computes each WT base's relative mutability `base_mu[b]` scaled around `nt_mut_rate` (default `0.007` = 7 mut/kb, GeneMorph II medium rate) and its conditional transition probabilities `cond[b_wt][b_mut]`.
2. For every codon `wt_c` in `ref_seq` and every one of the 64 possible target codons `c_mut` (skipping WT AA and stops), multiplies the exact 3-position independent nucleotide probability:
   $$P(c_{\text{wt}} \to c_{\text{mut}}) = \prod_{j=0}^{2} \begin{cases} 1 - \mu_{b_j} & \text{if } c_{\text{mut}, j} = c_{\text{wt}, j} \\ \mu_{b_j} \cdot P(c_{\text{mut}, j} \mid c_{\text{wt}, j}) & \text{if } c_{\text{mut}, j} \neq c_{\text{wt}, j} \end{cases}$$
   Notice how 1-nt transitions have probability $\mathcal{O}(\mu)$, 2-nt within-codon transitions have probability $\mathcal{O}(\mu^2) \approx 5 \times 10^{-5}$, and 3-nt transitions have probability $\mathcal{O}(\mu^3) \approx 3 \times 10^{-7}$ — all exact, zero approximation!
3. Sums probabilities across synonymous codons for each `(site, aa)` and normalizes over all $19 \times L_{\text{aa}}$ single-AA substitutions.

### 2.4 Exact Coupon-Collector Occupancy (`expected_unique_variants`)
Given any probability vector $\mathbf{p}$ over all $M = 19 L_{\text{aa}}$ single-AA variants and a screening/sequencing depth $N$, the exact expected number of unique substitutions observed after $N$ independent draws is:

$$E[U(N)] = \sum_{i=1}^{M} \left(1 - (1 - p_i)^N\right) = \sum_{i: p_i > 0} -\operatorname{expm1}\!\left(N \cdot \operatorname{log1p}(-p_i)\right)$$

**Why `-np.expm1(n * np.log1p(-p))`?** For 2-nt-away epPCR variants where $p_i \approx 10^{-8}$, naive `1 - (1 - p)**N` loses floating-point precision in IEEE-754 double precision (`1 - 1e-17 == 1.0`). Using `log1p` and `expm1` preserves full 53-bit mantissa accuracy all the way out to $N = 10^{10}$ reads (NovaSeq scale in Figure 5B)!

---

## 3. Module 2 — Vectorized epPCR Library Simulator (`eppcr_models.py`)

[`paper/analysis/eppcr_models.py`](analysis/eppcr_models.py) generates realistic synthetic epPCR read pools (GeneMorph II Medium at `9 mut/kb`, GeneMorph II High at `16 mut/kb`, and our empirical Pikh-1 oxo-dNTP spectrum projected onto AVR-PikD at `11 mut/kb`) and returns the **exact same `LibrarySummary` container** as `gg_nnk.simulate` and `gg_nnk.qc`.

How `simulate_eppcr_library` works step-by-step:
1. **Per-base mutability weights:** Sums outgoing spectrum weights for each base `A/C/G/T`, giving each nucleotide position along `ref_seq` a relative sampling probability `site_p` (so AT-biased polymerases mutate A/T sites proportionally more often, just as in reality).
2. **Poisson mutation counts:** Given `muts_per_kb` and CDS length $L$ (nt), computes total expected events $\lambda_{\text{tot}} = (\text{muts\_per\_kb} / 1000) \cdot L$, then splits into point substitutions $\lambda_{\text{sub}} = \lambda_{\text{tot}}(1 - f_{\text{indel}})$ and indels $\lambda_{\text{indel}} = \lambda_{\text{tot}} f_{\text{indel}}$ (with $f_{\text{indel}} = 5.5\%$ for Mutazyme II).
3. **Molecule generation:** For each of `n_reads` molecules (e.g., `38,733` matched to AVR-Pik Amplicon-EZ depth):
   * Draws `k_sub ~ Poisson(λ_sub)` positions without replacement using `site_p`, and mutates each base using its conditional spectrum `cond_probs[base]`.
   * If `k_ind ~ Poisson(λ_indel) > 0`, deletes a random nucleotide (representing Mutazyme II's dominant 1-nt deletion mode: 4.8% del vs. 0.7% ins).
4. **Unified summarization:** Passes the resulting `Counter[str]` directly to `gg_nnk.simulate.summarize_variant_counts`, guaranteeing identical AA heatmaps, $N_{\text{eff}}$, edit-distance distributions, and fate breakdowns in Figures 4 & 5.

---

## 4. Module 3 — Cost Scaling & Technoeconomic Phase Diagram (`technoeconomic.py`)

[`paper/analysis/technoeconomic.py`](analysis/technoeconomic.py) answers the central practical question for protein engineers: **"When does spending more upfront on a single-pool NNK-GGA library beat a \$120 epPCR kit?"**

### 4.1 Analytical Build-Cost Scaling (`estimate_nnk_build_cost` & `cost_scaling_table`)
Rather than running `plan_fragments` + `assemble_oligos` at every grid point of a 2D contour plot, `estimate_nnk_build_cost(length_aa, mutable_fraction, n_sublibraries, ...)` computes the exact analytical oligo count using `divmod` fragment partitioning:
1. Number of fragments: `n_frags = max(2, round((3 * length_aa) / frag_len_nt))` (with default `frag_len_nt = 48`).
2. Mean full oligo length: `oligo_len = 2 * (handle_len + 6 + 1 + 4) + (3 * length_aa / n_frags)` (20-nt handles + 6-nt BsaI + 1-nt spacer + 4-nt overhang on both ends + inner fragment).
3. Distributes `total_mut = round(length_aa * mutable_fraction)` mutable codons as evenly as possible across `n_frags` via `q, rem = divmod(total_mut, n_frags)`:
   * `rem` fragments carry `q + 1` mutable codons (`1 + (q+1) + C(q+1, 2)` oligos each).
   * `n_frags - rem` fragments carry `q` mutable codons (`1 + q + C(q, 2)` oligos each).
4. Multiplies by `n_sublibraries` (`3` for full-gene staggered scans; `1` for targeted conserved-junction designs like an LRR at `mutable_fraction = 0.30`).
5. Feeds `total_bases` directly into `gg_nnk.assemble.calculate_idt_opool_cost(total_bases, sched)` (exact piecewise IDT Academic `idt_uc` or Standard `idt_standard` pricing) plus `n_primers = n_frags + 3 * n_sublibraries` primers (`$0.14/nt` UC or `$0.25/nt` standard) plus `gg_reagents_usd = $75` per sub-library assembly.

### 4.2 Cost-per-Unit-of-Information Phase Diagram (`compute_cost_per_info_grid`)
Figure 5C frames library choice around **Cost per Unit of Effective Amino Acid Diversity (CPI)** — i.e., total campaign dollars divided by effective amino acid diversity explored ($D_1 = L \cdot N_{\text{eff}} = L \cdot 2^H$):

$$\text{CPI}(m, L, C_{\text{screen}}) = \frac{C_{\text{build}}(m, L) + C_{\text{screen}}}{I(m, L)}$$

where:
* $C_{\text{build}}(m, L)$ is upfront library construction cost (`estimate_nnk_build_cost` for NNK-GGA; `\$120` for GeneMorph II epPCR).
* $C_{\text{screen}}$ is the **total downstream screening campaign spend** (media, reagents, cell sorting/plates, plasmid preps, PCR barcoding, and NGS sequencing — held equal across methods when comparing what your screening budget buys!).
* $\gamma = I_{\text{NNK}} / I_{\text{epPCR}} = N_{\text{eff, NNK}} / N_{\text{eff, epPCR}} > 1$ is the information-density gain ratio (empirically **$\gamma = 3.62\times$** vs. GeneMorph II and **$6.14\times$** vs. oxo-dNTP epPCR on AVR-Pik).

Setting $\text{CPI}_{\text{NNK}} = \text{CPI}_{\text{epPCR}}$ and solving for $C_{\text{screen}}$ yields the **exact analytical break-even screening budget** (the solid and dashed curves in Figure 5C):

$$C_{\text{screen}}^*(L) = \max\!\left(0,\; \frac{C_{\text{NNK}}(L) - \gamma\, C_{\text{epPCR}}}{\gamma - 1}\right)$$

And at any point $(L, C_{\text{screen}})$ on the 2D grid, the shading color plots the **effective AA diversity per total dollar advantage** of NNK-GGA over epPCR:

$$\frac{\text{CPI}_{\text{epPCR}}}{\text{CPI}_{\text{NNK}}} = \gamma \cdot \frac{C_{\text{epPCR}} + C_{\text{screen}}}{C_{\text{NNK}}(L) + C_{\text{screen}}}$$

> **Intuition check:** Notice that $C_{\text{screen}}$ enters cleanly without needing to fix a single arbitrary clone count $N$! Because both libraries enter the same downstream assay budget $C_{\text{screen}}$, any assay whose total campaign spend exceeds $C_{\text{screen}}^*(L)$ (e.g., **\$550** academic / **\$940** list for a 92-aa protein like AVR-Pik; **\$1,300** academic / **\$2,360** list for a 201-aa protein like SARS-CoV-2 RBD) gets **more effective amino acid diversity per total dollar** from single-pool NNK-GGA than from epPCR. Only ultra-cheap bulk selections (e.g., sub-\$500 antibiotic plate/droplet screens on long genes) stay in the epPCR-favored corner. All horizontal reference lines in Figure 5C are documented with primary citations and itemized cost breakdowns in [`paper/references/screening_cost_benchmarks.md`](references/screening_cost_benchmarks.md) and [`screening_cost_benchmarks.csv`](references/screening_cost_benchmarks.csv).

*(Note: `technoeconomic.py` also retains the helper functions `required_clones_for_coverage` and `compute_technoeconomic_grid` from an earlier fixed-coverage formulation; Figure 5C uses `compute_cost_per_info_grid` exclusively.)*

---

## 5. Module 4 — Empirical Indel Forensics & v1-to-v2 Attribution (`indel_forensics.py`)

[`paper/analysis/indel_forensics.py`](analysis/indel_forensics.py) investigates **where every frameshift/indel in the empirical AVR-PikA/D NNK library actually came from**, proving quantitatively how empirical observations of the v1 prototype build motivated each upgrade in `gg-nnk` v2 (Figure 6).

### 5.1 Vectorized Single-Gap & Single-Deletion Aligners (`_locate_single_del`, `_find_best_single_gap`)
Rather than invoking a slow dynamic-programming aligner on ~8,000 indel reads, `indel_forensics.py` exploits the fact that almost every synthesis deletion (`-1 nt`) or Golden Gate fragment-skipping deletion (`-k nt`) is a **single contiguous gap** of exact length `gap = len(ref) - len(read)`:
1. Encodes the read (`len k`) and each WT reference (`len L = 276`) as ASCII `uint8` NumPy arrays.
2. Computes **prefix mismatches** `pref[i]` = mismatches between `read[:i]` and `ref[:i]` (`np.cumsum`).
3. Computes **suffix mismatches** `suff[i]` = mismatches between `read[i:]` and `ref[i + gap:]` (`np.cumsum` reversed).
4. Total mismatch cost for placing the deletion at `[i, i + gap)` is simply `costs = pref + suff` — evaluated for **every possible breakpoint simultaneously in $\mathcal{O}(L)$ vectorized NumPy time**!
5. For `_locate_single_del` (`gap == 1`), also records `best_ambig = len(np.where(costs == min_cost)[0])`: if a `-1 nt` deletion falls inside a homopolymer run (e.g., `AAAA`), `best_ambig > 1` flags it as a homopolymer-ambiguous deletion (and picks the midpoint).
6. Reads with `min_cost > 15` (complex multi-rearrangement artifacts) are excluded from spatial breakpoint profiles so the plots stay clean.

### 5.2 The Four Quantitative Forensic Analyses (`run_v1_prototype_forensics`)
1. **Indel Size Class Breakdown vs. Pikh-1 epPCR Baseline:**
   * Splits AVR-Pik frameshift reads (`20.4%` of 38,733 extracted reads) into 4 classes:
     * Small indels (`±1–3 bp`, oligo synthesis + PCR): **6.9% of all reads** (vs. 2.2% in Pikh-1 oxo-epPCR — leaving ~4.7% attributable to oligo synthesis across 6 tiled ~96 nt oligos).
     * Medium deletions (`-4 to -30 nt`): **5.9% of all reads** — **82.0%** overlap one of the 15 internal 4-nt Golden Gate junctions (`±2 nt`).
     * Large deletions (`≤ -31 nt`): **7.1% of all reads** — **81.0%** have **both** breakpoints within `±3 nt` of a Golden Gate or vector junction (`96.2%` have at least one endpoint at a junction!).
     * Insertions (`≥ +4 nt`): **0.5% of all reads**.
   * **Spatial contrast:** `-1 nt` deletions are **flat** across the 276-nt CDS and actually **depleted (`0.66×`)** inside the 4-nt GG junctions (because a `-1 nt` deletion inside an overhang breaks T4 ligation!). Conversely, large deletions pile up in razor-sharp spikes **exclusively at GG junctions**.
2. **Molecular Proof of the `-111 nt` `L1M0_R` Mispriming Chimera (`1,221` reads = `3.15%` of all reads):**
   * Inspects every `delta == -111` read at its junction (`s[91:95]`): **51.4% carry `CTGA`** (L2 F5 overhang) and **48.6% carry `CAGA`** (L1 F2 overhang) — the classic ~50:50 signature of *E. coli* replication resolving a single-base heteroduplex (`CAGA`/`TCAG` mismatch ligation)!
   * Checks base `227` (shifted to `227 - 111 = 116` in the `-111 nt` chimera) for the `T227C` substitution encoded by the 7th base from the 3' end of reverse primer `AVR-Pik_NNK_L1M0_R` (`rc = GTCTGGC...` vs. WT `GTCTGGT...`): observed in **19.2%** of `-111 nt` chimeras vs. only **0.08%** of full-length reads — a **~236× enrichment** that serves as an unmistakable molecular fingerprint proving `L1M0_R` misprimed internally on L2 F5!
3. **Top 5 Junction Mis-Ligation Species vs. Pryor 2020 Matrix:**
   * Directly queries `mat.loc[oh_a, rev_comp(oh_b)]` on the bundled Pryor 2020 BsaI matrix for `-111 nt` (`CAGA×CTGA`), `-182 nt` (`GAGA→GATT`), `-171 nt` (`AATG→ATGA`), `-208 nt` (`AATG→nt 208`), and `-48 nt` (`GATT→GCTT`, Pryor off-target count = 9, the #1 predicted L1 clash!).
4. **Empirical Codon 88 NNK-Induced BsaI Depletion:**
   * Enumerates all 32 NNK codons at codon 88 (`K88`), checks which target amino acids *strictly* form a `GGTCTC` or `GAGACC` site across their WT flanking bases (`K88E`, `K88M`, `K88Q`, `K88W`), and compares their empirical full-length read counts against the median of the remaining 15 non-BsaI substitutions at site 88 (`63` reads): all 4 are depleted **2–5×** (`0.22×`–`0.54×`, mean `0.39×`).

---

## 6. Module 5 — Retrospective v2 QC Audit of Archived v1 Experimental Order (`v1_qc_audit.py`)

[`paper/analysis/v1_qc_audit.py`](analysis/v1_qc_audit.py) documents and audits all **four actual files used to order and build the empirical v1 AVR-PikA/D library** (permanently archived in [`paper/references/v1_experimental/`](references/v1_experimental/)), running them straight through **`gg-nnk` v2's complete quality-control suite** to generate Supplemental Figure S1 and `paper/data/processed/v1_qc_audit.json` / `v1_primer_audit.csv`.

### 6.1 Archived Experimental Inputs (`paper/references/v1_experimental/`)
1. `AVR-Pik_fragments.xlsx` — 21 rows (18 `AVR-PikD` fragments across L1/L2/L3 + 3 `AVR-PikA` F2 fragments).
2. `all_oligos_3-libs_no_stop.csv` — All **2,185** ordered oligos (`1,880` AVR-PikD + `305` AVR-PikA F2; lengths 79–116 nt, median 96 nt, `216,348` total bases).
3. `all_oligos_3-libs_idt_no_stop.xlsx` — The exact 2,185-row IDT oPool upload sheet (`Pool name = AVR-PikD/A_NNK`).
4. `primers.csv` — The 16 ordered 2D PCR primers (7 forward including allele-specific `F2OD_F` / `F2OA_F` + 9 reverse; 16 nt, v1 target $T_m = 54.0\,^\circ\text{C}$, local Q5 NN $T_m = 57.4\text{–}58.9\,^\circ\text{C}$).

### 6.2 Step-by-Step Audit Logic (`run_v1_experimental_qc_audit`)
1. **Legacy schema enrichment (`_enrich_v1_oligos`):**
   * Because the v1 prototype CSV did not yet write v2's `ref_start_nt` and `mut_codons` columns, `_enrich_v1_oligos` resolves exact `ref_start_nt` per `(library, frag)` via `gg_nnk.mutate._resolve_fragment_positions` on the WT rows, and infers 1-indexed `mut_codons` by comparing each triplet against the matching WT reference. This ensures `verify_library` and `scan_type_iis_hazards` report exact global codon coordinates (e.g., `K88` rather than fragment-local coordinates).
2. **Order & In Silico Assembly Integrity:**
   * Confirms **2,185 / 2,185** exact sequence identity between `all_oligos_3-libs_idt_no_stop.xlsx` and `all_oligos_3-libs_no_stop.csv`, and **21 / 21** WT fragment equality with `AVR-Pik_fragments.xlsx`.
   * Runs `assemble_sublibrary_insilico` across **all 6 sub-libraries** (`AVR-PikD` L1/L2/L3 and composite `AVR-PikA` L1/L2/L3 using `pJOG417-CEN_stop.gb`): **6/6** reconstruct their exact WT CDS, and **3/3** `AVR-PikD` assemblies match the 7,662 bp `pJOG417-CEN_stop_AVR-PikD.gb` reference plasmid **100% base-for-base** (`circular_sequences_equal`).
   * Confirms **16/16** amplification specificity across all 2,185 oligos.
3. **16-Primer × 5-Rule Orthogonality Decomposition (`audit_primer_matrix_detailed`):**
   * Evaluates each of the 5 individual rules inside `gg_nnk.handles.check_orthogonality` (`self_dimer`, `enzyme_site`, `template_mispriming`, `pairwise_homology`, `pairwise_cross_dimer`) against all 3 allele templates (`AVR-PikD`, `AVR-PikA_L1L3`, `AVR-PikA_L2`) and asserts 100% boolean equivalence with `check_orthogonality` itself.
   * **Result:** **10/16 PASS, 6/16 FAIL** — 3 fail `template_mispriming` (`F1OD_F`, `F2OA_F`, and `L1M0_R` at `CCAGAC` nt 222–227, the `-111 nt` chimera culprit!), and 3 fail `pairwise_homology` (`F2OD_F`, `F5OD_F`, and `L3M0_R`).
4. **Pryor 2020 Overhang Clash Enumeration (`audit_overhang_clashes`):**
   * Enumerates every non-zero off-target ligation pair `(oh_a × oh_b)` across all 4 orientations in the Pryor 2020 BsaI matrix for v1 L1 (`30` off-target counts, `fid = 0.9434`, led by `GATT×GCTT = 21`), L2 (`30` counts, `fid = 0.9580`, led by `TTTC×GGAA = 24`), and L3 (`8` counts, `fid = 0.9883`, led by `TCAG×ATGA = 5`), directly contrasted with `gg-nnk` v2's auto-planner (**`0` clashes, `fid = 1.000` across all 3 sub-libraries**).
5. **Exact 1-NNK vs. 2-NNK BsaI Hazard Breakdown:**
   * Runs `scan_type_iis_hazards` on the enriched v1 oligos: **0 WT internal sites**, **4 single-NNK codons** (`E1: 3.12%`, `A11: 6.25%`, `V64: 3.12%`, and **`K88: 50.0%`**, with automated synonymous-swap suggestions), **0 extra 1-NNK hazards** from `AVR-PikA` F2, and **25 additional 2-NNK-only joint-mutant windows** (`0.39%–3.125%`).

---

## 7. Module 6 — Master Figure & Metrics Orchestrator (`build_figures.py`)

[`paper/analysis/build_figures.py`](analysis/build_figures.py) ties all five analysis modules and `gg_nnk` together into seven publication figures (saved as both 300-DPI PNG and vector PDF) plus `paper/data/processed/summary_metrics.json`:

| Figure | Builder Function | Core Inputs & Computation |
|---|---|---|
| **Fig 1** (`fig1_cost_scaling`) | `build_figure1()` | `technoeconomic.cost_scaling_table` for `idt_uc` & `idt_standard` across `50–350 aa` (full-gene 3× vs. targeted 30% 1× vs. \$120 epPCR; stacked component breakdown + oligo counts). |
| **Fig 2** (`fig2_simulation_titration`) | Inline in `main()` / `main_fig125_only()` | `gg_nnk.simulate_library` on AVR-PikD at `80:10:10`, `70:15:15`, `60:20:20` (ideal) + skewed `65/17.5/17.5` sub-library pooling (demonstrating periodic GG junction dips). |
| **Fig 3** (`fig3_avrpik_nnk_validation`) | Inline in `main()` | `gg_nnk.analyze_amplicon_fastq` on empirical AVR-PikA/D Amplicon-EZ reads (`38,733` extracted CDS reads, multi-allele assignment to `avr-pikd` / `avr-pika_l1_l3` / `avr-pika_l2`) vs. `sim_60` parameterized with empirical per-nt deletion rate `p_del_emp = 1 - (1 - emp_fs)^(1/276)`. |
| **Fig 4** (`fig4_nnk_vs_eppcr_benchmark`) | Inline in `main()` | Side-by-side AA heatmaps, 12-channel nucleotide spectra, and variant fate breakdown for Empirical AVR-Pik NNK-GGA (`38.7k` reads), Empirical Pikh-1 oxo-epPCR (`242.7k` reads), and Simulated GeneMorph II High (`16 mut/kb`, `38.7k` reads). |
| **Fig 5** (`fig5_info_density_technoeconomics`) | `build_figure5()` | Panel A: analytical vs. empirical $N_{\text{eff}} = 2^H$. Panel B: coupon-collector coverage curves ($N = 10^2$ to $10^{10}$, with Amplicon-EZ / MiSeq / NovaSeq markers). Panel C: 2D **Cost per Unit of Information** phase diagram (`compute_cost_per_info_grid`) with 6 literature screening benchmarks + this study's AVR-Pik Y2H + NGS campaign (`\$2,610`). |
| **Fig 6** (`fig6_indel_forensics_v1_to_v2`) | `build_figure6()` | `indel_forensics.run_v1_prototype_forensics` — indel size breakdown vs. Pikh-1, spatial `-1 nt` vs. large-deletion breakpoint tracks, `-111 nt` `L1M0_R` chimera `T227C` / `CTGA:CAGA` proof, v1 vs. v2 overhang & primer upgrade barplots, and empirical `K88` BsaI depletion. |
| **Fig S1** (`figS1_v1_order_qc_audit`) | `build_figureS1()` | `v1_qc_audit.run_v1_experimental_qc_audit` — 16×5 archived v1 primer audit matrix, Pryor 2020 overhang clash profile vs. v2 auto-plan, 2,185-oligo length histogram & order integrity scorecard, and codon-level 1-NNK / 2-NNK BsaI hazard map. |

---

## 8. Audit Notes: Key Modeling Assumptions & Caveats

Keep these explicit assumptions in mind when interpreting or writing up the manuscript figures:

1. **Steady-state information density in Figure 5C (`technoeconomic.py`):**
   * The Cost-per-Unit-of-Information phase diagram compares methods using their intrinsic per-site effective amino acid diversity ($D_1 = L \cdot 2^H$) across a matched downstream screening budget $C_{\text{screen}}$. It does **not** penalize epPCR further for multi-mutant combinatorial dilution ($k \ge 2$, where the advantage grows as $\gamma^k$) nor for 1-nt unreachable double-nt substitutions — making the break-even curve a **conservative** lower bound on NNK-GGA's advantage for deep multi-mutant DMS!
2. **Empirical per-nt deletion parameterization in Figure 3C–D (`build_figures.py:152-153`):**
   * In `main()`, `sim_60` sets `p_del_per_nt = 1 - (1 - emp_fs)**(1/276)` so its overall frameshift fraction matches the empirical v1 library (`20.4%`) when comparing Simulated vs. Observed edit distances and fate fractions. As Figure 6 proves, in the real v1 build only ~5% of that frameshift rate came from oligo synthesis deletions while ~13% came from v1 junction mis-ligations and `L1M0_R` mispriming — so v2 builds are expected to achieve substantially lower total frameshift rates than `sim_60`.
3. **Depth-matched Pikh-1 control (`build_figures.py:129-137`):**
   * Because the empirical Pikh-1 oxo-epPCR Amplicon-EZ dataset has `6.3×` deeper sequencing (`242.7k` reads) than AVR-Pik (`38.7k` reads), `main()` also computes `pikh_qc_matched` capped at `max_reads = 44,930` (yielding ~38.7k extracted CDS reads) and saves both full-depth and depth-matched metrics in `summary_metrics.json` for fair reporting in the text.
4. **Empirical oxo-dNTP projection onto AVR-PikD (`build_figures.py:192-197`):**
   * Because Pikh-1 (78 aa) and AVR-PikD (92 aa) are different coding sequences, `main()` extracts the empirical 12-channel oxo-dNTP spectrum from Pikh-1 (`spectrum_from_nt_matrix`) and simulates it directly on AVR-PikD (`oxo_on_avrpik`) at matched depth so all numerical comparisons in `summary_metrics.json` can also be quoted on the exact same 92-aa sequence.
5. **No study logic leaks into `src/gg_nnk/`:**
   * All FASTA paths, v1 experimental files, GeneMorph II tables, and literature screening cost benchmarks remain strictly under `paper/`. Running `pytest` verifies the reusable `gg_nnk` package independently of `paper/analysis/`.
