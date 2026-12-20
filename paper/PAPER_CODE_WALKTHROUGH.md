# Manuscript Analysis Code Walkthrough (`paper/analysis/`)

This guide walks through the **manuscript-specific benchmarking, modeling, forensic, and figure-building scripts** inside [`paper/analysis/`](analysis/) — the companion to [`CODE_WALKTHROUGH.md`](../CODE_WALKTHROUGH.md), which covers the reusable `gg-nnk` package.

It is written for a biologist with intermediate Python experience who wants to **audit every equation, simulation choice, indel-alignment heuristic, and figure panel** before writing the paper or adapting the analyses to new libraries.

---

## Contents

* [How the Paper Scripts Fit Together](#how-the-paper-scripts-fit-together)
* [Information Density & Sampling Theory (`info_density.py`)](#information-density--sampling-theory-info_densitypy)
* [Error-Prone PCR Library Simulator (`eppcr_models.py`)](#error-prone-pcr-library-simulator-eppcr_modelspy)
* [Build-Cost Scaling & Cost-vs-Information Phase Diagram (`technoeconomic.py`)](#build-cost-scaling--cost-vs-information-phase-diagram-technoeconomicpy)
* [Empirical Indel Forensics & v1-to-v2 Attribution (`indel_forensics.py`)](#empirical-indel-forensics--v1-to-v2-attribution-indel_forensicspy)
* [Retrospective v2 QC Audit of the Archived v1 Order (`v1_qc_audit.py`)](#retrospective-v2-qc-audit-of-the-archived-v1-order-v1_qc_auditpy)
* [Master Figure & Summary Script (`build_figures.py`)](#master-figure--summary-script-build_figurespy)
* [Modeling Assumptions & Caveats to Keep in Mind](#modeling-assumptions--caveats-to-keep-in-mind)

---

## How the Paper Scripts Fit Together

The repository separates the general tool from the paper analyses:
* **`src/gg_nnk/`** is the reusable library and command-line tool (no hardcoded gene names, study costs, or benchmark datasets).
* **`paper/analysis/`** imports from `gg_nnk`, never the reverse. Every figure in `paper/figures/` and every summary table in `paper/data/processed/` is generated reproducibly from raw data by [`paper/analysis/build_figures.py`](analysis/build_figures.py).

```mermaid
flowchart TD
    RAW["paper/data/raw/<br/>AVR-Pik NNK & Pikh-1 oxo-epPCR FASTQ.gz"] --> BF["build_figures.py<br/>Generates all figures & summary metrics"]
    REF["paper/references/<br/>FASTAs, v1_experimental/,<br/>screening_cost_benchmarks.csv"] --> BF
    PKG["src/gg_nnk/<br/>design, mutate, handles, assemble,<br/>validate, simulate, qc, plots"] --> BF

    BF --> ID["info_density.py<br/>Shannon H, N_eff = 2^H,<br/>within-codon probabilities, coverage curves"]
    BF --> EP["eppcr_models.py<br/>Mutazyme II, Taq/Mn2+, oxo-dNTP<br/>library simulator"]
    BF --> TE["technoeconomic.py<br/>IDT cost scaling &<br/>Cost-per-Unit-of-Info phase diagram"]
    BF --> IF["indel_forensics.py<br/>-1 nt / deletion alignment,<br/>-111 nt chimera, K88 BsaI depletion"]
    BF --> V1["v1_qc_audit.py<br/>Archived 2,185-oligo order,<br/>16x5 primer audit, Pryor clashes"]

    ID & EP & TE & IF & V1 --> OUT["paper/figures/ (Figs 1–5 + Figs S1–S2)<br/>paper/data/processed/ (summary_metrics.json + CSVs)"]
```

### Fast Single-Figure Regeneration (`build_figures.py`)
Running `.venv/bin/python paper/analysis/build_figures.py` parses both Amplicon-EZ FASTQ datasets (~287k paired reads total), runs all simulations, regenerates **Main Figures 1–5 + Supplemental Figures S1–S2**, and writes `paper/data/processed/summary_metrics.json`. When tweaking a single figure without re-parsing raw FASTQs, you can use:
* `--fig5-only`: Regenerates Figure 5 and `technoeconomic_highlights` from cached variant tables and `information_density_table.csv`.
* `--figS1-only`: Regenerates Supplemental Figure S1 (indel forensics), `indel_forensics_summary.csv`, and `v1_prototype_forensics`.
* `--figS2-only`: Regenerates Supplemental Figure S2 (v1 order audit), `v1_qc_audit.json`, `v1_primer_audit.csv`, and `v1_experimental_qc_audit`.
* `--fig125-only`: Regenerates Figures 1, 2, and 5 plus cost tables without re-parsing FASTQs.

---

## Information Density & Sampling Theory (`info_density.py`)

[`paper/analysis/info_density.py`](analysis/info_density.py) formalizes **why NNK mutagenesis packs far more amino acid diversity into each mutated residue than error-prone PCR**, using exact codon-table probability calculations (no simulation noise).

### Nucleotide Substitution Spectra
Three 12-channel `(wt_base, mut_base) -> weight` dictionaries capture polymerase mutational bias:
* **`MUTAZYME_II_SPECTRUM`** & **`MUTAZYME_II_INDEL_SHARE = 5.5%`**: Taken directly from the Agilent GeneMorph II Instruction Manual (Cat #200550, Rev D0, Table II), splitting each complementary pair (e.g., `A→G / T→C = 17.5%`) equally between strands.
* **`TAQ_MN_SPECTRUM`** & **`TAQ_MN_INDEL_SHARE = 4.5%`**: Classic $\text{Taq}/\text{Mn}^{2+}$ bias (heavily skewed toward `A→T / T→A` at 40.9% and `A→G / T→C` at 27.6%).
* **`UNIFORM_NT_SPECTRUM`**: Idealized unbiased single-nucleotide substitution (all 12 substitutions equal) — sets the **theoretical ceiling** for any single-nucleotide-hit mutagenesis method under the standard genetic code.
* **`spectrum_from_nt_matrix(nt_matrix)`**: Converts an experimental `4×4` nucleotide substitution count matrix measured by `gg_nnk.qc` (such as our Pikh-1 oxo-dNTP epPCR dataset) into the same 12-channel dictionary.

### Per-Site Shannon Entropy ($H$) & Effective Amino Acid Alphabet ($N_{\text{eff}} = 2^H$)
Simply counting "how many amino acids can be reached" hides extreme skew: if a polymerase can technically reach 10 amino acids at a site, but 90% of mutations hit Alanine and only 1% hit each of the other 9, screening efficiency collapses. **Shannon entropy** and its exponentiated form ($N_{\text{eff}} = 2^H$, also called the Hill number $D_1$) capture **both reachability and evenness** in intuitive units — the equivalent number of equally frequent amino acids:

$$H = -\sum_{a \in \mathcal{A}} p_a \log_2 p_a \quad\text{(bits)}, \qquad N_{\text{eff}} = 2^H \quad\text{(effective amino acids)}$$

* **`degenerate_codon_stats(deg_codon, ref_seq)`**:
  * Lists every concrete triplet encoded by `deg_codon` (32 triplets for `NNK`, 64 for `NNN`) using `IUPAC_BASES` and `CODON_TABLE`.
  * Calculates stop-codon frequency (`1/32 = 3.125%` for `NNK` vs. `3/64 = 4.6875%` for `NNN`) and effective sense alphabet (`NNK`: $18.88$ of 20; `NNN`: $17.85$).
  * When given a real coding sequence (AVR-PikD, 92 codons), averages non-WT reachability, silent-hit rate, and non-WT $N_{\text{eff}}$ across the gene (`NNK`: **19.00/19 reachable**, `nonwt_neff = 17.88` effective non-WT AAs).
* **`single_nt_eppcr_stats(ref_seq, spectrum)`**:
  * For every WT codon in `ref_seq`, checks all **9 single-nucleotide neighbors** (3 positions × 3 alternative bases), weights each by `spectrum[(b_wt, b_mut)]`, separates hits into synonymous, stop, and missense amino acids, and averages across the gene.
  * **Takeaway:** Even an ideally unbiased single-nt polymerase reaches only **~5.7** non-WT amino acids per codon ($N_{\text{eff}} \approx 5.2$); GeneMorph II reaches **~5.7** ($N_{\text{eff}} \approx 4.9$); and empirical oxo-dNTP epPCR drops to **$N_{\text{eff}} \approx 2.9$** because 8-oxo-dGTP/dPTP overwhelmingly cause transitions.
* **`build_information_density_table(ref_seq, empirical_oxo_spectrum)`**:
  * Builds `information_density_table.csv` and calculates the combinatorial gain for clones carrying $k = 1, 2, 3$ simultaneous mutations:
    $$\text{Gain}(k) = \left(\frac{N_{\text{eff, NNK}}}{N_{\text{eff, epPCR}}}\right)^k$$
    At $k = 1$, NNK delivers **~3.6×** the effective AA diversity per site of GeneMorph II; at $k = 2$ (double mutants), **~13×**; at $k = 3$, **~47×**.

### Exact 1-, 2-, and 3-Base Within-Codon Probabilities (`single_mutant_probability_vector`)
At high mutation rates, epPCR can occasionally introduce two nucleotide substitutions in the same codon and access 2-nt-away amino acids. `single_mutant_probability_vector(ref_seq, mode, spectrum, nt_mut_rate=0.007)` accounts for this **exactly** for Figure 5B:
* Scales each base's mutation rate `base_mu[b]` around `nt_mut_rate` (`0.007` = 7 mut/kb for GeneMorph II medium) using the spectrum weights.
* For every WT codon `wt_c` and all 64 possible target codons `c_mut` (excluding WT AA and stops), multiplies the independent 3-base probabilities:
  $$P(c_{\text{wt}} \to c_{\text{mut}}) = \prod_{j=0}^{2} \begin{cases} 1 - \mu_{b_j} & \text{if } c_{\text{mut}, j} = c_{\text{wt}, j} \\ \mu_{b_j} \cdot P(c_{\text{mut}, j} \mid c_{\text{wt}, j}) & \text{if } c_{\text{mut}, j} \neq c_{\text{wt}, j} \end{cases}$$
  This gives exact non-zero probabilities for 1-nt hits ($\sim 10^{-2}$), 2-nt hits ($\sim 10^{-5}$), and 3-nt hits ($\sim 10^{-7}$).
* Sums across synonymous codons for each `(site, aa)` and normalizes across all $19 \times L_{\text{aa}}$ single-AA substitutions.

### Expected Coverage vs. Screening Depth (`expected_unique_variants`)
Given the probability $p_i$ of drawing each of the $M = 19 L_{\text{aa}}$ single-AA substitutions, the exact expected number of unique substitutions observed after sampling $N$ clones is:

$$E[U(N)] = \sum_{i=1}^{M} \left(1 - (1 - p_i)^N\right) = \sum_{i: p_i > 0} -\operatorname{expm1}\!\left(N \cdot \operatorname{log1p}(-p_i)\right)$$

Using `log1p` and `expm1` avoids numerical rounding errors when $p_i$ is tiny ($\sim 10^{-8}$ for 2-nt epPCR substitutions) and $N$ reaches NovaSeq depth ($10^{10}$ reads in Figure 5B).

---

## Error-Prone PCR Library Simulator (`eppcr_models.py`)

[`paper/analysis/eppcr_models.py`](analysis/eppcr_models.py) simulates synthetic epPCR read pools (GeneMorph II Medium at `9 mut/kb`, GeneMorph II High at `16 mut/kb`, and our empirical Pikh-1 oxo-dNTP spectrum projected onto AVR-PikD at `11 mut/kb`) and outputs the **exact same `LibrarySummary` object** as `gg_nnk.simulate` and `gg_nnk.qc`.

How `simulate_eppcr_library` works:
* **Base-specific mutability:** Sums each base's outgoing substitution weights so A/T-biased polymerases mutate A/T positions proportionally more often along `ref_seq`.
* **Poisson mutation counts:** Splits expected mutations per molecule $\lambda_{\text{tot}} = (\text{muts\_per\_kb} / 1000) \cdot L$ into point substitutions $\lambda_{\text{sub}} = \lambda_{\text{tot}}(1 - f_{\text{indel}})$ and indels $\lambda_{\text{indel}} = \lambda_{\text{tot}} f_{\text{indel}}$ (`5.5%` indel share for Mutazyme II).
* **Molecule generation:** For each of `n_reads` clones (e.g., `38,733` matched to AVR-Pik sequencing depth), samples substitution positions without replacement, mutates each base using its conditional spectrum, and introduces a random 1-nt deletion whenever an indel event occurs (matching Mutazyme II's dominant 4.8% deletion vs. 0.7% insertion bias).
* **Shared metrics:** Feeds the resulting sequence counts directly into `gg_nnk.simulate.summarize_variant_counts`, guaranteeing direct apples-to-apples comparisons in Figures 4 and 5.

---

## Build-Cost Scaling & Cost-vs-Information Phase Diagram (`technoeconomic.py`)

[`paper/analysis/technoeconomic.py`](analysis/technoeconomic.py) answers a practical question for protein engineers: **"When is paying more upfront for a single-pool NNK-GGA library worth it compared to a \$120 epPCR kit?"**

### Upfront Build-Cost Scaling (`estimate_nnk_build_cost` & `cost_scaling_table`)
To sweep smoothly across protein lengths (`50–350 aa`) in Figures 1 and 5C, `estimate_nnk_build_cost` calculates the exact oligo count analytically:
* Sets fragment count `n_frags = max(2, round((3 * length_aa) / 48))` and mean oligo length `2 * (20 + 6 + 1 + 4) + (3 * length_aa / n_frags)`.
* Splits `total_mut = round(length_aa * mutable_fraction)` mutable codons as evenly as possible across `n_frags` using integer division (`q, rem = divmod(total_mut, n_frags)`), counting $1 + m + \binom{m}{2}$ oligos per fragment (WT + 1-mut + 2-mut).
* Multiplies by `n_sublibraries` (`3` for full-gene staggered scans; `1` for targeted conserved-junction designs at `mutable_fraction = 0.30`).
* Prices the single oPool with `gg_nnk.assemble.calculate_idt_opool_cost` (Academic `idt_uc` or Standard `idt_standard`), adds `n_frags + 3 * n_sublibraries` 2D primers, and adds `\$75` per sub-library for Golden Gate reagents.

### Cost per Unit of Effective Diversity Phase Diagram (`compute_cost_per_info_grid`)
Figure 5C compares methods by **Cost per Unit of Effective Amino Acid Diversity (CPI)** — total campaign cost divided by effective amino acid diversity explored ($D_1 = L \cdot N_{\text{eff}} = L \cdot 2^H$):

$$\text{CPI}(m, L, C_{\text{screen}}) = \frac{C_{\text{build}}(m, L) + C_{\text{screen}}}{I(m, L)}$$

where:
* $C_{\text{build}}(m, L)$ is upfront library construction cost (`estimate_nnk_build_cost` for NNK-GGA; `\$120` for GeneMorph II epPCR).
* $C_{\text{screen}}$ is the **total downstream screening campaign spend** (media, reagents, cell sorting or plates, plasmid preps, barcoding PCR, and NGS sequencing — held equal across methods when asking what a given screening budget buys).
* $\gamma = I_{\text{NNK}} / I_{\text{epPCR}} = N_{\text{eff, NNK}} / N_{\text{eff, epPCR}} > 1$ is the information-density ratio (**$\gamma = 3.62\times$** vs. GeneMorph II and **$6.14\times$** vs. oxo-dNTP epPCR on AVR-Pik).

Setting $\text{CPI}_{\text{NNK}} = \text{CPI}_{\text{epPCR}}$ yields the **exact break-even downstream screening spend** (the solid and dashed curves in Figure 5C):

$$C_{\text{screen}}^*(L) = \max\!\left(0,\; \frac{C_{\text{NNK}}(L) - \gamma\, C_{\text{epPCR}}}{\gamma - 1}\right)$$

And the background shading shows the **effective AA diversity per total dollar advantage** of NNK-GGA over epPCR at each $(L, C_{\text{screen}})$ point:

$$\frac{\text{CPI}_{\text{epPCR}}}{\text{CPI}_{\text{NNK}}} = \gamma \cdot \frac{C_{\text{epPCR}} + C_{\text{screen}}}{C_{\text{NNK}}(L) + C_{\text{screen}}}$$

> **Biological intuition:** Both libraries enter the same downstream assay budget $C_{\text{screen}}$, so you do not need to assume a single fixed clone count. Whenever a screening campaign costs more than $C_{\text{screen}}^*(L)$ (e.g., **\$550** academic / **\$940** list for a 92-aa protein like AVR-Pik; **\$1,300** academic / **\$2,360** list for a 201-aa protein like SARS-CoV-2 RBD), single-pool NNK-GGA delivers **more effective amino acid diversity per total dollar** than epPCR. Only very cheap bulk screens (under ~\$500 on long genes) stay in the epPCR-favored corner. Every horizontal benchmark line in Figure 5C is documented with primary citations and itemized cost breakdowns in [`paper/references/screening_cost_benchmarks.md`](references/screening_cost_benchmarks.md) and [`screening_cost_benchmarks.csv`](references/screening_cost_benchmarks.csv).

*(Helper functions `required_clones_for_coverage` and `compute_technoeconomic_grid` from an earlier fixed-coverage calculation remain in the file; Figure 5C uses `compute_cost_per_info_grid`.)*

---

## Empirical Indel Forensics & v1-to-v2 Attribution (`indel_forensics.py`)

[`paper/analysis/indel_forensics.py`](analysis/indel_forensics.py) traces **where every frameshift and deletion in the empirical AVR-PikA/D NNK library came from**, showing how specific wet-lab defects in the prototype v1 build directly motivated the safeguards built into `gg-nnk` v2 (**Supplemental Figure S1**).

### Fast Single-Deletion & Gap Locators (`_locate_single_del`, `_find_best_single_gap`)
Because almost every oligo synthesis deletion (`-1 nt`) or Golden Gate fragment-skipping deletion (`-k nt`) is a single contiguous gap of length `gap = len(ref) - len(read)`, we do not need a slow full alignment algorithm for ~8,000 indel reads:
* Converts the read (length $k$) and each WT reference (length $L = 276$) into NumPy byte arrays.
* Computes cumulative mismatches from the left (`pref[i]`: mismatches between `read[:i]` and `ref[:i]`) and from the right (`suff[i]`: mismatches between `read[i:]` and `ref[i + gap:]`).
* Sums `pref + suff` to test **every possible deletion breakpoint simultaneously** and picks the minimum-mismatch position (skipping complex reads with `> 15` mismatches so breakpoint profiles stay clean).
* For `-1 nt` deletions (`_locate_single_del`), also checks if multiple adjacent positions tie (`best_ambig > 1`), which identifies deletions inside homopolymer runs (e.g., `AAAA`).

### Four Forensic Findings (`run_v1_prototype_forensics`)
* **Indel size breakdown vs. Pikh-1 epPCR baseline:**
  Splits AVR-Pik frameshift reads (`20.4%` of 38,733 reads) into four classes:
  * Small indels (`±1–3 bp`, oligo synthesis + PCR): **6.9% of all reads** (vs. 2.2% in Pikh-1 oxo-epPCR — leaving ~4.7% from oligo synthesis across 6 tiled ~96 nt oligos).
  * Medium deletions (`-4 to -30 nt`): **5.9% of all reads** — **82.0%** overlap one of the 15 internal 4-nt Golden Gate junctions (`±2 nt`).
  * Large deletions (`≤ -31 nt`): **7.1% of all reads** — **81.0%** have **both** breakpoints within `±3 nt` of a Golden Gate or vector junction (`96.2%` have at least one endpoint at a junction).
  * Insertions (`≥ +4 nt`): **0.5% of all reads**.
  * **Spatial contrast:** `-1 nt` synthesis deletions are spread evenly across the 276-nt CDS and actually **depleted (`0.66×`)** inside 4-nt overhangs (because a `-1 nt` deletion in an overhang prevents T4 ligation), whereas large deletions spike **exclusively at Golden Gate junctions**.
* **Molecular proof of the `-111 nt` `L1M0_R` mispriming chimera (`1,221` reads = `3.15%` of all reads):**
  * At the chimera junction (`s[91:95]`), **51.4% carry `CTGA`** (L2 F5 overhang) and **48.6% carry `CAGA`** (L1 F2 overhang) — the ~50:50 signature of *E. coli* replication resolving a single-base heteroduplex (`CAGA`/`TCAG` mismatch ligation).
  * At base `227` (shifted to position `116` in the `-111 nt` chimera), the `T227C` substitution encoded by the 7th base from the 3' end of reverse primer `AVR-Pik_NNK_L1M0_R` (`rc = GTCTGGC...` vs. WT `GTCTGGT...`) appears in **19.2%** of `-111 nt` chimeras vs. only **0.08%** of full-length reads — a **~236× enrichment** proving `L1M0_R` misprimed internally on L2 F5.
* **Top 5 mis-ligation species vs. Pryor 2020 matrix:**
  Looks up `mat.loc[oh_a, rev_comp(oh_b)]` on the bundled Pryor 2020 BsaI table for `-111 nt` (`CAGA×CTGA`), `-182 nt` (`GAGA→GATT`), `-171 nt` (`AATG→ATGA`), `-208 nt` (`AATG→nt 208`), and `-48 nt` (`GATT→GCTT`, Pryor off-target count = 9, the #1 predicted clash in manual L1).
* **Codon 88 NNK-induced BsaI depletion:**
  Tests all 32 NNK codons at codon 88 (`K88`), identifies the 4 amino acids that strictly create `GGTCTC` or `GAGACC` with WT flanking bases (`K88E`, `K88M`, `K88Q`, `K88W`), and compares their sequencing counts to the median of the other 15 substitutions at site 88 (`63` reads): all 4 are depleted **2–5×** (`0.22×`–`0.54×`, mean `0.39×`).

---

## Retrospective v2 QC Audit of the Archived v1 Order (`v1_qc_audit.py`)

[`paper/analysis/v1_qc_audit.py`](analysis/v1_qc_audit.py) documents and audits all **four actual files ordered to build the experimental v1 AVR-PikA/D library** (archived in [`paper/references/v1_experimental/`](references/v1_experimental/)), passing them through **`gg-nnk` v2's full pre-order QC checks** to produce **Supplemental Figure S2**, `paper/data/processed/v1_qc_audit.json`, and `paper/data/processed/v1_primer_audit.csv`.

### Archived Experimental v1 Files (`paper/references/v1_experimental/`)
* `AVR-Pik_fragments.xlsx` — 21 rows (18 `AVR-PikD` fragments across L1/L2/L3 + 3 `AVR-PikA` F2 fragments).
* `all_oligos_3-libs_no_stop.csv` — All **2,185** ordered oligos (`1,880` AVR-PikD + `305` AVR-PikA F2; 79–116 nt, median 96 nt, `216,348` total bases).
* `all_oligos_3-libs_idt_no_stop.xlsx` — Exact 2,185-row IDT oPool upload sheet (`Pool name = AVR-PikD/A_NNK`).
* `primers.csv` — All 16 ordered 2D PCR primers (7 forward including allele-specific `F2OD_F` / `F2OA_F` + 9 reverse; 16 nt, v1 target $T_m = 54.0\,^\circ\text{C}$, local Q5 NN $T_m = 57.4\text{–}58.9\,^\circ\text{C}$).

### What `run_v1_experimental_qc_audit` Checks
* **Adding global codon coordinates (`_enrich_v1_oligos`):** Because the prototype v1 CSV lacked v2's `ref_start_nt` and `mut_codons` columns, `_enrich_v1_oligos` maps each fragment's exact position in the WT coding sequence (`_resolve_fragment_positions`) and records 1-indexed mutated codons so `verify_library` and `scan_type_iis_hazards` report true global residue numbers (e.g., `K88`).
* **Order & in silico assembly checks:**
  * Confirms **2,185 / 2,185** exact sequence identity between `all_oligos_3-libs_idt_no_stop.xlsx` and `all_oligos_3-libs_no_stop.csv`, and **21 / 21** WT fragment matches with `AVR-Pik_fragments.xlsx`.
  * Runs `assemble_sublibrary_insilico` across **all 6 sub-libraries** (`AVR-PikD` L1/L2/L3 and composite `AVR-PikA` L1/L2/L3 with `pJOG417-CEN_stop.gb`): **6/6** match their exact WT CDS, and **3/3** `AVR-PikD` plasmids match the 7,662 bp `pJOG417-CEN_stop_AVR-PikD.gb` reference plasmid **100% base-for-base**.
  * Confirms **16/16** amplification specificity across all 2,185 oligos.
* **16-primer × 5-rule orthogonality audit (`audit_primer_matrix_detailed`):**
  * Breaks `gg_nnk.handles.check_orthogonality` into its 5 individual rules (`self_dimer`, `enzyme_site`, `template_mispriming`, `pairwise_homology`, `pairwise_cross_dimer`) against all 3 allele templates (`AVR-PikD`, `AVR-PikA_L1L3`, `AVR-PikA_L2`) and verifies that combining the 5 rules matches `check_orthogonality` on every primer.
  * **Result:** **10/16 PASS, 6/16 FAIL** — 3 fail `template_mispriming` (`F1OD_F`, `F2OA_F`, and `L1M0_R` at `CCAGAC` nt 222–227, the `-111 nt` chimera culprit) and 3 fail `pairwise_homology` (`F2OD_F`, `F5OD_F`, `L3M0_R`).
* **Pryor 2020 overhang clash audit (`audit_overhang_clashes`):**
  * Lists every off-target overhang ligation pair across all 4 orientations for v1 L1 (`30` off-target counts, `fid = 0.9434`, led by `GATT×GCTT = 21`), L2 (`30` counts, `fid = 0.9580`, led by `TTTC×GGAA = 24`), and L3 (`8` counts, `fid = 0.9883`, led by `TCAG×ATGA = 5`), compared directly against `gg-nnk` v2's auto-planner (**`0` clashes, `fid = 1.000` across all 3 sub-libraries**).
* **1-NNK vs. 2-NNK BsaI hazard scan:**
  * Runs `scan_type_iis_hazards` on the enriched v1 oligos: **0 WT internal sites**, **4 single-NNK codons** (`E1: 3.12%`, `A11: 6.25%`, `V64: 3.12%`, and **`K88: 50.0%`**, each with silent-swap suggestions), **0 extra 1-NNK hazards** from `AVR-PikA` F2, and **25 additional 2-NNK joint-mutant windows** (`0.39%–3.125%`).

---

## Master Figure & Summary Script (`build_figures.py`)

[`paper/analysis/build_figures.py`](analysis/build_figures.py) combines all five analysis modules and `gg_nnk` to produce 5 main figures and 2 supplemental figures (300-DPI PNG + vector PDF) plus `paper/data/processed/summary_metrics.json`:

| Figure | Builder Function | Inputs & Key Calculations |
|---|---|---|
| **Fig 1** (`fig1_cost_scaling`) | `build_figure1()` | `technoeconomic.cost_scaling_table` for `idt_uc` & `idt_standard` across `50–350 aa` (full-gene 3× vs. targeted 30% 1× vs. \$120 epPCR; stacked cost components + oligo counts). |
| **Fig 2** (`fig2_simulation_titration`) | Inside `main()` / `main_fig125_only()` | `gg_nnk.simulate_library` on AVR-PikD at `80:10:10`, `70:15:15`, `60:20:20` (ideal) + skewed `65/17.5/17.5` sub-library pooling (showing periodic GG junction dips). |
| **Fig 3** (`fig3_avrpik_nnk_validation`) | Inside `main()` | `gg_nnk.analyze_amplicon_fastq` on empirical AVR-PikA/D Amplicon-EZ reads (`38,733` extracted CDS reads, multi-allele matching to `avr-pikd` / `avr-pika_l1_l3` / `avr-pika_l2`) vs. `sim_60` using empirical deletion rate `p_del_emp = 1 - (1 - emp_fs)^(1/276)`. |
| **Fig 4** (`fig4_nnk_vs_eppcr_benchmark`) | Inside `main()` | Side-by-side AA heatmaps, 12-channel nucleotide spectra, and variant fate breakdown for Empirical AVR-Pik NNK-GGA (`38.7k` reads), Empirical Pikh-1 oxo-epPCR (`242.7k` reads), and Simulated GeneMorph II High (`16 mut/kb`, `38.7k` reads). |
| **Fig 5** (`fig5_info_density_technoeconomics`) | `build_figure5()` | Panel A: analytical vs. empirical $N_{\text{eff}} = 2^H$. Panel B: sampling coverage curves ($N = 10^2$ to $10^{10}$, with Amplicon-EZ / MiSeq / NovaSeq markers). Panel C: 2D **Cost per Unit of Information** phase diagram (`compute_cost_per_info_grid`) with 6 literature screening benchmarks + this study's AVR-Pik Y2H + NGS campaign (`\$2,610`). |
| **Fig S1** (`figS1_indel_forensics_v1_to_v2`) | `build_figureS1()` | `indel_forensics.run_v1_prototype_forensics` — indel size breakdown vs. Pikh-1, spatial `-1 nt` vs. large-deletion breakpoint tracks, `-111 nt` `L1M0_R` chimera `T227C` / `CTGA:CAGA` proof, v1 vs. v2 overhang & primer upgrades, and empirical `K88` BsaI depletion. |
| **Fig S2** (`figS2_v1_order_qc_audit`) | `build_figureS2()` | `v1_qc_audit.run_v1_experimental_qc_audit` — 16×5 archived v1 primer audit matrix, Pryor 2020 overhang clash profile vs. v2 auto-plan, 2,185-oligo length histogram & order integrity scorecard, and codon-level 1-NNK / 2-NNK BsaI hazard map. |

---

## Modeling Assumptions & Caveats to Keep in Mind

* **Conservative diversity ratio in Figure 5C (`technoeconomic.py`):**
  The Cost-per-Unit-of-Information phase diagram compares methods using per-site effective amino acid diversity ($D_1 = L \cdot 2^H$) at equal downstream screening spend $C_{\text{screen}}$. It does **not** add an extra penalty to epPCR for multi-mutant combinatorial dilution ($k \ge 2$, where NNK's diversity advantage grows as $\gamma^k$) — making the break-even curve a conservative lower bound on NNK-GGA's advantage for multi-mutant DMS.
* **Deletion rate parameterization in Figure 3C–D (`build_figures.py`):**
  In `main()`, `sim_60` sets `p_del_per_nt = 1 - (1 - emp_fs)**(1/276)` so its overall frameshift fraction matches the empirical v1 library (`20.4%`) when comparing Simulated vs. Observed edit distances and fate fractions. As Supplemental Figure S1 shows, in the actual v1 build only ~5% of that frameshift rate came from oligo synthesis deletions while ~13% came from v1 junction mis-ligations and `L1M0_R` mispriming — so v2 builds should achieve much lower total frameshift rates than `sim_60`.
* **Depth-matched Pikh-1 control (`build_figures.py`):**
  Because the empirical Pikh-1 oxo-epPCR dataset has `6.3×` deeper sequencing (`242.7k` reads) than AVR-Pik (`38.7k` reads), `main()` also computes `pikh_qc_matched` capped at `max_reads = 44,930` (~38.7k extracted CDS reads) and saves both full-depth and depth-matched metrics in `summary_metrics.json`.
* **Empirical oxo-dNTP projection onto AVR-PikD (`build_figures.py`):**
  Because Pikh-1 (78 aa) and AVR-PikD (92 aa) are different proteins, `main()` extracts the empirical 12-channel oxo-dNTP spectrum from Pikh-1 and simulates it directly on AVR-PikD (`oxo_on_avrpik`) at matched depth so all numerical comparisons can also be reported on the exact same 92-aa sequence.
* **Clean separation from `src/gg_nnk/`:**
  All study FASTA paths, archived v1 files, GeneMorph II tables, and literature screening cost benchmarks live solely inside `paper/`. Running `pytest` tests the reusable `gg_nnk` package independently of `paper/analysis/`.
