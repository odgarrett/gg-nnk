# Manuscript Analysis Split-Screen Code Walkthrough (`paper/analysis/`)

This guide is designed to be read **side-by-side with the Python scripts in `paper/analysis/` open in your editor** — the companion to [`CODE_WALKTHROUGH.md`](../CODE_WALKTHROUGH.md), which walks through the reusable `src/gg_nnk/` package.

Every module, helper function, equation, NumPy trick, and figure builder is covered with exact line numbers and plain-language explanations of how each biological or economic question was turned into working Python code.

---

## How the Six Analysis Files Connect

`paper/analysis/` imports from the reusable `gg_nnk` package (never the reverse) and splits the manuscript analyses into five focused calculation files plus one master figure-generation script:

```mermaid
flowchart TD
    PKG["src/gg_nnk/<br/>design, mutate, handles, assemble,<br/>validate, simulate, qc, plots"] --> BF["build_figures.py<br/>Generates Figs 1–5, Figs S1–S2 & summary_metrics.json"]
    RAW["paper/data/raw/<br/>AVR-Pik NNK & Pikh-1 oxo-epPCR FASTQs"] --> BF
    REF["paper/references/<br/>FASTAs, v1_experimental/,<br/>screening_cost_benchmarks.csv"] --> BF

    ID["info_density.py<br/>Shannon H, N_eff, 1/2/3-nt codon model, coverage"] --> EP["eppcr_models.py<br/>Mutazyme II & oxo-dNTP simulator"]
    ID --> TE["technoeconomic.py<br/>Cost scaling & Cost-vs-Info phase diagram"]
    ID & EP & TE --> BF
    IF["indel_forensics.py<br/>Breakpoint aligner, -111 nt chimera, K88 BsaI"] --> BF
    V1["v1_qc_audit.py<br/>Retrospective v2 QC audit of archived v1 order"] --> BF
```

Read the sections below in dependency order with the matching file open beside this document.

---

## Information Density & Sampling Theory: `paper/analysis/info_density.py`

Open [`paper/analysis/info_density.py`](analysis/info_density.py). This module computes exact analytical numbers (zero random-sampling noise) showing *why* NNK mutagenesis packs far more amino acid diversity into each mutated residue than error-prone PCR.

### Mutational Spectra and Shannon Entropy Helper (Lines 14–46)

**Lines 14–38 — Published polymerase substitution spectra (`MUTAZYME_II_SPECTRUM`, `TAQ_MN_SPECTRUM`, `UNIFORM_NT_SPECTRUM`):**
* Polymerase manuals (such as Agilent GeneMorph II, Cat #200550, Table II) report complementary mutation pairs combined (e.g., `A→G / T→C = 17.5%`) because PCR copies both DNA strands equally. Dividing each published pair weight by `2` splits the probability symmetrically between `("A", "G")` and `("T", "C")` so every one of the 12 directed single-base substitutions has an explicit entry.
* `MUTAZYME_II_INDEL_SHARE = (0.7 + 4.8) / 100.0` (line 24) captures the published `5.5%` indel share (`0.7%` insertions + `4.8%` deletions) for `eppcr_models.py`.
* `UNIFORM_NT_SPECTRUM` (lines 36–38) sets all 12 substitutions equal to `1.0`, giving the absolute theoretical ceiling of any single-nucleotide-hit method under the standard genetic code.

**Lines 41–45 — `_shannon_bits`:**
Takes any `{amino_acid: weight}` mapping, sums positive weights into `tot`, and returns $-\sum (v/\text{tot}) \log_2(v/\text{tot})$ (skipping `v <= 0` so `log2(0)` never triggers an error).

### Exact Per-Site Diversity for Degenerate Codons vs. Single-nt epPCR (Lines 48–159)

**Lines 48–94 — `degenerate_codon_stats`:**
* **Lines 50–57:** Expands every concrete 3-base codon encoded by `deg_codon` using a triple list comprehension over `IUPAC_BASES` (`32` triplets for `NNK`, `64` for `NNN`), tallies amino acids via `Counter(CODON_TABLE[c] ...)`, calculates `stop_frac = aa_counts["*"] / n_tot` (`1/32 = 3.125%` for `NNK`), strips `"*"` to get `sense_counts`, and computes `H_sense` and `neff_sense = 2.0 ** H_sense`.
* **Lines 60–81 (when a real gene `ref_seq` is supplied):** Why does `ref_seq` matter even for NNK? Because each WT residue in a real protein removes *that* amino acid from the 20 sense amino acids (turning it into a synonymous WT hit instead of a new missense substitution!). Looping over every codon of `ref_seq` (lines 63–68) measures the exact average synonymous rate (`syn_rates`), average reachable non-WT amino acids (`reach`, which is `19.0` for every site under NNK), and average non-WT entropy (`mean_H_nonwt`), then exponentiates `2.0 ** mean_H_nonwt` (`nonwt_neff = 17.88` on AVR-PikD). Line 80 also computes `skew_max_min` (the ratio between the most frequent amino acid — Leucine/Arginine/Serine at 3 codons — and the rarest — 1 codon — which is `3.0` for NNK vs. `6.0` for NNN).

**Lines 97–147 — `single_nt_eppcr_stats`:**
Models what happens when a single nucleotide mutation hits a WT codon in `ref_seq`:
* **Lines 107–133:** For each WT codon, loops over the 3 base positions (`pos in range(3)`) and the 3 alternative bases (`b_mut != b_wt`) — all 9 single-nucleotide neighbors. Looks up the polymerase spectrum weight `w = spectrum[(b_wt, b_mut)]`, translates the mutant codon `codon[:pos] + b_mut + codon[pos + 1:]`, and routes `w` into `syn_w`, `stop_w`, or `aa_w[mut_aa]`.
* At the end of each codon, divides `syn_w / tot_w` and `stop_w / tot_w`, records how many distinct non-WT amino acids are reachable (`len(aa_w)`, typically 5–6 out of 19), and computes `_shannon_bits(aa_w)`.
* **Lines 135–147:** Averages across all codons in `ref_seq` and sets `skew_max_min = float("inf")` because ~13 of the 19 non-WT amino acids have probability `0` under a single-nt hit!

**Lines 150–158 — `spectrum_from_nt_matrix`:**
Converts the `4×4` nucleotide substitution DataFrame measured empirically by `gg_nnk.qc` (from our Pikh-1 oxo-epPCR FASTQs) into the exact same normalized 12-channel dictionary format so empirical oxo-dNTP bias can be plugged directly into every analytical formula.

### Exact 1-, 2-, and 3-nt Within-Codon Probabilities & Sampling Coverage (Lines 161–282)

**Lines 161–238 — `single_mutant_probability_vector`:**
Builds the exact length-$19 L_{\text{aa}}$ probability vector $\mathbf{p}$ over every possible single-amino-acid substitution for Figure 5B's coverage-vs-depth curves:
* **Lines 179–192 (`IDEAL`, `NNK`, `NNN`, `NNS`):** For `IDEAL`, every substitution gets uniform probability `1 / (19 * n_aa)`. For `NNK`/`NNN`, every residue position gets weight `1 / n_aa`, split across the 19 non-WT sense amino acids in proportion to their codon count inside `NNK`/`NNN`.
* **Lines 194–238 (`epPCR` — exact 1-, 2-, and 3-nt within-codon transitions):**
  Why not use only 1-nt hits here? Because at sequencing depths of $10^7\text{–}10^{10}$ reads (MiSeq/NovaSeq), rare double-nucleotide hits inside the same codon *do* appear and eventually lift epPCR above the ~32% single-nt ceiling!
  * Lines 197–208 convert the 12-channel `spectrum` into (a) each base's relative mutability `base_rel_rate[b_wt]`, (b) conditional mutation targets `cond[b_wt][b_m]` summing to 1.0, and (c) per-base mutation rate `base_mu[b]` scaled around `nt_mut_rate` (capped at `0.25` to stay a valid probability).
  * Lines 212–227 loop over every WT codon `wt_c` and **all 64 target codons** `c_mut` in `CODON_TABLE` (skipping WT AA and stops). For each `(wt_c, c_mut)` pair, multiplies across the 3 codon positions: if `bw == bm`, multiply by `1 - mu_b` (no hit at this base); if `bw != bm`, multiply by `mu_b * cond[bw][bm]` (exact hit to `bm`). Summing `aa_p[aa_mut] += p_c` automatically pools synonymous target codons and handles 1-nt ($\sim \mu$), 2-nt ($\sim \mu^2$), and 3-nt ($\sim \mu^3$) transitions with zero approximations!
  * Lines 230–238 normalize all $19 L_{\text{aa}}$ entries to sum to `1.0`.

**Lines 241–246 — `expected_unique_variants`:**
Evaluates the exact coupon-collector formula $E[U(N)] = \sum_{i} (1 - (1 - p_i)^N)$ across an entire vector of clone counts `n_draws` (`220` log-spaced points from $10^2$ to $10^{10}$) in one NumPy matrix operation:
* Reshapes `p` to a column `(M, 1)` and `n` to a row `(1, K)` so `n * np.log1p(-p)` broadcasts into an `(M, K)` matrix.
* **Why `-np.expm1(n * np.log1p(-p))` instead of `1 - (1 - p)**n`?** For 2-nt epPCR substitutions where $p_i \approx 10^{-8}$ or 3-nt substitutions where $p_i \approx 10^{-11}$, standard floating-point subtraction `1.0 - p` loses precision or rounds to `1.0` completely! `np.log1p(-p)` accurately computes $\ln(1 - p)$ even for tiny $p$, and `-np.expm1(x)` accurately computes $1 - e^x$, keeping the curves exact all the way to $N = 10^{10}$!

**Lines 249–281 — `build_information_density_table`:**
Assembles the comparison DataFrame (`information_density_table.csv`) across Ideal, NNK, NNN, unbiased single-nt epPCR, GeneMorph II, Taq/Mn²⁺, and (when provided) empirical oxo-dNTP epPCR. Lines 277–280 compute NNK's effective diversity multiplier raised to the $k$-th power for $k = 1, 2, 3$ simultaneous mutations (`nnk_gain_k1`, `k2`, `k3`).

---

## Error-Prone PCR Library Simulator: `paper/analysis/eppcr_models.py`

Open [`paper/analysis/eppcr_models.py`](analysis/eppcr_models.py). Only 82 lines long because it reuses `gg_nnk.simulate.summarize_variant_counts` for all downstream metrics!

**Lines 19–82 — `simulate_eppcr_library`:**
* **Lines 40–52 — Per-site mutability along `ref_seq`:** For each base `b in ["A", "C", "G", "T"]`, sums its 3 outgoing spectrum weights into `base_weights[b]` and normalizes those 3 weights into conditional target probabilities `cond_probs[b]`. Then maps every position along `seq` to `base_weights[ch]` and normalizes into `site_p` (line 52). Why? If a polymerase mutates A/T twice as often as G/C (like Taq/Mn²⁺ or oxo-dNTP), sampling mutation positions with `p=site_p` faithfully concentrates mutations on A/T positions of the actual gene!
* **Lines 54–60 — Poisson mutation & indel draws:** Converts `muts_per_kb` into total expected events per molecule `lam_total = (muts_per_kb / 1000.0) * L`, splits into `lam_sub = lam_total * (1 - indel_share)` and `lam_indel = lam_total * indel_share`, and draws the entire batch of `n_reads` substitution counts and indel counts in two vectorized `rng.poisson` calls.
* **Lines 62–80 — Mutating each molecule:** For each read, copies `seq` into `chars = list(seq)`, draws `k_eff = min(k_sub, L)` unique positions (`replace=False, p=site_p`), replaces each base using `cond_probs[chars[pos]]`, and if `k_ind > 0` deletes one random base (modeling Mutazyme II's dominant 1-nt deletion bias). Tallies identical sequences in `counts`.
* **Line 82:** Hands `counts` straight to `summarize_variant_counts(counts, seq, name=name)` so the returned `LibrarySummary` plugs directly into `plot_mutation_heatmap`, `plot_nt_spectrum`, and `plot_variant_fate_breakdown` in Figure 4!

---

## Build-Cost Scaling & Technoeconomic Phase Diagram: `paper/analysis/technoeconomic.py`

Open [`paper/analysis/technoeconomic.py`](analysis/technoeconomic.py).

### Analytical Upfront Build-Cost Scaling (Lines 19–107)

**Lines 19–78 — `estimate_nnk_build_cost`:**
Calculates the upfront build cost (USD) for any protein length `length_aa`, `mutable_fraction` (`1.0` full-gene vs. `0.30` targeted LRR), and `n_sublibraries` (`3` vs. `1`) without needing a concrete DNA sequence:
* **Lines 35–37:** Computes `n_frags = max(2, round((3 * length_aa) / frag_len_nt))` and mean full oligo length `2 * (handle_len + 6 + 1 + 4) + (length_nt / n_frags)` (20-nt handle + 6-nt BsaI + 1-nt spacer + 4-nt overhang on both sides + inner fragment).
* **Lines 39–46 — Exact `divmod` oligo counting:** Why `divmod(total_mut, n_frags)` instead of `(total_mut / n_frags)`? Because combinatorial double mutants $\binom{m}{2} = m(m-1)/2$ require integer counts per fragment! `q, rem = divmod(total_mut, n_frags)` puts `q + 1` mutable codons on `rem` fragments and `q` mutable codons on the remaining `n_frags - rem` fragments, giving exact WT (`n_frags`), 1-mut (`total_mut`), and 2-mut (`rem * comb(q + 1, 2) + (n_frags - rem) * comb(q, 2)`) counts. Multiplying by `n_sublibraries` and `oligo_len` yields `total_bases`.
* **Lines 48–64:** Prices `total_bases` via `calculate_idt_opool_cost(total_bases, sched)` (or separately per mutation tier when `separated_pools=True`), adds `n_primers = n_frags + n_sublibraries * 3` 2D primers at `sched.primer_usd_per_base`, and adds `gg_reagents_usd * n_sublibraries` (`\$75` per Golden Gate assembly).

**Lines 81–107 — `cost_scaling_table`:**
Evaluates `estimate_nnk_build_cost` across 9 representative protein lengths (`50, 78, 92, 120, 150, 201, 250, 300, 350` aa — including Pikh-1 at 78, AVR-Pik at 92, and SARS-CoV-2 RBD at 201) for both full-gene 3× stagger and targeted 30%-site 1× mode, generating `cost_scaling_idt_uc.csv` and `cost_scaling_idt_standard.csv` for Figure 1.

### Cost-per-Unit-of-Information 2D Phase Diagram (Lines 204–282)

*(Lines 110–201 retain `required_clones_for_coverage` and `compute_technoeconomic_grid` from an earlier fixed-coverage formulation; Figure 5C uses `compute_cost_per_info_grid` on lines 204–280.)*

**Lines 204–280 — `compute_cost_per_info_grid`:**
Translates the economic question *"For a protein of length $L$ and a total downstream screening campaign spend $C_{\text{screen}}$, which library gives more effective amino acid diversity per total dollar spent?"* into an exact closed-form phase diagram:
* **Lines 233–235:** Computes the information-density ratios `gamma_d1 = neff_nnk / neff_eppcr` (effective AA diversity ratio, `16.25 / 5.21` or empirical ratio vs. GeneMorph II), `gamma_bits = h_nnk_bits / h_eppcr_bits` (raw bits ratio), and optional `gamma_d1_oxo = neff_nnk / neff_oxo`.
* **Lines 237–247:** Evaluates upfront build cost `build_single[i]` (3× full-gene) and `build_targeted[i]` (1× 30%-site) across every length in `lengths_aa` (`50..320` aa).
* **Lines 249–255 — Analytical break-even curve (`_breakeven`):**
  Setting $\frac{C_{\text{NNK}}(L) + C_{\text{screen}}}{I_{\text{NNK}}} = \frac{C_{\text{epPCR}} + C_{\text{screen}}}{I_{\text{epPCR}}}$ and dividing by $I_{\text{epPCR}}$ gives $C_{\text{NNK}}(L) + C_{\text{screen}} = \gamma (C_{\text{epPCR}} + C_{\text{screen}})$, which solves cleanly in one line of algebra for:
  $$C_{\text{screen}}^*(L) = \max\!\left(0,\; \frac{C_{\text{NNK}}(L) - \gamma C_{\text{epPCR}}}{\gamma - 1}\right)$$
  Wrapping in `np.maximum(0.0, ...)` handles the case where $C_{\text{NNK}}(L) \le \gamma C_{\text{epPCR}}$ (meaning NNK-GGA wins at *any* positive screening spend!).
* **Lines 259–263 — 2D advantage surface:** For every budget `c_scr` (80 log-spaced rows from ~\$140 to ~\$140k) and length `L` (55 columns), computes `cpi_gain_d1_grid[r, :] = gamma_d1 * (eppcr_build_usd + c_scr) / (build_single + c_scr)`. Values `> 1.0` (blue in Figure 5C) mean NNK-GGA yields more effective AA diversity per total dollar; values `< 1.0` (red) mean epPCR is cheaper per unit diversity; `= 1.0` traces the exact break-even curve!

---

## Empirical Indel Forensics & v1-to-v2 Attribution: `paper/analysis/indel_forensics.py`

Open [`paper/analysis/indel_forensics.py`](analysis/indel_forensics.py). When our empirical AVR-Pik Amplicon-EZ data showed `20.4%` frameshift/indel reads (vs. `2.2%` in Pikh-1 oxo-epPCR), we wanted to know *mechanistically* where every indel came from: oligo synthesis deletions or Golden Gate junction mis-ligations? This module answers that question to the single nucleotide and produces **Supplemental Figure S1**.

### Fast Vectorized Single-Deletion & Single-Gap Aligners (Lines 34–77)

Why write custom 20-line NumPy aligners instead of running Smith-Waterman on 7,900 indel reads? Because a read of length $L - g$ containing a single contiguous deletion of $g$ bases can only place that deletion at one of $L - g + 1$ split points `i`: everything before `i` matches `ref[:i]` and everything after `i` matches `ref[i + g:]`!
* **`_locate_single_del` (lines 34–54, for `delta == -1` reads):**
  * Line 36 encodes the read as a `uint8` ASCII array `s_arr` of length `n = L - 1`.
  * For each WT reference `r_arr` (lines 41–53):
    * `pref[1:] = np.cumsum(s_arr != r_arr[:-1])` (line 45): `pref[i]` is the exact number of mismatches if the prefix `0..i-1` aligns without a gap!
    * `suff[:-1] = np.cumsum((s_arr != r_arr[1:])[::-1])[::-1]` (line 46): reversing, taking `cumsum`, and reversing back makes `suff[i]` the exact number of mismatches if the suffix `i..n-1` aligns shifted right by 1 base!
    * `costs = pref + suff` (line 47) evaluates **all 276 possible deletion positions simultaneously** in microseconds!
    * Lines 51–53 find all positions tied for the minimum cost (`idxs = np.where(costs == m)[0]`): if a `-1 nt` deletion occurred inside a homopolymer like `AAAA`, all 4 positions tie (`best_ambig = 4 > 1`), letting us quantify what fraction of `-1 nt` deletions fall in homopolymers (`del1_homopoly`), while picking the midpoint `idxs[len(idxs) // 2]` for plotting.
* **`_find_best_single_gap` (lines 57–76, for medium and large deletions `gap = len(r_arr) - k`):**
  Exact same prefix/suffix cumulative mismatch trick with `r_arr[:k]` for the prefix and `r_arr[gap:]` for the suffix (lines 69–70), returning `(gap_start, gap_end, min_mismatches)` across all 3 AVR-Pik alleles.

### Step-by-Step Forensic Audit (`run_v1_prototype_forensics`, Lines 79–405)

* **Mapping all 15 manual v1 junctions & comparing against v2 (lines 99–129):**
  Walks `avr_pikd_fragments.csv` per sub-library, records each internal 4-nt junction interval `(idx - 4, idx)` into `junctions_by_lib` and `all_junc_nt` (a set of the exact nucleotide positions lying inside any internal overhang), scores manual L1/L2/L3 fidelities via `score_overhang_set` (`0.9434`, `0.9580`, `0.9883`), and runs `plan_fragments(pikd, cfg)` to get v2's automated fidelities (`1.0000`, `1.0000`, `1.0000`).
* **Indel size-class breakdown vs. Pikh-1 baseline (lines 131–165):**
  Computes `delta = len(nt_seq) - 276` on AVR-Pik frameshift reads (and `len - 234` on Pikh-1) and sums reads across 4 classes: small (`±1–3 bp`), medium deletions (`-4 to -30 nt`), large deletions (`≤ -31 nt`), and insertions (`≥ +4 nt`).
* **Spatial profile of `-1 nt` deletions (lines 167–183):**
  Runs `_locate_single_del` on every `delta == -1` read (filtering out complex artifacts with `cost > 15`), accumulates `del1_profile[pos] += c`, and checks whether `pos in all_junc_nt`. Line 368 computes the exact junction enrichment ratio `(del1_in_junc / del1_valid) / (len(all_junc_nt) / L)` — yielding **`0.66×` (depleted inside overhangs!)**, proving `-1 nt` deletions are uniform oligo-synthesis/PCR errors rather than Golden Gate artifacts.
* **Medium (`-4..-30 nt`) & large (`≤ -31 nt`) junction overlap (lines 185–219):**
  Runs `_find_best_single_gap` on medium deletions (checking overlap within `±2 nt` of any internal junction → **82.0%**) and on large deletions (recording both `gs` and `ge` into `large_breakpoint_profile` and checking whether both endpoints or at least one endpoint lie within `±3 nt` of any internal GG junction or vector end `0..4` / `272..276` → **81.0% both endpoints, 96.2% at least one endpoint!**).
* **Molecular proof of the `-111 nt` `L1M0_R` mispriming chimera (lines 221–245):**
  Filters `fs[fs["delta"] == -111]` (`1,221` reads = `3.15%` of all reads):
  * Inspects the 4-nt junction `s[91:95]` (lines 231–235): counts `CTGA` (L2 F5 overhang) vs. `CAGA` (L1 F2 overhang) → **`51.4%` vs `48.6%`**, the classic 50:50 signature of *E. coli* replication resolving a single-base mismatch heteroduplex!
  * Checks base `227` (which lands at index `227 - 111 = 116` in the truncated chimera, line 236) for `C` (`T227C`, encoded directly by the 7th base from the 3' end of reverse primer `L1M0_R`!), and compares its frequency against full-length reads (`s[227] == "C"`, lines 239–244) → **`19.2%` vs `0.08%` (~236× enriched!)**.
* **Top 5 mis-ligation species vs. Pryor 2020 matrix (lines 246–287):**
  Queries `mat.loc[oh_a, rev_comp(oh_b)]` directly on the Pryor 2020 matrix for `-111 nt`, `-182 nt`, `-171 nt`, `-208 nt`, and `-48 nt` (`GATT × GCTT`, Pryor off-target count = 9).
* **Retrospective primer audit (lines 289–318):**
  Audits all 16 v1 prototype primers (`v1_prototype_primers.csv`) under `gg-nnk` v2's `check_orthogonality` with `forbidden_templates=[pikd, pika_13]` (6/16 fail), and runs the exact symmetric test on v2's auto-generated primers (15/15 pass).
* **Empirical codon 88 NNK-BsaI depletion (lines 320–358):**
  * Lines 321–328 tally observed missense read counts `(pos1, aa)` across all full-length reads.
  * Lines 330–342 test all 32 concrete NNK codons at codon 88 (`s0 = 87 * 3`), checking whether placing each codon between its 6 flanking WT bases creates `"GGTCTC"` or `"GAGACC"`. `blocked_88 = sorted(bsai_88 - non_bsai_88)` finds the exact amino acids (`E`, `M`, `Q`, `W`) that have *zero* non-BsaI NNK codons (i.e., every NNK codon encoding them gets cut by BsaI!).
  * Lines 343–358 compare those 4 amino acids' read counts against the median read count of the remaining 15 non-BsaI substitutions at site 88 (`63` reads), revealing 2–5× depletion (`0.22×`–`0.54×`, mean `0.39×`).
* **Lines 360–404:** Returns all summary statistics plus the raw plotting arrays under `"_arrays"` (which `build_figureS1` strips before writing JSON).

---

## Retrospective v2 QC Audit of Archived v1 Order: `paper/analysis/v1_qc_audit.py`

Open [`paper/analysis/v1_qc_audit.py`](analysis/v1_qc_audit.py). While `indel_forensics.py` works backward from the *sequencing reads*, `v1_qc_audit.py` works forward from the **four actual files used to order and build the experimental v1 AVR-PikA/D library** (`paper/references/v1_experimental/`), running them through `gg-nnk` v2's complete QC suite to generate **Supplemental Figure S2**, `v1_qc_audit.json`, and `v1_primer_audit.csv`.

### Enriching Legacy v1 Tables with Global Coordinates (Lines 45–87)

**Lines 45–86 — `_enrich_v1_oligos`:**
Why is this helper needed? Because the legacy v1 file `all_oligos_3-libs_no_stop.csv` was created before `gg-nnk` v2 introduced the `ref_start_nt` and `mut_codons` columns. If you passed the raw CSV straight to `scan_type_iis_hazards`, `ref_start_nt` would default to `0` and every fragment's codons would be reported as codons 1–18 instead of their true global coordinates!
* **Lines 57–62:** For each sub-library, filters to WT rows (`n_mut_codons == 0`) and calls `gg_nnk.mutate._resolve_fragment_positions` against that sub-library's reference sequence (note: for `AVR-PikA`, L1/L3 use `avr-pika_l1_l3.fasta` and L2 uses `avr-pika_l2.fasta` because the polymorphic sites shift relative to the L2 overhang!). Stores exact `start_nt` in `pos_map[(lib_id, frag_id)]`.
* **Lines 64–86:** For every oligo row, walks intact in-frame triplets inside `mut_seq` (`global_nt % 3 == 0`), records any triplet containing degenerate bases or differing from `wt_seq` as a 1-indexed codon (`global_nt // 3 + 1`), and attaches `ref_start_nt` and `mut_codons`.

### Decomposing `check_orthogonality` into a 16 × 5 Audit Matrix (Lines 89–248)

**Lines 89–247 — `audit_primer_matrix_detailed`:**
`check_orthogonality` returns a single `True`/`False` boolean (which is fast during primer generation, since it exits on the first failure). For Supplemental Figure S2 Panel A, we want to know *which* of the 5 rules each of the 16 experimental primers passed or failed, plus the exact nucleotide hit or partner primer name!
* **Self-complementarity (`pass_self_dimer`, lines 114–122):** Checks 8-mers and 3' 5-mer against `rev_comp(seq)`.
* **Enzyme site safety (`pass_enzyme_site`, lines 124–135):** Checks internal BsaI sites plus `fwd_junc = seq + sf` and `rev_junc = sr + rev_s`.
* **Template mispriming (`pass_template_mispriming`, lines 137–162):** Scans both `+` and `-` strands of all 3 AVR-Pik allele templates for 9-mer or 3' 6-mer hits. Notice lines 153–158: when a hit lands on the reverse-complement minus strand `t_rc` at 0-based `pos`, it converts the coordinate cleanly back into 1-indexed plus-strand coordinates (`p_end = len(t_u) - pos`, `p_start = p_end - 6 + 1`) so every annotation reads in standard CDS numbering (e.g., `L1M0_R`: `3'6-mer CCAGAC (-, nt 222-227)`!).
* **Pairwise homology and cross-dimers (`pass_pairwise_homology` and `pass_pairwise_cross_dimer`, lines 164–208):** Loops over every other primer `j != idx`, recording exact partner names and matched k-mers for both homology and cross-dimer checks.
* **Lines 210–223 — Equivalence assertion:** Calls the real `gg_nnk.handles.check_orthogonality(...)` and executes `assert overall_v2 == overall_rules` — guaranteeing our 5-rule breakdown can **never** drift from `gg_nnk`'s actual orthogonality checker!
* **Line 233:** Also computes `calc_local_tm` for each 16-nt v1 primer (`57.4–58.9 °C` under local Q5 NN vs. the `54.0 °C` recorded in v1).

### Enumerating All Pryor 2020 Overhang Clashes (Lines 250–347)

**Lines 250–346 — `audit_overhang_clashes`:**
For each sub-library's unique overhang list (`_profile_overhang_set`, lines 262–326):
* Computes overall fidelity via `score_overhang_set` and total on-target counts (`total_correct`).
* Loops over all pairs `(i, j)` (`i < j` so each pair is counted once, plus self-clashes `a/a` and `ra/ra` on line 278), summing all 4 off-target ligation orientations (`a/b`, `a/rb`, `ra/b`, `ra/rb`, lines 294–298) from the Pryor 2020 matrix.
* Runs the exact same profiling on both the manual v1 fragment table (`v1_manual`: `30 / 30 / 8` off-target counts across L1/L2/L3) and `gg-nnk` v2's `plan_fragments` (`v2_auto_planner`: `0 / 0 / 0` off-target counts!).

### Master v1 Experimental Audit (`run_v1_experimental_qc_audit`, Lines 349–721)

Walks through all seven checks on the 4 archived files:
* **Lines 387–445 (Order consistency & length distribution):** Verifies `all_oligos_3-libs_idt_no_stop.xlsx["Sequence"]` equals `all_oligos_3-libs_no_stop.csv["full_oligo"]` across all 2,185 rows (`idt_exact_match == True`), verifies all 21 WT rows match `AVR-Pik_fragments.xlsx` (`fragments_wt_match == True`), and collects per-library oligo counts and length histograms (`79–116 nt`, median `96 nt`, `216,348` total bases, `0` over 150 nt).
* **Lines 447–466 (Enrichment & `verify_library`):** Enriches `AVR-PikD` (1,880 oligos) and runs `gg_nnk.validate.verify_library(oligos_d, primers_d, pikd_seq, cfg)` directly; constructs the composite `AVR-PikA` pool (swapping `AVR-PikA` F2 in for `AVR-PikD` F2 across L1/L2/L3) and enriches it against `pika_l1_l3` / `pika_l2`.
* **Lines 468–499 (6/6 in silico Golden Gate assemblies):** Digests `pJOG417-CEN_stop.gb` and runs `assemble_sublibrary_insilico` on all 6 sub-libraries (`AVR-PikD` L1–L3 and `AVR-PikA` L1–L3), verifying 6/6 exact CDS matches and 3/3 exact base-for-base circular plasmid matches against `pJOG417-CEN_stop_AVR-PikD.gb` (`circular_sequences_equal`).
* **Lines 501–526 (16/16 primer amplification specificity):** Checks every one of the 16 handles across all 2,185 oligos (including allele-specific `F2OD_F` vs. `F2OA_F` matching `(frag, origin_code)`).
* **Lines 528–543:** Calls `audit_primer_matrix_detailed` and `audit_overhang_clashes`.
* **Lines 545–660 (Exact 1-NNK vs. 2-NNK BsaI hazard map):**
  * Runs `scan_type_iis_hazards` on `AVR-PikD` 1-mut oligos (`haz_d_1mut`, 4 hazards), all `AVR-PikD` oligos (`haz_d_all`, 29 hazards total), and `AVR-PikA` F2 1-mut oligos (`haz_a_1mut_extra`, 0 extra hazards).
  * Lines 568–624 aggregate single-NNK cleavage probability per exact mutated codon (`E1: 3.12%`, `A11: 6.25%`, `V64: 3.12%`, `K88: 50.0%`), attach `scan_type_iis_hazards`'s silent-swap suggestions, and separate the 25 additional 2-NNK-only joint-mutant windows (`haz_d_2mut_only`, lines 627–639) for plotting in Panel D.
* **Lines 708–720:** Strips raw 2,185-element length arrays before writing clean compact `v1_qc_audit.json` and exports `v1_primer_audit.csv`.

---

## Master Figure & Summary Generator: `paper/analysis/build_figures.py`

Open [`paper/analysis/build_figures.py`](analysis/build_figures.py). This is the single reproducible script that turns raw FASTQs and reference files into all **5 Main Figures**, **2 Supplemental Figures**, and `paper/data/processed/summary_metrics.json`.

### Imports, Styling, and Full Pipeline (`main()`, Lines 1–325)

* **Lines 22–26:** Inserts `paper/analysis/` onto `sys.path` so sibling imports (`from eppcr_models import ...`) work cleanly regardless of your working directory.
* **Lines 68–83 (`_save`):** Sets consistent publication font sizes and saves every figure simultaneously as 300-DPI `.png` and vector `.pdf` (`bbox_inches="tight"`), closing each figure to keep memory low.
* **Lines 86–141 (Empirical Amplicon-EZ QC):** Runs `analyze_amplicon_fastq` on:
  1. AVR-PikA/D NNK (`flank_5p="GAATTAATG"`, `flank_3p="GCTTAATCGA"`, 3 allele references with `primary_ref_name="avr-pikd"`), recording per-allele read counts (lines 114–116).
  2. Pikh-1 oxo-epPCR (`flank_5p="GGTCGGCTAGC"`, `flank_3p="GGATCCGAACA"`, full depth `242.7k` reads).
  3. Depth-matched Pikh-1 control (`max_reads=44_930`, lines 129–137) so AVR-Pik and Pikh-1 can be compared at identical sequencing depth.
  Saves compressed variant count tables (`avrpik_nnk_variants.csv.gz` and `pikh1_oxo_eppcr_variants.csv.gz`).
* **Lines 143–198 (Simulations):**
  * Generates `oligo_df` on AVR-PikD and computes `p_del_emp = 1.0 - (1.0 - emp_fs) ** (1.0 / len(pikd_seq))` (line 153) — solving $1 - (1 - p)^{276} = f_{\text{indel}}$ so `sim_60` matches AVR-Pik's observed total frameshift rate for Figure 3C–D.
  * Runs 5 NNK simulations (`80:10:10`, `70:15:15`, `60:20:20` ideal, `60:20:20` empirical-indel, and skewed `65/17.5/17.5` sub-library pooling) plus 3 epPCR simulations (`gm_med` at 9 mut/kb, `gm_high` at 16 mut/kb, and `oxo_on_avrpik` projecting Pikh-1's empirical spectrum onto AVR-PikD at 11 mut/kb).
* **Lines 199–324:** Builds Figures 1, 2, 3, 4, 5, Supplemental Figure S1, and Supplemental Figure S2 in order, then writes the master `summary_metrics.json`.

### Dedicated Figure Builders & Partial Regeneration Entry Points (Lines 327–1471)

* **Helpers (lines 327–350):** `_fmt_usd_axis` formats log-axis dollars cleanly (`$200`, `$1k`, `$2.5k`, `$100k`); `_nt_spectrum_from_cached_variants` reconstructs Pikh-1's 12-channel spectrum from the cached `.csv.gz` so `--fig5-only` runs in ~2 seconds without re-reading raw FASTQs!
* **`build_figure5` (lines 352–585):**
  * Lines 363–373 compute coupon-collector coverage curves across `n_grid = np.logspace(2, 10, 220)`, multiplying `n_grid` by each method's productive `missense_frac` so dead WT/synonymous/stop/indel clones are honestly accounted for!
  * Lines 375–401 compute the 2D Cost-per-Unit-of-Information grids (`cpi_uc` and `cpi_std`) and load literature screening anchors from `paper/references/screening_cost_benchmarks.csv`.
  * Lines 409–432 draw Panel A (analytical vs. empirical $N_{\text{eff}}$ bar chart); lines 434–469 draw Panel B (coverage curves to $10^{10}$ with Amplicon-EZ / MiSeq / NovaSeq vertical markers); lines 470–560 draw Panel C (`contourf` of `log10(cpi_gain_d1_grid)` with diverging `RdBu` colormap, solid Academic and dashed Standard break-even curves, 6 published horizontal benchmark lines, and a gold star pinning this study's AVR-Pik Y2H + NGS campaign at `L = 92 aa`, `C_screen = $2,610`).
  * Lines 564–585 return exact AVR-Pik (92 aa) and SARS-CoV-2 RBD (201 aa) break-even numbers for `summary_metrics.json`.
* **`build_figure1` (lines 588–655):** Generates `cost_scaling_idt_uc.csv` / `cost_scaling_idt_standard.csv`, plots upfront build cost scaling across 50–350 aa (Panel A: Standard 3×, Academic 3×, Targeted 30% 1×, and \$120 epPCR), and draws the stacked component bar chart (oPool + 2D primers + GG reagents) with total oligo counts (Panel B).
* **`main_fig5_only` and `main_fig125_only` (lines 658–720):** Fast regeneration helpers that update Figures 1, 2, and/or 5 and patch `summary_metrics.json` in place without re-parsing raw FASTQs.
* **`build_figureS1` (lines 723–1103 — Indel Forensics & v1-to-v2 Upgrades):**
  * Calls `run_v1_prototype_forensics`, exports `indel_forensics_summary.csv` (lines 739–764), and builds a 2×2 outer GridSpec with nested sub-gridspecs:
    * Panel A (lines 783–834): Stacked indel size breakdown (AVR-Pik v1 vs. Pikh-1) with a bracket showing `63.5%` of v1 indels are junction deletions $\ge 4$ nt.
    * Panel B (lines 839–950): Dual shared-x tracks shading all 15 L1/L2/L3 GG junctions + vector ends; top track shows razor-sharp large-deletion breakpoint peaks (using `_peak_near`, lines 859–863, so arrows land squarely on peak tips!), bottom track shows uniform `-1 nt` synthesis deletions depleted `0.66×` inside overhangs.
    * Panel C (lines 955–1019): 3-part molecular proof of the `-111 nt` chimera — `T227C` `~236×` enrichment bar chart (C1), `51.4% CTGA / 48.6% CAGA` heteroduplex bar chart (C2), and a left-aligned monospaced alignment box showing `rc(L1M0_R)` mispriming onto `AVR-Pik` nt 221–236.
    * Panel D (lines 1024–1097): Side-by-side v1 vs. v2 overhang fidelity & primer pass-rate bar chart (D1) paired with empirical `K88` BsaI depletion bars (`0.22×–0.54×`, D2).
* **`build_figureS2` (lines 1106–1414 — Retrospective v1 Order QC Audit):**
  * Calls `run_v1_experimental_qc_audit`, saving `v1_qc_audit.json` and `v1_primer_audit.csv`, and builds a 2×2 GridSpec:
    * Panel A (lines 1123–1204): Draws the 16 × 5 primer audit tile matrix using `matplotlib.patches.Rectangle` (green `PASS` vs. red `FAIL` tiles, dashed horizontal separator between Fwd and Rev primers, and right-hand hit text pointing out exact `3'6-mer` template hits and homology partners).
    * Panel B (lines 1209–1268): Horizontal bar chart of every non-zero Pryor 2020 off-target clash in manual v1 L1/L2/L3 sorted descending, ending with a green `0 clashes (fid = 1.000 / 1.000 / 1.000)` reference row for v2's auto-planner.
    * Panel C (lines 1273–1331): Stacked length histogram of all 2,185 ordered oligos across L1/L2/L3, vertical dashed line at v2's `150 nt` low-indel bound, and a monospace audit scorecard confirming 2,185/2,185 IDT Excel match, 21/21 WT fragment match, 16/16 primer specificity, 6/6 CDS assemblies, and 3/3 circular plasmid reconstructions.
    * Panel D (lines 1336–1404): Lollipop map across codons 1–92 overlaying the 4 prominent single-NNK BsaI hazard codons (`E1`, `A11`, `V64`, and `K88` at 50% with automated silent-swap callouts and cross-reference to Fig. S1D) above the 25 subtle 2-NNK joint-mutant hazard windows (`≤ 3.1%`).
* **CLI entry point (lines 1417–1470):** `main_figS1_only`, `main_figS2_only`, and `argparse` flags (`--fig5-only`, `--figS1-only`, `--figS2-only`, `--fig125-only`, or default full `main()`).
