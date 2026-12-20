# GG-NNK Code Walkthrough & Audit Guide

This document walks through the entire **`gg-nnk`** codebase (`src/gg_nnk/`) in the exact order a library flows from input `design.yaml` to IDT order sheet, in silico verification, Monte Carlo simulation, and empirical Amplicon-EZ sequencing QC.

It is written for a scientist with intermediate Python familiarity who wants to **audit every algorithm, coordinate convention, threshold, and assumption** before trusting the tool on real wet-lab orders or describing it in a manuscript.

> **Looking for the manuscript-specific benchmark, technoeconomic, or indel-forensics code?** See [`paper/PAPER_CODE_WALKTHROUGH.md`](paper/PAPER_CODE_WALKTHROUGH.md) for the companion walkthrough covering `paper/analysis/` (`eppcr_models.py`, `info_density.py`, `technoeconomic.py`, `indel_forensics.py`, `v1_qc_audit.py`, and `build_figures.py`).

---

## Table of Contents

1. [High-Level Pipeline & Data Flow](#1-high-level-pipeline--data-flow)
2. [Stage 0 — Configuration, Genetic Code & Coordinate Conventions (`models.py`)](#2-stage-0--configuration-genetic-code--coordinate-conventions-modelspy)
3. [Stage 1 — Automated Fragment Splitting, Staggering & Overhang Optimization (`design.py`)](#3-stage-1--automated-fragment-splitting-staggering--overhang-optimization-designpy)
4. [Stage 2 — Combinatorial Mutant Generation & Type IIS Hazard Scanning (`mutate.py`)](#4-stage-2--combinatorial-mutant-generation--type-iis-hazard-scanning-mutatepy)
5. [Stage 3 — 2D Orthogonal Primer Matrix Design (`handles.py`)](#5-stage-3--2d-orthogonal-primer-matrix-design-handlespy)
6. [Stage 4 — Full Oligo Assembly, Pricing & IDT Order Export (`assemble.py`)](#6-stage-4--full-oligo-assembly-pricing--idt-order-export-assemblepy)
7. [Stage 5 — In Silico Golden Gate Assembly & Pre-Order Verification (`validate.py`)](#7-stage-5--in-silico-golden-gate-assembly--pre-order-verification-validatepy)
8. [Stage 6 — Vectorized Monte Carlo Assembly & Sequencing Simulation (`simulate.py`)](#8-stage-6--vectorized-monte-carlo-assembly--sequencing-simulation-simulatepy)
9. [Stage 7 — Empirical Paired-End Amplicon-EZ Merging & Multi-Allele QC (`qc.py`)](#9-stage-7--empirical-paired-end-amplicon-ez-merging--multi-allele-qc-qcpy)
10. [Stage 8 — Diagnostic Plotting (`plots.py`) & CLI Orchestration (`cli.py`)](#10-stage-8--diagnostic-plotting-plotspy--cli-orchestration-clipy)
11. [Audit Notes: Subtle Edge Cases & Deliberate Design Choices](#11-audit-notes-subtle-edge-cases--deliberate-design-choices)

---

## 1. High-Level Pipeline & Data Flow

`gg-nnk` is intentionally split into **9 small, single-responsibility modules** inside `src/gg_nnk/`, with a strict one-way dependency boundary (`paper/` imports `gg_nnk`, never the reverse; `src/gg_nnk/` has zero hardcoded gene or study logic).

```mermaid
flowchart TD
    YAML["design.yaml + CDS FASTA/GB + Acceptor Vector GB"] --> M["models.py<br/>DesignConfig, EnzymeSpec, DNA helpers"]
    M --> D["design.py<br/>plan_fragments (Pryor 2020 beam search)"]
    D -->|"fragments_df (library, frag, mut_seq, 5'-oh, 3'-oh)"| MU["mutate.py<br/>generate_mutant_fragments (0/1/2 NNK combos)"]
    MU -->|"mut_df (+ n_mut_codons, mut_codons, ref_start_nt)"| H["handles.py<br/>generate_primer_dataframe (2D orthogonal matrix)"]
    MU --> A["assemble.py<br/>assemble_oligos + IDT pricing + Excel export"]
    H -->|"primer_df (F fwd + L*M rev)"| A
    A -->|"oligo_df.csv, primers.csv, idt_oligo_order.xlsx"| V["validate.py<br/>verify_library (in silico GG, Type IIS, ortho QC)"]
    A --> S["simulate.py<br/>simulate_library (Monte Carlo assembly + reads)"]
    FQ["Empirical Amplicon-EZ R1/R2 FASTQ.gz"] --> Q["qc.py<br/>analyze_amplicon_fastq (Q-weighted merge + flanks)"]
    S -->|"shared summarize_variant_counts()"| SUM["LibrarySummary"]
    Q -->|"shared summarize_variant_counts()"| SUM
    SUM --> P["plots.py<br/>plot_library_dashboard (4-panel diagnostics)"]
```

### The Five CLI Subcommands (`cli.py`)

When someone runs `gg-nnk`, each subcommand calls a thin wrapper in `cli.py`:

| Command | Modules Invoked | Primary Output |
|---|---|---|
| `gg-nnk plan` | `models` → `design` | `fragments.csv` |
| `gg-nnk build` | `models` → `design` → `mutate` → `handles` → `assemble` | `oligo_df.csv`, `primers.csv`, `idt_oligo_order.xlsx`, `fragments.csv`, `cost_summary.json` |
| `gg-nnk verify` | `models` → `validate` (`design`, `handles`, `mutate`, `assemble`) | `qc_report.json` (exits `0` on pass, `1` on errors) |
| `gg-nnk simulate` | `models` → `simulate` → `plots` | `simulated_variants.csv`, `simulation_metrics.json`, `simulation_dashboard.png` |
| `gg-nnk qc` | `qc` → `simulate` → `plots` | `variant_counts.csv.gz`, `aa_substitution_counts.csv`, `qc_metrics.json`, `qc_dashboard.png` |

---

## 2. Stage 0 — Configuration, Genetic Code & Coordinate Conventions (`models.py`)

Everything begins in [`src/gg_nnk/models.py`](src/gg_nnk/models.py).

### 2.1 Genetic Code, IUPAC Bases & Core DNA Helpers
* `CODON_TABLE`: Standard 64-codon DNA → 1-letter amino acid dictionary (`"*"` for `TAA`, `TAG`, `TGA`).
* `AA_ALPHABET`: Fixed 21-character ordering (`ACDEFGHIKLMNPQRSTVWY*`) used as the column order for every heatmap and count matrix.
* `IUPAC_BASES`: Maps every IUPAC nucleotide symbol to its tuple of concrete bases — e.g. `"N" -> ("A", "C", "G", "T")`, `"K" -> ("G", "T")`.
* `rev_comp(seq)`: Uses Python's C-speed `str.translate(_COMPLEMENT_TABLE)[::-1]` and handles **all** IUPAC ambiguity codes (so `rev_comp("NNK") == "MNN"`), not just `A/C/G/T`.
* `iupac_match_probability(degenerate_seq, target_seq)`: Given a degenerate window like `"NNKCTC"` and a concrete motif like `"GGTCTC"` (BsaI), walks base-by-base. If any position in `target_seq` is not allowed by the corresponding IUPAC symbol in `degenerate_seq`, it immediately returns `0.0`. Otherwise it divides `prob` by `len(options)` at each position:
  $$\text{e.g., } P(\text{"NNKCTC"} = \text{"GGTCTC"}) = \frac{1}{4} \times \frac{1}{4} \times \frac{1}{2} \times 1 \times 1 \times 1 = \frac{1}{32} = 3.125\%$$
  This exact function is what quantifies NNK-induced Type IIS cleavage fractions in Stage 2.

### 2.2 Type IIS Enzyme Presets (`EnzymeSpec` & `ENZYMES`)
Currently three presets are registered:
* **`BsaI`**: forward `GGTCTC`, reverse `GAGACC`, `spacer_len=1`, `overhang_len=4`, fidelity matrix `bsai_pryor2020.csv.gz`
* **`BsmBI`** and **`Esp3I`** (isoschizomers): forward `CGTCTC`, reverse `GAGACG`, `spacer_len=1`, `overhang_len=4`, fidelity matrix `bsmbi_pryor2020.csv.gz`

> **Biology reminder:** On the top strand, `GGTCTC(N)_1 / (NNNN)` cuts **1 nt downstream** of `GGTCTC`, leaving a 4-nt 5' overhang. On the right end of an oligo, `GAGACC` sits on the top strand (meaning `GGTCTC` is on the bottom strand pointing *inward* toward the fragment), so it cuts 1 nt *upstream* of `GAGACC`, exposing the 3' overhang.

### 2.3 `DesignConfig` & Coordinate Conventions (Read This Carefully!)
A frequent source of bugs in sequence-design scripts is mixing **1-indexed** biological numbering (residue 1 = first codon) with **0-indexed** Python string slicing. `gg-nnk` enforces a strict boundary:

* **External / user-facing (YAML, CSV reports, plots):** **1-indexed** codons (`1 .. N_codons`).
* **Internal Python computation:** **0-indexed** codons (`0 .. N_codons - 1`) and **0-indexed** nucleotide slices (`[3*c : 3*c + 3]`).

Three resolver methods on `DesignConfig` handle this translation cleanly:

1. **`resolve_sequence()`**:
   * If `config.sequence` contains only `A/C/G/T` + whitespace and has length $\ge 12$, it is used inline.
   * Otherwise it is treated as a file path resolved relative to the `design.yaml` file's parent directory (`base_dir`) — so running `gg-nnk build examples/avr_pik/design.yaml` from *any* working directory still finds `avr-pikd.fasta` right beside the YAML.
   * Supports `.fasta`/`.fa`/`.fna`, `.gb`/`.gbk`/`.genbank` (optionally extracting a specific feature by `feature_label` matching `label` or `gene` qualifiers), or plain text.
   * **Hard invariant:** Raises `ValueError` if `len(seq) % 3 != 0`.
2. **`resolve_mutable_codons(n_codons)`**: Converts `mutable_sites` into a sorted list of **0-indexed** codon integers. Accepts four formats:
   * `"all"` (or `None`) → `[0, 1, ..., n_codons - 1]`
   * A mask string of exact length `n_codons` using `.`/`-`/`0` (fixed) and `X`/`x`/`1` (mutable), e.g. `"..XX..X."`
   * A comma-separated string of 1-indexed positions/ranges, e.g. `"2-5,10,14-18"`
   * A YAML list of 1-indexed ints and/or `"start-end"` strings (like in `examples/lrr_targeted/design.yaml`).
3. **`resolve_codon_map(n_codons)`**: Maps each 0-indexed mutable codon to its degenerate codon string (usually `"NNK"`, or a per-site dictionary if you want e.g. `"NDT"` at specific sites and `"NNK"` elsewhere).

---

## 3. Stage 1 — Automated Fragment Splitting, Staggering & Overhang Optimization (`design.py`)

[`src/gg_nnk/design.py`](src/gg_nnk/design.py) solves the hardest design step: **where to slice the gene into oligo-sized fragments and which 4-nt Golden Gate overhangs to use.**

### 3.1 Anatomy of a Fragment vs. Overhangs (Crucial Coordinate Model!)

Suppose a 276-nt CDS is split into 6 fragments by 5 internal 4-nt Golden Gate overhangs located at nucleotide starts $c_1, c_2, c_3, c_4, c_5$.

```text
Vector 5'-oh (AATG) — OUTSIDE CDS
  │
  ▼
[AATG]──[   Frag 1 mut_seq   ]──[OH1]──[   Frag 2 mut_seq   ]──[OH2]── ... ──[Frag 6 mut_seq]──[GCTT]
        0                   c1  c1..   c1+4                c2                                L   ▲
                                c1+4                                                             │
                                                                    Vector 3'-oh (GCTT) — OUTSIDE CDS
```

Notice two critical details in `_build_sublibrary_rows`:
1. **External vector overhangs (`vec_5p_oh`, `vec_3p_oh`) sit *outside* `ref_seq`.** Fragment 1 starts at nucleotide `0` of the CDS, and the final fragment ends at nucleotide `L` of the CDS. (When cloned into an acceptor vector like `pJOG417-CEN_stop.gb`, `AATG` supplies the start codon / upstream fusion junction and `GCTT` supplies the downstream junction.)
2. **Internal overhangs (`OH1`, `OH2`, ...) are *part of* the CDS (`ref_seq[c : c+4]`), NOT inside `mut_seq`!**
   * Fragment $f$'s mutable interior is `mut_seq = ref_seq[start : end]`, where `start = c_{f-1} + 4` and `end = c_f`.
   * Because those 4 overhang nucleotides must remain wild-type so T4 DNA ligase can anneal adjacent fragments cleanly, **any codon overlapping `[c, c+4)` cannot be mutated in that sub-library**.

### 3.2 Why 3 Staggered Sub-Libraries Guarantee 100% Single AND Pairwise Coverage

If a 4-nt overhang spans `[c, c+4)`, it touches **1 or 2 codons** (if `c % 3 == 0`, it covers one full codon + 1 base of the next; if `c % 3 == 2`, it covers the last base of one codon + one full codon = 2 codons). Those 1–2 codons are "blind spots" in Sub-library 1.

Now ask: *How many staggered sub-libraries do you need so that every single codon — AND every pair of codons $(i, j)$ — can be mutated together in at least one sub-library?*
* With **2 staggered sub-libraries** (L1, L2): every single codon is covered in at least one sub-library (100% single coverage). **However**, if codon $i$ falls on an L1 junction and codon $j$ falls on an L2 junction, then **neither** L1 nor L2 can mutate both $i$ and $j$ simultaneously!
* With **3 staggered sub-libraries** (L1, L2, L3) whose junctions never overlap (`abs(p - u) >= 7 nt`): any single codon $i$ can be covered by a junction in **at most 1** of the 3 sub-libraries. Therefore, for **any** pair of codons $(i, j)$, at most 1 sub-library blocks $i$ and at most 1 sub-library blocks $j$ — leaving **at least $3 - 2 = 1$ sub-library where both $i$ and $j$ are completely unobstructed!**

That pigeonhole guarantee is why `plan_fragments` defaults to `stagger = 3` (with fractional shifts `[0, +1/3, -1/3]` of the fragment step size) whenever mutating the full gene, and why `evaluate_fragment_plan_coverage` explicitly checks **both** `single_codon_coverage` and `pairwise_codon_coverage` across all $\binom{M}{2}$ pairs!

### 3.3 The Pryor et al. (2020) Ligation Fidelity Score (`score_overhang_set`)

Bundled in `src/gg_nnk/data/` are the empirical $256 \times 256$ T4 DNA ligase overhang ligation count matrices from Pryor et al. (*PLOS ONE*, 2020) for BsaI (`bsai_pryor2020.csv.gz`) and BsmBI/Esp3I (`bsmbi_pryor2020.csv.gz`). Each entry $M(a, b)$ is the experimentally measured number of ligation events between 4-nt overhang $a$ and 4-nt overhang $b$.

Given a candidate set $S$ of $K$ overhangs in a single one-pot Golden Gate reaction (the 2 vector overhangs + $K-2$ internal overhangs):

1. **Hard disqualifiers (immediately return `0.0`):**
   * Any palindrome ($o = \text{rc}(o)$, e.g. `GATC`, `AATT`), because it self-ligates head-to-head.
   * Any duplicate overhang or reverse-complement collision ($o_1 = o_2$ or $o_1 = \text{rc}(o_2)$).
2. **Pool of all exposed ends:** Form $P = S \cup \{\text{rc}(o) : o \in S\}$ (size $2K$ distinct 4-mers present in the tube).
3. **Assembly fidelity product:** For each overhang pair $(o, \text{rc}(o))$ in $S$:
   $$F(S) = \prod_{o \in S} \frac{M(o, \text{rc}(o)) + M(\text{rc}(o), o)}{\sum_{x \in P} \bigl[M(o, x) + M(\text{rc}(o), x)\bigr]}$$
   * **Intuition:** For each junction, the numerator is the count of correct Watson-Crick ligations (summed in both matrix orientations for symmetry), and the denominator is *all* ligations involving either end of that junction against *any* overhang floating in the tube (correct + mismatch). Multiplying across all $K$ junctions gives the probability that an assembled plasmid makes **zero** mis-ligations.
4. **Ligation efficiency tie-breaker (`overhang_ligation_efficiency`):** Two overhang sets can both have `1.0000` fidelity (zero off-targets), yet one might include a kinetically sluggish overhang like `TTTT` or `AAAA`. We normalize each overhang's on-target count $M(o, \text{rc}(o))$ by the median across all non-palindromic 4-mers (`eff_map`) and use it as a secondary tie-breaker so the planner prefers fast, high-yielding overhangs.
5. **Speed optimization (`_load_fast_fidelity`):** Cached with `@lru_cache`, converts the pandas DataFrame to a raw `float64` NumPy array once so evaluating a candidate overhang set takes microseconds instead of milliseconds.

### 3.4 Two Planning Modes & Beam Search (`_beam_select_cuts`)

`plan_fragments(ref_seq, config)` first computes the maximum allowed `mut_seq` length from the oligo synthesis budget:
```python
fixed_overhead = 2 * (primer_len + len(site_f) + len(spacer) + overhang_len)
# Default: 2 * (20 + 6 + 1 + 4) = 62 nt
max_frag_nt = max(36, config.max_oligo_length_nt - fixed_overhead)
# Default: 160 - 62 = 98 nt
```

Then it branches:

* **Mode A — Targeted Conserved-Junction Mode (`_try_conserved_junction_plan`, triggered when `stagger` is `"auto"` or `1` and not all codons are mutable):**
  1. Marks every nucleotide belonging to a mutable codon as `forbidden_nt = True`.
  2. Finds all valid internal cut starts `p` in `[12, L - 16)` where `[p, p+4)` contains **zero** mutable nucleotides and is non-palindromic.
  3. Sweeps candidate fragment counts `n_cuts` around `ceil(L / fragment_length_nt) - 1`. For each cut index $k$, builds a window of up to 15 valid conserved positions closest to the ideal evenly spaced center `k * step`.
  4. Runs **beam search** (`_beam_select_cuts`, `beam_width=60`) across the windows.
  5. If it finds a 1-sublibrary plan with `fidelity >= 0.85` (stops early once `>= 0.96`) AND `100%` single + pairwise coverage, it returns **`n_sublibraries = 1` (`mode = "targeted_conserved_junctions"`)** — cutting oligo synthesis and cloning cost by ~3×! (This is what turned our 429-aa XA21 LRR receptor into a single 16-fragment sub-library at 99.62% fidelity for \$352.)
* **Mode B — Full-Gene Staggered Mode (`staggered_3x`, or explicit integer `stagger`):**
  1. Chooses `n_frags = max(2, round(L / fragment_length_nt))`, incrementing `n_frags` if needed so `L / n_frags <= max_frag_nt - 10`.
  2. Loops `lib_idx = 0 .. n_libs - 1` with fractional phase shift `[0, +1/3, -1/3]` (for 3 sub-libraries).
  3. Builds candidate cut windows around each shifted center, **excluding**:
     * Palindromes
     * Any `protected_residues` specified in `design.yaml`
     * Any position within **7 nt** of a cut already chosen by a previous sub-library (`used_cut_zones`, relaxed to 5 nt only if a window would otherwise be empty). That 7-nt exclusion zone guarantees no codon is overlapped by junctions in two different sub-libraries!
  4. Runs beam search (`_beam_select_cuts`) for each sub-library independently.

> **Why beam search instead of greedy selection?**
> A greedy picker that selects the best overhang for junction 1, then junction 2, ..., can get trapped at junction 5 when every remaining candidate near junction 5 clashes with an earlier overhang. **Beam search** walks left-to-right across the $K$ windows while keeping the **top 60 partial combinations** (`beam_width=60`) ranked by `(round(fidelity, 5), min_ligation_efficiency)` at every step. This is fast (<50 ms) and reliably finds `1.0000`-fidelity overhang sets even on 15+ fragment assemblies.

---

## 4. Stage 2 — Combinatorial Mutant Generation & Type IIS Hazard Scanning (`mutate.py`)

[`src/gg_nnk/mutate.py`](src/gg_nnk/mutate.py) takes `fragments_df` and generates every 0-mutant (WT), 1-mutant, and 2-mutant (up to `max_muts`) fragment sequence.

### 4.1 Repeat-Safe Coordinate Mapping (`_resolve_fragment_positions`)
**Why not just call `ref_seq.find(mut_seq)`?**
Because on repetitive protein domains like **leucine-rich repeats (LRRs)** or zinc fingers, two different repeats can occasionally share an identical short DNA stretch — `ref_seq.find()` would always return the *first* repeat's coordinate, corrupting downstream codon numbering!

Instead, `_resolve_fragment_positions` walks each sub-library's fragments in order (`frag = 1, 2, ...`) with a running `cursor` starting at `0`:
* For fragment 1: `cursor = 0`.
* For fragment $f > 1$: checks if `ref_seq[cursor : cursor + 4] == 5'-oh`, advances `cursor += 4`, and verifies `ref_seq[cursor : cursor + len(mut_seq)] == mut_seq`.
* Only falls back to `ref_seq.find()` if a user supplied a hand-edited non-contiguous fragment table.

### 4.2 Exact In-Frame Combinatorial Replacement (`generate_mutant_fragments`)
For each fragment row `(start_pos, inner_seq)`:
1. **Find strictly internal, in-frame mutable codons:**
   ```python
   for i in range(0, len(inner_seq) - 2):
       global_nt = start_pos + i
       if global_nt % 3 == 0:
           codon_idx = global_nt // 3
           if codon_idx in mutable_set:
               mutable_local.append((i, codon_idx))
   ```
   **Subtle check:** Why `range(0, len(inner_seq) - 2)`? Because a codon starting at `i` occupies `[i, i+1, i+2]`. If `start_pos` wasn't a multiple of 3 (which happens whenever an overhang cuts mid-codon!), the partial codon at the very 5' edge of `inner_seq` has `global_nt % 3 != 0` and is skipped, and any partial codon cut off at the 3' edge has `i > len(inner_seq) - 3` and is skipped. **Only complete 3-nt in-frame codons lying strictly inside `mut_seq` are mutated.**
2. **Emit WT row (`n_mut_codons = 0`)**: Always emits 1 wild-type fragment so the WT pool can be amplified and mixed at any ratio (e.g., 60% WT).
3. **Emit $k = 1 \dots \text{max\_muts}$ combinations:** Uses `itertools.combinations(mutable_local, k)` to replace each chosen triplet with its degenerate codon (default `"NNK"`, or per-site `codon_map`).
   * Example: A 16-codon fragment produces $1$ WT oligo, $\binom{16}{1} = 16$ single-mutant oligos, and $\binom{16}{2} = 120$ double-mutant oligos.
   * Records `mut_codons` as a 1-indexed comma-separated string (e.g., `"12,19"`) and stores `ref_start_nt` so Stage 5 (`verify_library`) can audit every oligo's frame without re-guessing coordinates.

### 4.3 WT & NNK-Induced Type IIS Hazard Scanning (`scan_type_iis_hazards`)
During Golden Gate assembly, any internal BsaI/BsmBI recognition site inside the insert will be cut by the enzyme and destroy that variant. There are **two** kinds of hazards:

1. **Wild-type internal sites (`kind="wt_internal"`, hard ERROR in `verify`):** Scans `ref_seq` directly for `site_f` (`GGTCTC`) and `site_r` (`GAGACC`).
2. **NNK-induced probabilistic sites (`kind="nnk_induced"`, WARNING in `verify`):** Even when the WT gene has *zero* BsaI sites, replacing a codon with `NNK` next to WT bases can accidentally spell `GGTCTC` or `GAGACC` in a fraction of molecules!
   * For every mutant fragment (`n_mut_codons > 0`), the scanner inspects the full ligated insert `5'-oh + mut_seq + 3'-oh` with a sliding 6-nt window (`site_len`).
   * Skips pure `ACGT` windows (already caught in step 1).
   * Calls `iupac_match_probability(win, motif)` on both `+` and `-` strands.
   * Deduplicates by `(global_nt, strand, win)` so that 15 double-mutant oligos sharing the same single-codon hazard aren't reported 15 times.
   * Calls `_suggest_synonymous_fix()`, which tests every synonymous codon on the adjacent **non-mutated** WT codon(s) overlapping the 6-nt window and reports the first silent swap that reduces match probability to `0.0` (e.g. *"Swap WT codon 89 (L: CTC -> CTG) to eliminate internal BsaI site."*).

> **Empirical validation:** In our AVR-Pik Amplicon-EZ dataset, `scan_type_iis_hazards` flagged codon `K88` as an NNK-induced BsaI hazard — and in the empirical sequencing data, the exact 4 substitutions that create a BsaI site (`K88Q`, `K88M`, `K88E`, `K88W`) were indeed depleted **2–5×** relative to the non-BsaI median at that position!

---

## 5. Stage 3 — 2D Orthogonal Primer Matrix Design (`handles.py`)

[`src/gg_nnk/handles.py`](src/gg_nnk/handles.py) generates the **2D primer matrix** that makes single-oPool multiplexing possible.

### 5.1 How the 2D Primer Matrix Works (and Why Reverse Handles Are Reverse-Complemented!)

To selectively PCR-amplify just one `(library = L, fragment = f, mutation_tier = m)` sub-pool out of a single tube containing thousands of oligos:
* **Forward primer (`{prefix}F{f}_F`):** Shared across all sub-libraries and mutation tiers for fragment $f$. Because it binds the bottom strand at the 5' end of the oligo, its **oligo handle sequence equals the primer sequence**:
  $$\text{5'-handle} = \text{primer\_seq}_F$$
* **Reverse primer (`{prefix}L{L}M{m}_R`):** Shared across all fragments in sub-library $L$ at mutation tier $m$. Because a reverse primer anneals to the **top strand** at the 3' end of the synthesized oligo (oriented 5'→3' right-to-left), the **top-strand oligo 3' handle must be the reverse complement of the reverse primer**:
  $$\text{3'-handle} = \text{rev\_comp}(\text{primer\_seq}_R)$$

```text
Top strand (ordered in IDT oPool):
5'──[ 5'-handle (= Fwd primer) ]──GGTCTC─A─[5'-oh][ mut_seq ][3'-oh]─A─GAGACC──[ 3'-handle (= rc(Rev primer)) ]──3'
     ──────────────────────────►                                                 ◄────────────────────────────
         Fwd primer (5'→3')                                                          Rev primer (3'←5')
```

**Cost payoff:** For a 6-fragment, 3-sub-library, 3-tier (WT/1M/2M) library, there are $6 \times 3 \times 3 = 54$ distinct sub-pools to amplify — yet you only need $6 + (3 \times 3) = 15$ total primers!

### 5.2 Deterministic Offline Nearest-Neighbor $T_m$ (`calc_local_tm`)
* Uses Biopython's `Bio.SeqUtils.MeltingTemp.Tm_NN` with **SantaLucia (1998) `DNA_NN4`** thermodynamic parameters and **Owczarzy et al. (2008) `saltcorr=7`** divalent Mg²⁺ + dNTP salt correction:
  * **Q5 mode (`polymerase="q5"`):** `Na=50 mM`, `Mg=2.0 mM`, `dNTPs=0.8 mM`, `dnac1=500 nM`
  * **Taq / other:** `Na=50 mM`, `Mg=1.5 mM`, `dNTPs=0.8 mM`, `dnac1=500 nM`
* Optional `tm_offset` lets you shift all calculated $T_m$ values if your preferred bench $T_m$ calculator differs systematically by 1–2 °C.
* Optional `tm_source="neb"` queries the live NEB $T_m$ Calculator REST API (`https://tmapi.neb.com/tm/...`) with a polite 0.2 s rate-limit delay.

### 5.3 Candidate Generation (`generate_candidate_seq`) & Iterative $T_m$ Search (`optimize_primer`)
1. `generate_candidate_seq(length=20, target_gc_count=10)` builds a candidate with **exact** GC count:
   * Reserves 1 `G`/`C` for the 3' clamp (`seq[-1]`) so the polymerase extends cleanly.
   * Samples `target_gc_count - 1` random `G`/`C` bases and `length - target_gc_count` random `A`/`T` bases, shuffles them, and appends the clamp.
   * Rejects any homopolymer run $\ge 4$ (`AAAA`, `CCCC`, `GGGG`, `TTTT`).
   * Rejects excessive 3' GC clamps (`> 3` G/C bases in the last 5 nt, preventing mispriming).
2. `optimize_primer` starts at 50% GC (`current_gc = round(0.5 * length)`), generates candidates using a seeded `random.Random(seed)` (so results are **100% reproducible**), filters them through `check_orthogonality`, evaluates $T_m$, and steps `current_gc` down by 1 if `tm > target_tm` or up by 1 if `tm < target_tm` (clamped between 25% and 75% GC) until `|tm - target_tm| <= tm_tolerance` (default `±0.5 °C`, up to 250 attempts).

### 5.4 The 4-Layer Orthogonality Filter (`check_orthogonality`)
Every candidate primer must pass **four** checks before being accepted into `existing_seqs`:

1. **Self-complementarity (hairpins & homodimers):** Rejects if `new_seq` and `rev_comp(new_seq)` share any **8-mer** (`max_shared_kmer=8`) OR if the 3' **5-mer** of `new_seq` appears anywhere in `rev_comp(new_seq)` (`max_3p_kmer=5`).
2. **Type IIS enzyme site safety (including handle–enzyme junctions!):**
   * Neither `site_f` (`GGTCTC`) nor `site_r` (`GAGACC`) may appear inside the handle.
   * Furthermore, concatenating `seq + site_f` (how a forward handle meets BsaI) must contain `site_f` **exactly once** and `site_r` **zero times**; concatenating `site_r + rev_comp(seq)` (how a reverse handle meets BsaI) must contain `site_r` **exactly once** and `site_f` **zero times**. This prevents accidental tandem/overlapping BsaI sites at the boundary!
3. **Off-target template binding (prevents internal mispriming!):** Checks `new_seq` against both strands (`t_u`, `rev_comp(t_u)`) of every sequence in `forbidden_templates` (automatically includes `ref_seq` plus any `extra_forbidden_seqs` such as alternative alleles). Rejects if any **9-mer** (`max_template_kmer=9`) or the primer's 3' **6-mer** (`max_template_3p_kmer=6`) matches the coding sequence.
   * *Why this matters:* In the empirical v1 AVR-Pik library (built before this check existed), reverse primer `L1M0_R` had an exact 3' 6-mer (9/10-bp) match inside AVR-Pik at nt 221–231, creating a `-111 nt` cross-sublibrary chimera that accounted for **3.15% of all sequencing reads**. Under `gg-nnk`'s `check_orthogonality`, 6 of 16 v1 prototype primers are immediately caught and rejected.
4. **Full pairwise homology & cross-dimer check against ALL previously chosen primers:** For every `ex` in `existing_seqs`:
   * **Homology:** No shared 8-mer between `seq` and `ex`, and neither primer's 3' 5-mer may appear in the other (prevents mispriming onto another primer's handle in the single oPool).
   * **Cross-dimer:** No shared 8-mer between `seq` and `rev_comp(ex)`, and neither primer's 3' 5-mer may appear in the other's reverse complement.

---

## 6. Stage 4 — Full Oligo Assembly, Pricing & IDT Order Export (`assemble.py`)

[`src/gg_nnk/assemble.py`](src/gg_nnk/assemble.py) is intentionally straightforward and deterministic:

### 6.1 Oligo Construction (`attach_handles`, `build_full_oligo`, `assemble_oligos`)
1. `attach_handles` builds two lookup maps from `primer_df`:
   * `fwd_map[frag] -> handle_seq` (rows where `frag` is non-null)
   * `rev_map[(lib, muts)] -> handle_seq` (rows where `lib` is non-null)
2. `build_full_oligo` concatenates every oligo in exact 5'→3' order:
   ```python
   f"{h5}{gg_f}{spacer}{oh_5}{seq}{oh_3}{spacer}{gg_r}{h3}"
   ```
   Example (BsaI, spacer `"A"`, 20-nt handles, 48-nt `mut_seq`):
   `20 (h5) + 6 (GGTCTC) + 1 (A) + 4 (5'-oh) + 48 (mut_seq) + 4 (3'-oh) + 1 (A) + 6 (GAGACC) + 20 (h3) = 110 nt`.
3. Validates that `len(spacer) == spec.spacer_len` (1 nt for BsaI/BsmBI/Esp3I).

### 6.2 Piecewise IDT oPool Pricing (`calculate_idt_opool_cost` & `compare_pooling_costs`)
Two built-in `PricingSchedule` presets (`idt_uc` academic discount and `idt_standard` list pricing) model IDT's piecewise tier structure:
* Flat minimum fee up to `3,300` total bases (`$118.75` UC / `$125.00` standard).
* Marginal per-base rate across tiers: `3,301–50,000` (`$0.019` / `$0.038`), `50,001–100,000` (`$0.0125` / `$0.025`), `100,001+` (`$0.0065` / `$0.013`).
* Standard desalted primer cost: `$0.14/nt` UC / `$0.25/nt` standard.
* `compare_pooling_costs` computes the total single-pool cost (`oPool + 2D primers`) and compares it against ordering a separate oPool for each `(library, n_mut_codons)` group (where each small sub-pool hits IDT's flat minimum fee).

### 6.3 Order Export (`export_order_files`)
Writes three synchronized files to `out_dir`:
* `oligo_df.csv`: Full metadata table (`library`, `frag`, `mut_seq`, `n_mut_codons`, `mut_codons`, `5'-oh`, `3'-oh`, `ref_start_nt`, `5'-handle`, `3'-handle`, `full_oligo`, `oligo_length`).
* `primers.csv`: 2D primer order sheet (`primer_name`, `primer_seq`, `tm`, `handle_seq`, `frag`, `lib`, `muts`).
* `idt_oligo_order.xlsx`: Direct-upload IDT oPool Excel sheet with exact columns `Pool name` and `Sequence`.

---

## 7. Stage 5 — In Silico Golden Gate Assembly & Pre-Order Verification (`validate.py`)

[`src/gg_nnk/validate.py`](src/gg_nnk/validate.py) acts as the **hard pre-order safety gate** (`gg-nnk verify`). Never order oligos until `report.passed == True` (`len(errors) == 0`).

### 7.1 In Silico Digestion of Circular Acceptor Vectors (`digest_acceptor_vector`)
**The circularity trick:** A circular plasmid stored in a linear GenBank file might have a BsaI site or its backbone spanning the origin (`index 0`). To handle origin wrap-around cleanly without messy edge cases, `digest_acceptor_vector` concatenates `doubled = seq + seq`:
1. Finds all occurrences of `site_f` (`GGTCTC`) and `site_r` (`GAGACC`) with start index `< n`. Requires **exactly 1** forward and **1** reverse site (convergent cloning cassette flanking a stuffer).
2. Extracts the two backbone overhangs:
   * Upstream `site_r` at `pos_r` cuts upstream (`5'` of `site_r`): `oh5_start = (pos_r - sp - 4) % n` → `vec_5p_oh`.
   * Downstream `site_f` at `pos_f` cuts downstream (`3'` of `site_f`): `oh3_start = (pos_f + 6 + sp) % n` → `vec_3p_oh`.
3. Extracts the plasmid backbone running clockwise around the circle from `oh3_start + 4` back to `oh5_start`.

### 7.2 In Silico Oligo Digestion & Overhang-Chained Ligation (`digest_oligo`, `assemble_sublibrary_insilico`)
For every WT oligo (`n_mut_codons == 0`) in a sub-library:
1. `digest_oligo` locates the outer `site_f` (`seq.find`) and `site_r` (`seq.rfind`), steps inward by `spacer_len`, and slices out `(oh_5, core_seq, oh_3)`.
2. `assemble_sublibrary_insilico` builds a dictionary `pieces[oh_5] = (core, oh_3, frag_id)` (raising an error on any duplicate 5' overhang).
3. **Graph walk:** Starts at `cur_oh = vec_5p_oh` and repeatedly looks up `pieces[cur_oh]` until `cur_oh == vec_3p_oh`:
   * Prepends `cur_oh` before every fragment *after* fragment 1 (reconstructing the internal 4-nt junction sequences inside the CDS, while keeping `vec_5p_oh` and `vec_3p_oh` outside the CDS).
   * Detects circular mis-ligation loops (`cur_oh in visited`), broken chains (`cur_oh not in pieces`), or un-incorporated orphan fragments (`len(frag_order) != len(pieces)`).
4. Re-scores the resulting overhang chain with Pryor 2020 (`score_overhang_set`).
5. If an acceptor vector was provided, stitches `backbone + vec_5p_oh + assembled_cds + vec_3p_oh` into a full circular plasmid! (In `tests/test_validate_and_simulate.py`, this exact function reconstructs the 7,662 bp `pJOG417-CEN_stop_AVR-PikD.gb` reference plasmid **100% base-for-base**, checked via `circular_sequences_equal`.)

### 7.3 The Six Automated Checks in `verify_library`

| # | Check Name | Severity | What It Verifies |
|---|---|---|---|
| 1 | `order_file` / `order_consistency` | **Error** | `idt_oligo_order.xlsx` exists and its `Sequence` column matches `oligo_df["full_oligo"]` row-for-row. |
| 2 | `oligo_length` | **Error** (`>350 nt`) / **Warning** (`>150 nt`) | Hard IDT oPool synthesis limit (350 nt) and low-deletion-rate threshold (150 nt). |
| 3 | `primer_orthogonality` & `primer_specificity` | **Error** | Every primer passes full `check_orthogonality` against all other primers, the coding template (`forbidden_templates=[ref_u]`, catching internal 9-mer and 3' 6-mer mispriming even on hand-edited or externally supplied primer sheets), and Type IIS enzyme sites; every Fwd handle matches **only** its target `frag` in `oligo_df`, and every Rev handle matches **only** its target `(library, n_mut_codons)` pair. |
| 4 | `vector_overhang` / `insilico_assembly` / `ligase_fidelity` | **Error** (mismatch/broken) / **Warning** (`<90%` fid) | Acceptor vector overhangs match `design.yaml`; every sub-library's WT oligos digest and ligate into an exact base-for-base match to `ref_seq`. |
| 5 | `mutant_alignment` | **Error** | Every single oligo in `oligo_df` digests cleanly to `(5'-oh, mut_seq, 3'-oh)`, uses valid IUPAC bases, and differs from `ref_seq` at **exactly** `n_mut_codons` distinct codons. |
| 6 | `type_iis_wt` / `type_iis_nnk` | **Error** (WT) / **Warning** (NNK) | Calls `scan_type_iis_hazards` to flag WT internal sites (fatal) and probabilistic NNK-induced sites (reviewable warning with silent-swap suggestions). |

---

## 8. Stage 6 — Vectorized Monte Carlo Assembly & Sequencing Simulation (`simulate.py`)

[`src/gg_nnk/simulate.py`](src/gg_nnk/simulate.py) contains **two** core pieces:
1. `simulate_library`: Pre-order Monte Carlo simulation of Golden Gate assembly, transformation bottlenecking, and sequencing.
2. `summarize_variant_counts`: The **single shared variant classification & metrics engine** used identically by `simulate.py`, `qc.py`, and `paper/analysis/eppcr_models.py`.

### 8.1 How `simulate_library` Works Step-by-Step

Given `oligo_df`, `ref_seq`, `ratios = (w_0, w_1, w_2)` (e.g. `60:20:20`), `n_transformants`, and `n_reads`:

1. **Allocate transformants across sub-libraries:** Draws `lib_transformants ~ Multinomial(n_transformants, lib_w)`. By default `lib_w` is equimolar (`1/L` per sub-library), or you can pass skewed weights like `[0.65, 0.175, 0.175]` to simulate unequal sub-library pooling and observe periodic Golden Gate junction dips!
2. **Assemble each fragment independently across `n_t` clones:**
   * Normalizes `(w_0, w_1, w_2)` over the mutation tiers actually present for that fragment (for example, a constant conserved fragment in a targeted LRR design only has `tier 0`, so it always draws WT).
   * Draws a mutation tier `t` for every clone (`chosen_tiers`).
   * Within each tier `t`, uniformly picks one of the template oligos (e.g., 1 of the 16 single-mutant oligos or 1 of the 120 double-mutant oligos).
   * **Fast vectorized degenerate-base expansion (`_sample_degenerate_sequences`):** Converts all selected oligo templates into a 2D NumPy `uint8` ASCII byte matrix `(n_samples, frag_len)`. For each IUPAC ambiguity code (`N`, `K`, etc.), finds all matching cells via a boolean mask and fills them in one vectorized `rng.integers` call — expanding 50,000 fragments in milliseconds!
   * Appends each fragment's internal `3'-oh` (except after the final fragment) and stitches all fragments into `n_t` assembled CDS strings.
3. **Optional synthesis deletion noise (`p_del_per_nt`):** If `p_del_per_nt > 0`, draws `n_dels ~ Binomial(len(cds), p_del_per_nt)` per clone and deletes that many random nucleotides (modeling unmodified oPool single-base synthesis deletions).
4. **Sequencing readout:** Samples `n_reads` clones **with replacement** from the `n_transformants` assembled pool into a `Counter[nt_seq -> count]` and passes it to `summarize_variant_counts`.

> **Intuitive sanity check on edit distance:** With `F = 6` fragments mixed at `60% WT : 20% 1-mut : 20% 2-mut`, the expected number of NNK codons per full-length clone is $6 \times (0.60 \times 0 + 0.20 \times 1 + 0.20 \times 2) = 6 \times 0.60 = 3.60$ NNK codons. Because ~5% of NNK codons are synonymous with WT (and 1/32 are `TAG` stops), the expected amino acid edit distance is $\approx 3.40$ AA mutations/clone — matching our empirical AVR-Pik library (`3.35` AA mutations/clone)!

### 8.2 The Shared Metrics Engine (`summarize_variant_counts`)

Every unique `nt_seq` with count `cnt_i` is classified into **one of 6 mutually exclusive fates**:

1. **`ambiguous_N`**: Contains `N` or any non-`ACGT` character.
2. **`frameshift_indel`**: `len(seq_u) != ref_len` (any insertion or deletion, whether 1 nt or 111 nt).
3. Otherwise (`len == ref_len`, pure `ACGT`), it is a **full-length read** and is assigned to its **closest wild-type reference** by nucleotide Hamming distance (enabling pooled multi-allele libraries like `AVR-PikA + AVR-PikD`, where a mutant derived from `AVR-PikA` is compared against `AVR-PikA` rather than spuriously calling the 3 WT allele differences as mutations!):
   * **`wt`**: `n_nt_muts == 0`
   * **`synonymous`**: `n_nt_muts > 0` and `n_aa_muts == 0`
   * **`premature_stop`**: `n_aa_muts > 0` and `"*" in aa_seq`
   * **`missense`**: `n_aa_muts > 0` and no stop codon (**productive variants!**)

At the same time, it accumulates:
* `aa_counts` (`L_aa × 21`): Counts every amino-acid substitution observed across **all** full-length reads (including mutations inside multi-mutant clones).
* `single_aa_counts` (`L_aa × 21`): Counts substitutions observed **strictly in single-AA mutants** (`n_aa_muts == 1`).
* `pos_mut_rate` (`L_aa`): Fraction of full-length reads carrying an AA mutation at each position `1..L_aa`.
* `nt_spectrum` (`4 × 4`): Nucleotide substitution matrix (`WT base -> Mut base`) and **Ts/Tv ratio** (`(A↔G + C↔T) / transversions`, where an unbiased NNK library has `Ts/Tv ≈ 0.49` while oxo-dNTP epPCR has `Ts/Tv ≈ 13.9`).
* **Per-site Shannon entropy ($H$) and Effective AA Alphabet ($N_{\text{eff}}$):**
  For each position $i \in \{1, \dots, L_{\text{aa}}\}$, let $c_{i,a}$ be the observed count of each of the 19 non-WT sense amino acids $a$ across all reads, with $p_{i,a} = c_{i,a} / \sum_{b} c_{i,b}$:
  $$H_i = -\sum_{a : p_{i,a} > 0} p_{i,a} \log_2 p_{i,a} \quad (\text{bits}), \qquad \bar{H} = \frac{1}{L_{\text{aa}}} \sum_{i=1}^{L_{\text{aa}}} H_i, \qquad N_{\text{eff}} = 2^{\bar{H}}$$
  * **Intuition:** $N_{\text{eff}}$ is the **Hill number of order 1** — the number of *equally frequent* amino acids that would have the same Shannon entropy as your library. An ideal uniform library has $N_{\text{eff}} = 19.0$; NNK achieves $N_{\text{eff}} = 17.1$ theoretically (`16.25` empirically on AVR-Pik); GeneMorph II epPCR achieves $N_{\text{eff}} \approx 5.0$; oxo-dNTP epPCR achieves $N_{\text{eff}} \approx 2.4$.

---

## 9. Stage 7 — Empirical Paired-End Amplicon-EZ Merging & Multi-Allele QC (`qc.py`)

[`src/gg_nnk/qc.py`](src/gg_nnk/qc.py) is a **zero-external-binary, pure-Python** FASTQ analyzer designed specifically for overlapping paired-end amplicon sequencing (e.g., Azenta/Genewiz Amplicon-EZ 2×250 bp).

### 9.1 Paired-End Merging (`merge_paired_read`)

Given `R1` (`r1_seq`, `r1_qual`) and `R2` (`r2_seq`, `r2_qual`):

1. **Orient R2 to the top strand:**
   ```python
   s2 = rev_comp(r2_seq.upper())
   q2 = r2_qual[::-1]   # quality string reverses WITHOUT complementing!
   ```
2. **Fast 12-mer offset voting:**
   * Indexes **every** 12-mer in `s2` (`step = 1`, skipping any 12-mer containing `N`) into a dict `s2_index[kmer] = j`.
   * Probes `s1` every **4 bp** (`step = 4`) and votes for `offset = i - j`.
   * **Why `step=1` on `s2` and `step=4` on `s1`?** Indexing every position of `s2` ensures that *any* true alignment offset (regardless of `offset % 4`) matches on every 4th base of `s1`, giving ~4× faster probing than full step-1 while losing zero sensitivity across any ~100–250 bp overlap!
3. **Verify top 2 candidate offsets:** For the 2 most-voted offsets, computes the exact overlap span `(ov_start_1, ov_start_2, ov_len)`. Rejects if `ov_len < min_overlap` (default `20` bp) or mismatch fraction `> max_mismatch_rate` (default `0.20`). Picks the offset maximizing `ov_len * (1 - mm_rate)`.
4. **Phred+33 Q-score-weighted consensus calling:** Across every overlapping position, converts ASCII quality chars via `p = ord(q) - 33`:
   * **R1 and R2 agree (`b1 == b2`):** Keep base, boost consensus quality to `min(41, p1 + p2)` (independent reads reinforce confidence).
   * **One read is `N`:** Take the non-`N` read and its quality score.
   * **R1 and R2 disagree (`b1 != b2`):**
     * If `p1 > p2`: take `b1` **only if** `p1 >= min_consensus_q` (default `20`), else call `"N"`; assign reduced quality `p1 - p2`.
     * Symmetric if `p2 > p1`.
     * Exact tie (`p1 == p2`): call `"N"` with quality `0`.
5. Concatenates `prefix + consensus_overlap + suffix` and computes `mean_q` across the merged read.

### 9.2 Quality Filtering, Fuzzy Flank Extraction & Summarization (`analyze_amplicon_fastq`)

Streams R1 and R2 line-by-line (4 lines per FASTQ record, supporting both plain `.fastq` and `.fastq.gz` without loading the file into RAM):
1. Merges the pair → rejects if unmerged.
2. Checks `mean_q >= min_mean_q` (default `25.0`) → rejects if low quality.
3. Locates the 5' flanking anchor (`flank_5p`) and then searches **after** `cds_start` for `flank_3p` using `_find_anchor`:
   * Checks exact `str.find()` first (fast path, ~98% of reads).
   * Falls back to a Hamming scan allowing up to `max_flank_mismatches=1` (recovers valid reads with a single sequencing error in the 9–10 bp flanking vector anchor without discarding them!).
4. Extracts the exact CDS between `flank_5p` and `flank_3p`, increments `cds_counts[cds] += 1`, and hands `cds_counts` directly to **`summarize_variant_counts`** — guaranteeing 1-to-1 apples-to-apples comparison between simulated and empirical QC!

---

## 10. Stage 8 — Diagnostic Plotting (`plots.py`) & CLI Orchestration (`cli.py`)

### 10.1 Unified Plotting Engine (`plots.py`)
Every plotting function in [`src/gg_nnk/plots.py`](src/gg_nnk/plots.py) consumes a `LibrarySummary` (so the exact same plot functions work identically on `simulate_library` outputs, `analyze_amplicon_fastq` outputs, and epPCR simulations):

* `plot_mutation_heatmap`: `21 × L_aa` `log10(count + 1)` heatmap with white dots marking WT residues (and optional `use_single_muts_only=True`).
* `plot_positional_coverage`: Per-residue mutation frequency bar plot with dashed mean line and optional downward triangle markers (`v`) showing the exact nucleotide midpoints of L1/L2/L3 Golden Gate junctions (`(cursor + 2.0) / 3.0 + 0.5`).
* `plot_edit_distance_hist`: Grouped histogram of amino-acid edit distance (`k = 0..max_k`) supporting single or multi-library overlays (e.g., Simulated vs. Observed).
* `plot_variant_fate_breakdown`: Stacked 100% horizontal bar chart of variant fates (`missense`, `wt`, `synonymous`, `premature_stop`, `frameshift_indel`, `ambiguous_N`).
* `plot_nt_spectrum`: 12-channel nucleotide substitution spectrum separated into **Transitions** (left 4 bars) and **Transversions** (right 8 bars), annotated with Ts/Tv ratio.
* `plot_library_dashboard`: Combines the top 4 diagnostic plots into a single 14×10.5" figure automatically saved by `gg-nnk simulate` and `gg-nnk qc`.

### 10.2 CLI Orchestration (`cli.py`)
[`src/gg_nnk/cli.py`](src/gg_nnk/cli.py) uses standard-library `argparse` (zero extra CLI dependencies) with five subcommands (`plan`, `build`, `verify`, `simulate`, `qc`). Every subcommand supports `--json` so automated pipelines and AI agents can parse structured outputs deterministically, and `verify` returns exit code `1` whenever `report.passed` is `False` (CI-friendly).

---

## 11. Audit Notes: Subtle Edge Cases & Deliberate Design Choices

When auditing the codebase or writing the Methods section, keep these subtle behaviors in mind:

1. **`verify_library` primer orthogonality & template-mispriming defense in depth:**
   * Both during generation (`handles.py:generate_primer_dataframe`) and during verification (`validate.py:verify_library`), every primer is strictly screened via `check_orthogonality(..., forbidden_templates=[ref_u], enzyme_spec=spec)` against self-complementarity, Type IIS junction creation, pairwise homology/cross-dimers, and template mispriming (internal 9-mer or 3' 6-mer on either strand of `ref_seq`).
   * Because `verify_library` enforces `forbidden_templates=[ref_u]` independently of generation, even externally supplied or hand-edited `primers.csv` files (such as our archived v1 experimental primers) will immediately fail pre-order QC if any primer misprimes onto the coding template. If you pool additional polymorphic alleles beyond `ref_seq`, pass them via `extra_forbidden_seqs` when generating handles.
2. **Multi-allele libraries (`summarize_variant_counts`):**
   * Each read is assigned to its closest WT reference (`AVR-PikD`, `AVR-PikA L1/L3`, `AVR-PikA L2`) for computing `n_nt_muts`, `n_aa_muts`, and `mut_positions`.
   * Completeness (`possible_single_aa_subs = 19 * L_aa`) and `missing_aa_subs` are evaluated against `primary_ref_name` (the first reference listed). On polymorphic sites between two pooled alleles (e.g., AVR-PikA vs. D), a WT allele B read contributes 0 mutations against allele B, while an NNK mutant of allele B mutating to allele A's WT residue *does* count as an observed substitution relative to allele B.
3. **Sub-library `is_constant` fragments in targeted mode:**
   * In targeted designs (like our 429-aa XA21 LRR example), if a conserved region between mutable clusters happens to contain zero mutable codons, `generate_mutant_fragments` automatically emits only a single WT oligo (`n_mut_codons = 0`) for that fragment, and `simulate_library` automatically sets its WT draw probability to `1.0` — no special user configuration needed.
4. **External vector overhangs are NOT included in `ref_seq`:**
   * `design.yaml` expects `sequence` to be the **exact in-frame CDS** (divisible by 3) lying *between* `vector_5p_oh` and `vector_3p_oh`. For example, in `examples/avr_pik/design.yaml`, `vector_5p_oh = AATG` provides the upstream start codon on `pJOG417-CEN_stop.gb`, so `avr-pikd.fasta` begins at codon 2 (the first residue after the `AATG` junction). Always verify your plasmid junction with `gg-nnk verify` + `acceptor_vector` before ordering!
5. **Reproducibility:**
   * Both `generate_primer_dataframe` (`seed=42`) and `simulate_library` (`seed=42`) use isolated local PRNG instances (`random.Random(seed)` / `np.random.default_rng(seed)`), so runs never mutate global random state and produce bit-identical primer sets and simulation tables across machines.
6. **Test coverage (`tests/`):**
   * All critical invariants are locked down by 15 automated `pytest` tests (`tests/test_design.py`, `test_handles.py`, `test_mutate.py`, `test_qc.py`, `test_validate_and_simulate.py`), including exact base-for-base circular reconstruction of the 7,662 bp `pJOG417-CEN_stop_AVR-PikD.gb` plasmid, repetitive LRR coordinate resolution, NNK-induced BsaI detection, pairwise cross-dimer rejection, template-mispriming rejection in `verify_library`, and multi-allele Amplicon-EZ merging.
