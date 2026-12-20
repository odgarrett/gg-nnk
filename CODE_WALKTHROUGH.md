# GG-NNK Code Walkthrough & Audit Guide

This guide walks through the **`gg-nnk`** package (`src/gg_nnk/`) in the exact order a library moves from a `design.yaml` settings file to an IDT order sheet, pre-order checks, assembly simulation, and Amplicon-EZ sequencing QC.

It is written for a biologist with intermediate Python experience who wants to **follow every calculation, coordinate rule, threshold, and assumption** before ordering oligos or describing the tool in a paper.

> **Looking for the manuscript-specific benchmark, technoeconomic, or indel-forensics code?** See [`paper/PAPER_CODE_WALKTHROUGH.md`](paper/PAPER_CODE_WALKTHROUGH.md) for the companion guide covering `paper/analysis/` (`info_density.py`, `eppcr_models.py`, `technoeconomic.py`, `indel_forensics.py`, `v1_qc_audit.py`, and `build_figures.py`).

---

## Contents

* [Overview of the Workflow](#overview-of-the-workflow)
* [Settings, Genetic Code & Coordinate Rules (`models.py`)](#settings-genetic-code--coordinate-rules-modelspy)
* [Fragment Splitting, Staggering & Overhang Selection (`design.py`)](#fragment-splitting-staggering--overhang-selection-designpy)
* [Mutant Fragment Generation & Type IIS Cut-Site Scanning (`mutate.py`)](#mutant-fragment-generation--type-iis-cut-site-scanning-mutatepy)
* [2D Orthogonal Primer Design (`handles.py`)](#2d-orthogonal-primer-design-handlespy)
* [Oligo Assembly, IDT Pricing & Order Export (`assemble.py`)](#oligo-assembly-idt-pricing--order-export-assemblepy)
* [In Silico Golden Gate Assembly & Pre-Order Checks (`validate.py`)](#in-silico-golden-gate-assembly--pre-order-checks-validatepy)
* [Assembly & Sequencing Simulation (`simulate.py`)](#assembly--sequencing-simulation-simulatepy)
* [Amplicon-EZ Paired-End Merging & Multi-Allele QC (`qc.py`)](#amplicon-ez-paired-end-merging--multi-allele-qc-qcpy)
* [Diagnostic Plots (`plots.py`) & Command-Line Tool (`cli.py`)](#diagnostic-plots-plotspy--command-line-tool-clipy)
* [Key Subtle Details to Keep in Mind](#key-subtle-details-to-keep-in-mind)

---

## Overview of the Workflow

`gg-nnk` is split into **9 focused Python files** inside `src/gg_nnk/`, one per job. The manuscript scripts in `paper/` import `gg_nnk`, never the reverse — `src/gg_nnk/` contains no gene- or study-specific hardcoding.

```mermaid
flowchart TD
    YAML["design.yaml + CDS FASTA/GB + Acceptor Vector GB"] --> M["models.py<br/>Settings, enzyme presets, DNA helpers"]
    M --> D["design.py<br/>plan_fragments (Pryor 2020 overhang search)"]
    D -->|"fragments_df (library, frag, mut_seq, 5'-oh, 3'-oh)"| MU["mutate.py<br/>generate_mutant_fragments (0/1/2 NNK combos)"]
    MU -->|"mut_df (+ n_mut_codons, mut_codons, ref_start_nt)"| H["handles.py<br/>generate_primer_dataframe (2D orthogonal primers)"]
    MU --> A["assemble.py<br/>assemble_oligos + IDT pricing + Excel export"]
    H -->|"primer_df (F fwd + L*M rev)"| A
    A -->|"oligo_df.csv, primers.csv, idt_oligo_order.xlsx"| V["validate.py<br/>verify_library (in silico GG, Type IIS, primer QC)"]
    A --> S["simulate.py<br/>simulate_library (assembly + sequencing simulation)"]
    FQ["Amplicon-EZ R1/R2 FASTQ.gz"] --> Q["qc.py<br/>analyze_amplicon_fastq (Q-weighted merge + flanks)"]
    S -->|"shared summarize_variant_counts()"| SUM["LibrarySummary"]
    Q -->|"shared summarize_variant_counts()"| SUM
    SUM --> P["plots.py<br/>plot_library_dashboard (4-panel diagnostics)"]
```

### The Five Command-Line Subcommands (`cli.py`)

Each `gg-nnk` subcommand runs one stage of the workflow:

| Command | Files Called | Main Output |
|---|---|---|
| `gg-nnk plan` | `models` → `design` | `fragments.csv` |
| `gg-nnk build` | `models` → `design` → `mutate` → `handles` → `assemble` | `oligo_df.csv`, `primers.csv`, `idt_oligo_order.xlsx`, `fragments.csv`, `cost_summary.json` |
| `gg-nnk verify` | `models` → `validate` (`design`, `handles`, `mutate`, `assemble`) | `qc_report.json` (returns exit code `0` on pass, `1` on errors) |
| `gg-nnk simulate` | `models` → `simulate` → `plots` | `simulated_variants.csv`, `simulation_metrics.json`, `simulation_dashboard.png` |
| `gg-nnk qc` | `qc` → `simulate` → `plots` | `variant_counts.csv.gz`, `aa_substitution_counts.csv`, `qc_metrics.json`, `qc_dashboard.png` |

---

## Settings, Genetic Code & Coordinate Rules (`models.py`)

Everything starts in [`src/gg_nnk/models.py`](src/gg_nnk/models.py).

### Genetic Code, IUPAC Bases & Core DNA Helpers
* `CODON_TABLE`: Standard 64-codon DNA → 1-letter amino acid lookup (`"*"` for `TAA`, `TAG`, `TGA`).
* `AA_ALPHABET`: Fixed 21-character order (`ACDEFGHIKLMNPQRSTVWY*`) used across all heatmaps and count tables.
* `IUPAC_BASES`: Maps each degenerate base symbol to its concrete bases — e.g., `"N" -> ("A", "C", "G", "T")`, `"K" -> ("G", "T")`.
* `rev_comp(seq)`: Fast reverse complement that works on **all** IUPAC ambiguity codes (so `rev_comp("NNK") == "MNN"`), not just `A/C/G/T`.
* `iupac_match_probability(degenerate_seq, target_seq)`: Given a degenerate window like `"NNKCTC"` and a concrete recognition site like `"GGTCTC"` (BsaI), checks base by base. If any target base is impossible under that IUPAC symbol, it immediately returns `0.0`. Otherwise it multiplies by `1 / len(allowed_bases)` at each base:
  $$\text{e.g., } P(\text{"NNKCTC"} = \text{"GGTCTC"}) = \frac{1}{4} \times \frac{1}{4} \times \frac{1}{2} \times 1 \times 1 \times 1 = \frac{1}{32} = 3.125\%$$
  This exact calculation measures what fraction of NNK oligos will accidentally create an internal restriction site.

### Type IIS Enzyme Presets (`EnzymeSpec` & `ENZYMES`)
Three enzymes are built in:
* **`BsaI`**: forward `GGTCTC`, reverse `GAGACC`, 1-nt spacer, 4-nt overhang, fidelity data `bsai_pryor2020.csv.gz`
* **`BsmBI`** and **`Esp3I`** (isoschizomers): forward `CGTCTC`, reverse `GAGACG`, 1-nt spacer, 4-nt overhang, fidelity data `bsmbi_pryor2020.csv.gz`

> **Biology reminder:** On the top strand, `GGTCTC(N)_1 / (NNNN)` cuts **1 nt downstream** of `GGTCTC`, exposing a 4-nt 5' overhang. On the right side of an oligo, `GAGACC` sits on the top strand (meaning `GGTCTC` is on the bottom strand pointing *inward* toward the insert), so it cuts 1 nt *upstream* of `GAGACC`, exposing the 3' overhang.

### `DesignConfig` & Coordinate Rules (Read Carefully!)
A common source of off-by-one bugs in mutagenesis scripts is mixing **1-indexed** biological numbering (residue 1 = first codon) with **0-indexed** Python indexing. `gg-nnk` keeps a clear boundary:

* **User-facing (YAML settings, CSV reports, plots):** **1-indexed** codons (`1 .. N_codons`).
* **Inside Python code:** **0-indexed** codons (`0 .. N_codons - 1`) and **0-indexed** nucleotide slices (`[3*c : 3*c + 3]`).

Three loader methods on `DesignConfig` handle reading inputs and converting coordinates:

* **`resolve_sequence()`**:
  * If `config.sequence` is raw DNA (`A/C/G/T`, length $\ge 12$), uses it directly.
  * Otherwise reads it as a file path relative to the folder containing `design.yaml` (`base_dir`) — so running `gg-nnk build examples/avr_pik/design.yaml` from any directory still locates `avr-pikd.fasta` beside the YAML file.
  * Supports `.fasta`/`.fa`/`.fna`, `.gb`/`.gbk`/`.genbank` (optionally extracting one annotated feature via `feature_label`), or plain text.
  * Raises an error if `len(seq)` is not divisible by 3.
* **`resolve_mutable_codons(n_codons)`**: Converts `mutable_sites` into a sorted list of **0-indexed** codon positions. Accepts four formats:
  * `"all"` (or omitted) → every codon `[0, 1, ..., n_codons - 1]`
  * A mask string of exact length `n_codons` using `.`/`-`/`0` (fixed) and `X`/`x`/`1` (mutable), e.g. `"..XX..X."`
  * A comma-separated string of 1-indexed codons/ranges, e.g. `"2-5,10,14-18"`
  * A YAML list of 1-indexed integers and/or `"start-end"` ranges (as in `examples/lrr_targeted/design.yaml`).
* **`resolve_codon_map(n_codons)`**: Maps each mutable codon to its degenerate codon (usually `"NNK"`, or a per-site dictionary if you want e.g. `"NDT"` at selected positions and `"NNK"` elsewhere).

---

## Fragment Splitting, Staggering & Overhang Selection (`design.py`)

[`src/gg_nnk/design.py`](src/gg_nnk/design.py) solves the trickiest design step: **where to split the coding sequence into oligo-sized fragments and which 4-nt Golden Gate overhangs to pick.**

### How Fragments and Overhangs Fit Together

Suppose a 276-nt coding sequence is divided into 6 fragments by 5 internal 4-nt overhangs at nucleotide starts $c_1, c_2, c_3, c_4, c_5$:

```text
Vector 5'-oh (AATG) — OUTSIDE CDS
  │
  ▼
[AATG]──[   Frag 1 mut_seq   ]──[OH1]──[   Frag 2 mut_seq   ]──[OH2]── ... ──[Frag 6 mut_seq]──[GCTT]
        0                   c1  c1..   c1+4                c2                                L   ▲
                                c1+4                                                             │
                                                                    Vector 3'-oh (GCTT) — OUTSIDE CDS
```

Notice two crucial rules in `_build_sublibrary_rows`:
* **External vector overhangs (`vec_5p_oh`, `vec_3p_oh`) sit *outside* `ref_seq`.** Fragment 1 begins at base `0` of the CDS, and the final fragment ends at base `L`. (When cloned into `pJOG417-CEN_stop.gb`, `AATG` provides the upstream start-codon junction and `GCTT` provides the downstream junction.)
* **Internal overhangs (`OH1`, `OH2`, ...) are *part of* the CDS (`ref_seq[c : c+4]`), NOT inside `mut_seq`.**
  * Fragment $f$'s mutable region is `mut_seq = ref_seq[start : end]`, where `start = c_{f-1} + 4` and `end = c_f`.
  * Because those 4 overhang bases must stay wild-type so T4 DNA ligase joins adjacent fragments cleanly, **any codon touching `[c, c+4)` cannot be mutated in that sub-library**.

### Why 3 Staggered Sub-Libraries Give 100% Single AND Pairwise Coverage

A 4-nt internal overhang touches **1 or 2 codons** (if `c % 3 == 0`, it spans one full codon plus 1 base of the next; if `c % 3 == 2`, it spans the last base of one codon plus one full codon). Those 1–2 codons are unmutable "blind spots" in Sub-library 1.

How many staggered sub-libraries do you need so that every single codon — **and every pair of codons $(i, j)$** — can be mutated together in at least one sub-library?
* With **2 staggered sub-libraries** (L1, L2): every single codon is covered in at least one sub-library. **However**, if codon $i$ sits on an L1 junction and codon $j$ sits on an L2 junction, **neither** L1 nor L2 can mutate both $i$ and $j$ together!
* With **3 staggered sub-libraries** (L1, L2, L3) whose junctions stay separated (`abs(p - u) >= 7 nt`): any codon $i$ falls on a junction in **at most 1** sub-library. So for **any** pair $(i, j)$, at most 1 sub-library blocks $i$ and at most 1 blocks $j$ — leaving **at least $3 - 2 = 1$ sub-library where both $i$ and $j$ can be mutated simultaneously!**

That is why `plan_fragments` defaults to `stagger = 3` (shifting fragment boundaries by `[0, +1/3, -1/3]` of a fragment length) for full-gene scans, and why `evaluate_fragment_plan_coverage` checks both `single_codon_coverage` and `pairwise_codon_coverage` across all pairs of mutable sites.

### Scoring Overhangs with Pryor et al. (2020) Ligation Data (`score_overhang_set`)

Bundled in `src/gg_nnk/data/` are the experimental $256 \times 256$ T4 DNA ligase overhang ligation count tables from Pryor et al. (*PLOS ONE*, 2020) for BsaI (`bsai_pryor2020.csv.gz`) and BsmBI/Esp3I (`bsmbi_pryor2020.csv.gz`). Each entry $M(a, b)$ is the measured ligation count between overhang $a$ and overhang $b$.

For a candidate set $S$ of $K$ overhangs in one Golden Gate tube (the 2 vector overhangs + $K-2$ internal overhangs):
* **Automatic rejections (score `0.0`):**
  * Any palindrome ($o = \text{rc}(o)$, e.g., `GATC`, `AATT`), which self-ligates head-to-head.
  * Any duplicate overhang or reverse-complement clash ($o_1 = o_2$ or $o_1 = \text{rc}(o_2)$).
* **All exposed ends in the reaction:** $P = S \cup \{\text{rc}(o) : o \in S\}$ ($2K$ distinct 4-mers floating in the tube).
* **Predicted assembly fidelity:**
  $$F(S) = \prod_{o \in S} \frac{M(o, \text{rc}(o)) + M(\text{rc}(o), o)}{\sum_{x \in P} \bigl[M(o, x) + M(\text{rc}(o), x)\bigr]}$$
  * **Intuition:** For each junction, the numerator is the count of correct Watson-Crick ligations, and the denominator is *all* ligations involving either end of that junction against *any* overhang present in the tube (correct + mismatch). Multiplying across all $K$ junctions gives the probability that an assembled plasmid has **zero** mis-ligations.
* **Ligation efficiency tie-breaker (`overhang_ligation_efficiency`):** Two overhang sets can both have `1.0000` fidelity (zero off-targets), yet one might use a slow-ligating overhang like `TTTT` or `AAAA`. Each overhang's on-target count $M(o, \text{rc}(o))$ is divided by the median across all non-palindromic overhangs (`eff_map`) and used as a tie-breaker to favor fast-ligating overhangs.
* **Fast lookup (`_load_fast_fidelity`):** Loads the table into a cached NumPy array once so evaluating candidate sets takes microseconds.

### Two Planning Modes & Top-K Overhang Search (`_beam_select_cuts`)

`plan_fragments(ref_seq, config)` first calculates the longest `mut_seq` that fits inside `max_oligo_length_nt`:
```python
fixed_overhead = 2 * (primer_len + len(site_f) + len(spacer) + overhang_len)
# Default: 2 * (20 + 6 + 1 + 4) = 62 nt
max_frag_nt = max(36, config.max_oligo_length_nt - fixed_overhead)
# Default: 160 - 62 = 98 nt
```

Then it chooses between two modes:

* **Targeted Conserved-Junction Mode (`_try_conserved_junction_plan`, used when `stagger` is `"auto"` or `1` and only selected codons are mutable):**
  * Marks every base belonging to a mutable codon as off-limits for junctions.
  * Finds all non-palindromic 4-nt cut sites sitting strictly inside conserved regions.
  * Tests fragment counts near `ceil(L / fragment_length_nt)` and searches across candidate cut windows near evenly spaced breakpoints (`_beam_select_cuts`).
  * If a single sub-library achieves `fidelity >= 0.85` (stopping early at `>= 0.96`) with `100%` single and pairwise coverage, it returns **`n_sublibraries = 1` (`mode = "targeted_conserved_junctions"`)** — cutting oligo synthesis and cloning cost by ~3×! (For example, our 429-aa XA21 LRR receptor compresses into 1 sub-library of 16 fragments at 99.62% fidelity for \$352.)
* **Full-Gene Staggered Mode (`staggered_3x`, or an explicit integer `stagger`):**
  * Picks `n_frags = max(2, round(L / fragment_length_nt))`, increasing `n_frags` if needed so fragments stay comfortably below `max_frag_nt`.
  * Builds each sub-library with phase shifts `[0, +1/3, -1/3]` (for 3 sub-libraries).
  * Excludes palindromes, any `protected_residues` listed in `design.yaml`, and any site within **7 nt** of a cut already placed in an earlier sub-library (`used_cut_zones`, relaxed to 5 nt only if a window would otherwise be empty). That 7-nt buffer guarantees no codon is blocked in two sub-libraries.
  * Searches candidate windows with `_beam_select_cuts` for each sub-library.

> **Why keep the top 60 partial combinations instead of picking one junction at a time?**
> Picking the single best overhang at junction 1, then junction 2, and so on can paint you into a corner at junction 5 if every remaining overhang there clashes with an earlier choice. Instead, `_beam_select_cuts` walks left to right while keeping the **top 60 partial overhang sets** (`beam_width=60`), ranked by `(round(fidelity, 5), min_ligation_efficiency)` at each step. This takes under 50 ms and reliably finds `1.0000`-fidelity overhang sets even for 15+ fragment assemblies.

---

## Mutant Fragment Generation & Type IIS Cut-Site Scanning (`mutate.py`)

[`src/gg_nnk/mutate.py`](src/gg_nnk/mutate.py) turns the wild-type `fragments_df` into every 0-mutant (WT), 1-mutant, and 2-mutant (up to `max_muts`) fragment sequence.

### Repeat-Safe Coordinate Mapping (`_resolve_fragment_positions`)
**Why not just search for each fragment with `ref_seq.find(mut_seq)`?**
On repetitive domains like **leucine-rich repeats (LRRs)** or zinc fingers, two repeats can occasionally share an identical short DNA stretch — `ref_seq.find()` would always match the *first* repeat and misnumber downstream codons.

Instead, `_resolve_fragment_positions` walks through each sub-library's fragments sequentially (`frag = 1, 2, ...`) with a running position pointer starting at `0`, advancing by `4` across each internal overhang (`5'-oh`) and checking that `ref_seq` matches at every step. It only falls back to `ref_seq.find()` if a user manually supplied a non-contiguous fragment table.

### In-Frame Combinatorial NNK Replacement (`generate_mutant_fragments`)
For each fragment `(start_pos, inner_seq)`:
* **Finds complete, in-frame mutable codons lying strictly inside `mut_seq`:**
  ```python
  for i in range(0, len(inner_seq) - 2):
      global_nt = start_pos + i
      if global_nt % 3 == 0:
          codon_idx = global_nt // 3
          if codon_idx in mutable_set:
              mutable_local.append((i, codon_idx))
  ```
  *Why `range(0, len(inner_seq) - 2)`?* Whenever an overhang splits a codon mid-triplet, `start_pos` is not a multiple of 3. The partial codon at the 5' edge fails `global_nt % 3 == 0` and is skipped, and any partial codon cut off at the 3' edge has `i > len(inner_seq) - 3` and is skipped. **Only intact 3-nt codons completely inside `mut_seq` are mutated.**
* **Always emits 1 wild-type row (`n_mut_codons = 0`)** so the WT pool can be amplified and mixed at any ratio (e.g., 60% WT).
* **Emits all $k = 1 \dots \text{max\_muts}$ combinations:** Uses `itertools.combinations` to replace each chosen triplet with `"NNK"` (or the site's custom degenerate codon). For example, a 16-codon fragment yields $1$ WT oligo, $16$ single-mutant oligos, and $\binom{16}{2} = 120$ double-mutant oligos.
* Stores `mut_codons` (1-indexed, e.g., `"12,19"`) and `ref_start_nt` so the verification step can audit every oligo's reading frame directly.

### WT & NNK-Induced Type IIS Cut-Site Scanning (`scan_type_iis_hazards`)
During Golden Gate assembly, any internal BsaI/BsmBI recognition site inside the coding insert will be cut and destroy that clone. Two types of hazards are checked:

* **Wild-type internal sites (`kind="wt_internal"`, fatal ERROR in `verify`):** Searches `ref_seq` for `site_f` (`GGTCTC`) and `site_r` (`GAGACC`).
* **NNK-induced probabilistic sites (`kind="nnk_induced"`, WARNING in `verify`):** Even if the WT gene has *zero* BsaI sites, placing `NNK` next to WT bases can spell `GGTCTC` or `GAGACC` in a fraction of oligos.
  * For every mutant fragment, slides a 6-nt window across `5'-oh + mut_seq + 3'-oh`.
  * Skips pure `ACGT` windows (already caught in the WT check) and evaluates `iupac_match_probability` on both `+` and `-` strands.
  * Deduplicates by `(global_nt, strand, win)` so 15 double-mutant oligos sharing the same single-codon hazard are only reported once.
  * Calls `_suggest_synonymous_fix()`, which tests every silent codon on adjacent **non-mutated** WT codons overlapping the 6-nt window and suggests the first silent swap that eliminates the site (e.g., *"Swap WT codon 89 (R: AGA -> CGT) to eliminate internal BsaI site."*).

> **Experimental confirmation:** In our AVR-Pik Amplicon-EZ dataset, `scan_type_iis_hazards` flagged codon `K88` (50% of NNK codons form `GAGACC`) — and in the sequencing data, the 4 substitutions that strictly create a BsaI site (`K88Q`, `K88M`, `K88E`, `K88W`) were depleted **2–5×** compared to the site median (Supplemental Fig. S1D & S2D).

---

## 2D Orthogonal Primer Design (`handles.py`)

[`src/gg_nnk/handles.py`](src/gg_nnk/handles.py) designs the **2D primer set** that allows all sub-pools to be ordered in a single IDT oPool.

### How the 2D Primer Matrix Works (and Why 3' Handles Are Reverse-Complemented)

To selectively PCR-amplify just one `(library = L, fragment = f, mutation_tier = m)` group from a single tube containing thousands of oligos:
* **Forward primer (`{prefix}F{f}_F`):** Shared across all sub-libraries and mutation tiers for fragment $f$. Because it matches the top strand at the 5' end of the oligo, its **5' handle equals the forward primer sequence**:
  $$\text{5'-handle} = \text{primer\_seq}_F$$
* **Reverse primer (`{prefix}L{L}M{m}_R`):** Shared across all fragments in sub-library $L$ at mutation tier $m$. Because a reverse primer anneals to the **top strand** at the 3' end of the oligo (oriented 5'→3' right-to-left), the **top-strand 3' handle must be the reverse complement of the reverse primer**:
  $$\text{3'-handle} = \text{rev\_comp}(\text{primer\_seq}_R)$$

```text
Top strand (ordered in IDT oPool):
5'──[ 5'-handle (= Fwd primer) ]──GGTCTC─A─[5'-oh][ mut_seq ][3'-oh]─A─GAGACC──[ 3'-handle (= rc(Rev primer)) ]──3'
     ──────────────────────────►                                                 ◄────────────────────────────
         Fwd primer (5'→3')                                                          Rev primer (3'←5')
```

**Why this saves money:** A 6-fragment, 3-sub-library, 3-tier (WT/1M/2M) library has $6 \times 3 \times 3 = 54$ sub-pools to amplify, yet needs only $6 + (3 \times 3) = 15$ primers.

### Offline Nearest-Neighbor $T_m$ Calculation (`calc_local_tm`)
* Uses Biopython's `Tm_NN` with **SantaLucia (1998) `DNA_NN4`** parameters and **Owczarzy et al. (2008) `saltcorr=7`** divalent Mg²⁺ + dNTP salt correction:
  * **Q5 mode (`polymerase="q5"`):** `Na=50 mM`, `Mg=2.0 mM`, `dNTPs=0.8 mM`, primer `500 nM`
  * **Taq / other:** `Na=50 mM`, `Mg=1.5 mM`, `dNTPs=0.8 mM`, primer `500 nM`
* Optional `tm_offset` lets you shift all calculated $T_m$ values if your bench $T_m$ calculator runs 1–2 °C higher or lower.
* Optional `tm_source="neb"` queries the live NEB $T_m$ Calculator API directly (with a 0.2 s pause between calls).

### Candidate Generation & $T_m$ Tuning (`generate_candidate_seq`, `optimize_primer`)
* `generate_candidate_seq(length=20, target_gc_count=10)` draws a random sequence with the exact target GC count, reserves one `G` or `C` as a 3' clamp (`seq[-1]`), rejects homopolymers of length $\ge 4$ (`AAAA`, `CCCC`, `GGGG`, `TTTT`), and rejects overly GC-rich 3' ends (`> 3` G/C bases in the last 5 nt).
* `optimize_primer` starts at 50% GC using a fixed random seed (so repeated runs produce the exact same primers), checks orthogonality, computes $T_m$, and nudges GC content down by 1 base if `tm > target_tm` or up by 1 base if `tm < target_tm` (within 25%–75% GC) until `|tm - target_tm| <= 0.5 °C`.

### The Four-Layer Orthogonality Filter (`check_orthogonality`)
Every candidate primer must pass **all four** checks before being accepted:

* **Self-complementarity (hairpins & homodimers):** Rejects any shared **8-mer** between `new_seq` and `rev_comp(new_seq)`, or if the primer's 3' **5-mer** matches anywhere in its own reverse complement.
* **Type IIS enzyme site safety (including handle–enzyme junctions):** Neither `site_f` (`GGTCTC`) nor `site_r` (`GAGACC`) may appear inside the handle, and joining `seq + site_f` or `site_r + rev_comp(seq)` cannot accidentally create an extra overlapping restriction site at the boundary.
* **Template mispriming check:** Scans both strands of `ref_seq` (and any `extra_forbidden_seqs` such as alternative alleles) and rejects any primer with an internal **9-mer** match or a 3' **6-mer** match to the coding sequence.
  * *Why this matters:* In the prototype v1 AVR-Pik library (built before this check existed), reverse primer `L1M0_R` had an exact 3' 6-mer (9/10-bp) match inside AVR-Pik at nt 221–231, creating a `-111 nt` cross-sublibrary chimera that accounted for **3.15% of all sequencing reads** (Supplemental Figs. S1 & S2).
* **Pairwise homology & cross-dimer check against every previously chosen primer:** For every earlier primer `ex`:
  * **Homology:** No shared 8-mer between `seq` and `ex`, and neither primer's 3' 5-mer may appear in the other (prevents cross-amplification of the wrong handle in the single oPool).
  * **Cross-dimer:** No shared 8-mer between `seq` and `rev_comp(ex)`, and neither primer's 3' 5-mer may appear in the other's reverse complement.

---

## Oligo Assembly, IDT Pricing & Order Export (`assemble.py`)

[`src/gg_nnk/assemble.py`](src/gg_nnk/assemble.py) stitches the pieces into full-length oligos, estimates IDT cost, and writes the order files:

* **Full oligo assembly (`attach_handles`, `build_full_oligo`, `assemble_oligos`):** Looks up `fwd_map[frag]` and `rev_map[(lib, muts)]` and concatenates every oligo in 5'→3' order:
  ```python
  f"{h5}{gg_f}{spacer}{oh_5}{seq}{oh_3}{spacer}{gg_r}{h3}"
  ```
  Example (BsaI, spacer `"A"`, 20-nt handles, 48-nt `mut_seq`):
  `20 (h5) + 6 (GGTCTC) + 1 (A) + 4 (5'-oh) + 48 (mut_seq) + 4 (3'-oh) + 1 (A) + 6 (GAGACC) + 20 (h3) = 110 nt`.
* **Piecewise IDT oPool pricing (`calculate_idt_opool_cost`, `compare_pooling_costs`):** Two presets (`idt_uc` academic discount and `idt_standard` list pricing) model IDT's tiered per-base pricing:
  * Flat minimum fee up to `3,300` total bases (`$118.75` academic / `$125.00` list).
  * Per-base rates: `3,301–50,000` (`$0.019` / `$0.038`), `50,001–100,000` (`$0.0125` / `$0.025`), `100,001+` (`$0.0065` / `$0.013`).
  * Standard desalted primers: `$0.14/nt` academic / `$0.25/nt` list.
  * `compare_pooling_costs` compares one combined oPool + 2D primers against ordering a separate oPool for every `(library, n_mut_codons)` group (where small pools repeatedly trigger IDT's flat minimum fee).
* **Order export (`export_order_files`):** Writes three synchronized files to `out_dir`:
  * `oligo_df.csv` — Complete oligo metadata table (`library`, `frag`, `mut_seq`, `n_mut_codons`, `mut_codons`, `5'-oh`, `3'-oh`, `ref_start_nt`, `5'-handle`, `3'-handle`, `full_oligo`, `oligo_length`).
  * `primers.csv` — 2D primer order sheet (`primer_name`, `primer_seq`, `tm`, `handle_seq`, `frag`, `lib`, `muts`).
  * `idt_oligo_order.xlsx` — Direct-upload IDT oPool Excel file (`Pool name` and `Sequence`).

---

## In Silico Golden Gate Assembly & Pre-Order Checks (`validate.py`)

[`src/gg_nnk/validate.py`](src/gg_nnk/validate.py) is the **pre-order safety check** (`gg-nnk verify`). Never order oligos until `report.passed == True` (`0` errors).

### Digesting a Circular Acceptor Plasmid (`digest_acceptor_vector`)
Because a circular plasmid saved in a linear GenBank file might have a BsaI site or backbone wrapping across position `0`, `digest_acceptor_vector` concatenates `doubled = seq + seq`:
* Finds all `site_f` (`GGTCTC`) and `site_r` (`GAGACC`) sites starting within the plasmid length `n`, requiring **exactly 1** forward and **1** reverse site flanking the stuffer cassette.
* Extracts the two backbone overhangs (`vec_5p_oh` upstream of `site_r`, `vec_3p_oh` downstream of `site_f`) and slices out the circular backbone running clockwise from `vec_3p_oh` back around to `vec_5p_oh`.

### Digesting Oligos & Assembling Each Sub-Library (`digest_oligo`, `assemble_sublibrary_insilico`)
For every WT oligo (`n_mut_codons == 0`) in a sub-library:
* `digest_oligo` finds the outer `site_f` and `site_r`, steps inward by the 1-nt spacer, and extracts `(oh_5, core_seq, oh_3)`.
* `assemble_sublibrary_insilico` maps each `oh_5 -> (core, oh_3, frag_id)` (failing on any duplicate 5' overhang).
* Starting from `cur_oh = vec_5p_oh`, it chains fragments end-to-end strictly by matching 4-nt overhangs until reaching `vec_3p_oh`, catching any circular mis-ligation loop, missing overhang, or leftover un-ligated fragment.
* Re-scores the overhang set with Pryor 2020 (`score_overhang_set`).
* If `acceptor_vector` was provided, stitches `backbone + vec_5p_oh + assembled_cds + vec_3p_oh` into a full circular plasmid. (In `tests/test_validate_and_simulate.py`, this reconstructs the 7,662 bp `pJOG417-CEN_stop_AVR-PikD.gb` plasmid **100% base-for-base**, checked with `circular_sequences_equal`.)

### Summary of All Pre-Order Checks in `verify_library`

| Check Name | Severity | What It Verifies |
|---|---|---|
| `order_file` / `order_consistency` | **Error** | `idt_oligo_order.xlsx` exists and its `Sequence` column matches `oligo_df["full_oligo"]` row-for-row. |
| `oligo_length` | **Error** (`>350 nt`) / **Warning** (`>150 nt`) | Hard IDT oPool synthesis limit (350 nt) and low-deletion-rate target (150 nt). |
| `primer_orthogonality` & `primer_specificity` | **Error** | Every primer passes `check_orthogonality` against all other primers, the coding template (`forbidden_templates=[ref_u]`, catching 9-mer / 3' 6-mer mispriming even on hand-edited primer sheets), and Type IIS sites; every Fwd handle matches **only** its target `frag`, and every Rev handle matches **only** its target `(library, n_mut_codons)`. |
| `vector_overhang` / `insilico_assembly` / `ligase_fidelity` | **Error** (mismatch/broken) / **Warning** (`<90%` fid) | Acceptor vector overhangs match `design.yaml`; every sub-library's WT oligos digest and ligate into an exact match to `ref_seq`. |
| `mutant_alignment` | **Error** | Every oligo in `oligo_df` digests cleanly to `(5'-oh, mut_seq, 3'-oh)`, uses valid IUPAC symbols, and differs from `ref_seq` at **exactly** `n_mut_codons` distinct codons. |
| `type_iis_wt` / `type_iis_nnk` | **Error** (WT) / **Warning** (NNK) | Calls `scan_type_iis_hazards` to flag WT internal sites (fatal) and probabilistic NNK-induced sites (reviewable warning with silent-swap suggestions). |

---

## Assembly & Sequencing Simulation (`simulate.py`)

[`src/gg_nnk/simulate.py`](src/gg_nnk/simulate.py) provides two core functions:
* `simulate_library`: Simulates Golden Gate fragment mixing, transformation bottlenecking, and sequencing before you order oligos.
* `summarize_variant_counts`: The **single shared variant classification & metrics engine** used identically by `simulate.py`, `qc.py`, and `paper/analysis/eppcr_models.py`.

### How `simulate_library` Works

Given `oligo_df`, `ref_seq`, `ratios = (w_0, w_1, w_2)` (e.g., `60:20:20`), `n_transformants`, and `n_reads`:

* **Splits transformants across sub-libraries:** Draws sub-library clone counts from a multinomial distribution (`1/L` per sub-library by default, or skewed weights like `[0.65, 0.175, 0.175]` to preview how unequal sub-library pooling causes periodic dips at Golden Gate junctions).
* **Assembles each fragment across `n_t` clones:**
  * Normalizes `(w_0, w_1, w_2)` over the mutation tiers available for that fragment (a conserved fragment with zero mutable sites only has WT, so it always draws WT).
  * Picks a mutation tier for each clone, then picks a random oligo within that tier.
  * **Fast degenerate-base expansion (`_sample_degenerate_sequences`):** Packs all chosen oligos into a 2D NumPy byte array and replaces every `N`, `K`, etc. with random concrete bases in bulk — expanding 50,000 fragments in milliseconds.
  * Joins fragments and internal `3'-oh` overhangs into full-length CDS strings.
* **Optional synthesis deletion noise (`p_del_per_nt`):** If `p_del_per_nt > 0`, deletes random bases per clone according to a binomial draw to model single-base oligo synthesis deletions.
* **Sequencing reads:** Samples `n_reads` clones with replacement from the `n_transformants` pool and passes the sequence counts to `summarize_variant_counts`.

> **Quick sanity check on mutation count:** With `F = 6` fragments mixed at `60% WT : 20% 1-mut : 20% 2-mut`, each clone carries an average of $6 \times (0.60 \times 0 + 0.20 \times 1 + 0.20 \times 2) = 3.60$ NNK codons. Because ~5% of NNK codons are silent and 1/32 are `TAG` stops, the expected amino acid mutation count is $\approx 3.40$ AA mutations/clone — right on top of our empirical AVR-Pik library (`3.35` AA mutations/clone).

### The Shared Variant Metrics Engine (`summarize_variant_counts`)

Every unique DNA sequence is placed into **one of 6 mutually exclusive categories**:

* **`ambiguous_N`**: Contains `N` or any non-`ACGT` character.
* **`frameshift_indel`**: Length differs from `ref_seq` (any insertion or deletion, from 1 nt to large skips).
* Otherwise (exact length, pure `ACGT`), the sequence is a **full-length read** and is matched to its **closest wild-type reference** by nucleotide mismatch count (supporting pooled multi-allele libraries like `AVR-PikA + AVR-PikD`, so an `AVR-PikA` clone is compared against `AVR-PikA` rather than falsely calling WT allele differences as mutations):
  * **`wt`**: `0` nucleotide mutations
  * **`synonymous`**: nucleotide mutations present, `0` amino acid mutations
  * **`premature_stop`**: amino acid mutations present and contains `"*"`
  * **`missense`**: amino acid mutations present and no stop codon (**productive variants**)

From those classified sequences, it computes:
* `aa_counts` (`L_aa × 21`): Counts every amino-acid substitution observed across **all** full-length reads (including multi-mutant clones).
* `single_aa_counts` (`L_aa × 21`): Counts substitutions seen **only in single-AA mutants** (`n_aa_muts == 1`).
* `pos_mut_rate` (`L_aa`): Fraction of full-length reads carrying an AA mutation at each residue `1..L_aa`.
* `nt_spectrum` (`4 × 4`): Nucleotide substitution matrix (`WT base -> Mut base`) and **Ts/Tv ratio** (unbiased NNK has `Ts/Tv ≈ 0.49`; oxo-dNTP epPCR has `Ts/Tv ≈ 13.9`).
* **Per-site Shannon entropy ($H$) and Effective AA Alphabet ($N_{\text{eff}}$):**
  At each position $i \in \{1, \dots, L_{\text{aa}}\}$, let $p_{i,a}$ be the fraction of non-WT missense reads showing amino acid $a$:
  $$H_i = -\sum_{a : p_{i,a} > 0} p_{i,a} \log_2 p_{i,a} \quad (\text{bits}), \qquad \bar{H} = \frac{1}{L_{\text{aa}}} \sum_{i=1}^{L_{\text{aa}}} H_i, \qquad N_{\text{eff}} = 2^{\bar{H}}$$
  * **Intuition:** $N_{\text{eff}}$ is the number of *equally frequent* amino acids that would give the same diversity as your library. An ideal uniform library has $N_{\text{eff}} = 19.0$; NNK reaches `17.1` theoretically (`16.25` empirically on AVR-Pik); GeneMorph II epPCR reaches `~5.0`; oxo-dNTP epPCR reaches `~2.4`.

---

## Amplicon-EZ Paired-End Merging & Multi-Allele QC (`qc.py`)

[`src/gg_nnk/qc.py`](src/gg_nnk/qc.py) is a **pure-Python** FASTQ analyzer (no external tools like PEAR or FLASH required) built for overlapping paired-end amplicon sequencing (e.g., Azenta/Genewiz Amplicon-EZ 2×250 bp).

### Paired-End Merging (`merge_paired_read`)

For each read pair `(R1, R2)`:
* **Reverse-complements R2** to match the top strand (`s2 = rev_comp(r2_seq)`, `q2 = r2_qual[::-1]` — quality scores reverse without complementing).
* **Finds the overlap via 12-mer offset voting:** Indexes every 12-mer in `s2` (step 1, skipping `N`) and probes `s1` every 4 bp (step 4), voting for alignment offset `i - j`. Indexing every base of `s2` guarantees that any true overlap hits on every 4th base of `s1`, running ~4× faster with zero loss of sensitivity.
* **Checks the top 2 candidate offsets:** Rejects overlaps shorter than `min_overlap = 20` bp or with mismatch rate `> 20%`, and picks the offset maximizing `overlap_length * (1 - mismatch_rate)`.
* **Quality-weighted consensus calling (Phred+33):** Across every overlapping base (`p = ord(q) - 33`):
  * **R1 and R2 agree:** Keep the base and boost quality to `min(41, p1 + p2)`.
  * **One read has `N`:** Take the non-`N` base and its quality score.
  * **R1 and R2 disagree:** Keep the higher-quality base **only if** its quality is `>= 20` (otherwise call `"N"`), with reduced quality `|p1 - p2|`. Exact ties become `"N"`.
* Stitches `prefix + consensus_overlap + suffix` and records `mean_q`.

### Quality Filtering, Flank Trimming & Summarization (`analyze_amplicon_fastq`)

Reads R1 and R2 line by line (supporting both `.fastq` and `.fastq.gz` with low memory use):
* Merges the pair (dropping unmerged pairs) and checks `mean_q >= 25.0`.
* Finds the 5' flanking anchor (`flank_5p`) and then searches downstream for `flank_3p` using `_find_anchor` — trying an exact match first (~98% of reads), then allowing up to `1` mismatch in the flanking anchor so a single sequencing error in the vector flank does not discard a good CDS read.
* Extracts the CDS between the flanks, counts identical sequences, and hands the counts straight to **`summarize_variant_counts`** — ensuring simulated and empirical QC metrics are calculated identically.

---

## Diagnostic Plots (`plots.py`) & Command-Line Tool (`cli.py`)

### Unified Plotting Functions (`plots.py`)
Every plotting function in [`src/gg_nnk/plots.py`](src/gg_nnk/plots.py) takes a `LibrarySummary` object, so the exact same plots work on `simulate_library` outputs, `analyze_amplicon_fastq` outputs, and epPCR simulations:

* `plot_mutation_heatmap`: `21 × L_aa` `log10(count + 1)` heatmap with white dots marking WT residues (and optional `use_single_muts_only=True`).
* `plot_positional_coverage`: Per-residue mutation rate bar chart with dashed mean line and optional triangle markers (`v`) marking L1/L2/L3 Golden Gate junction positions.
* `plot_edit_distance_hist`: Grouped amino-acid mutation-count histogram (`k = 0..max_k`) supporting single or overlaid libraries (e.g., Simulated vs. Observed).
* `plot_variant_fate_breakdown`: 100% stacked horizontal bar chart of variant fates (`missense`, `wt`, `synonymous`, `premature_stop`, `frameshift_indel`, `ambiguous_N`).
* `plot_nt_spectrum`: 12-channel nucleotide substitution plot grouped into **Transitions** (left 4 bars) and **Transversions** (right 8 bars) with the Ts/Tv ratio annotated.
* `plot_library_dashboard`: Combines the four main diagnostic plots into one figure automatically saved by `gg-nnk simulate` and `gg-nnk qc`.

### Command-Line Interface (`cli.py`)
[`src/gg_nnk/cli.py`](src/gg_nnk/cli.py) connects the five `gg-nnk` subcommands (`plan`, `build`, `verify`, `simulate`, `qc`) to the functions above using Python's built-in `argparse`. Every subcommand supports `--json`, and `verify` exits with status `1` if any errors are found so automated scripts stop before ordering.

---

## Key Subtle Details to Keep in Mind

* **Primers are screened for template mispriming twice (during design and again during verification):**
  Both `generate_primer_dataframe` (`handles.py`) and `verify_library` (`validate.py`) call `check_orthogonality(..., forbidden_templates=[ref_u], enzyme_spec=spec)` to block self-dimers, Type IIS junction sites, pairwise homology/cross-dimers, and internal 9-mer / 3' 6-mer binding to `ref_seq`. Checking again inside `verify_library` means even hand-edited or externally supplied `primers.csv` sheets (like our archived v1 experimental primers) will fail pre-order QC if any primer misprimes on the gene. If you pool additional polymorphic alleles beyond `ref_seq`, pass them via `extra_forbidden_seqs` when generating handles.
* **Multi-allele libraries (`summarize_variant_counts`):**
  Each read is compared against its closest WT allele (`AVR-PikD`, `AVR-PikA L1/L3`, `AVR-PikA L2`) when counting mutations. Total AA completeness (`19 * L_aa`) and `missing_aa_subs` are tallied against `primary_ref_name` (the first reference listed).
* **Constant fragments in targeted designs:**
  In targeted designs (such as our 429-aa XA21 LRR example), any conserved fragment containing zero mutable codons automatically produces only a single WT oligo (`n_mut_codons = 0`), and `simulate_library` automatically sets its WT draw probability to `1.0`.
* **External vector overhangs stay outside `ref_seq`:**
  `design.yaml` expects `sequence` to be the **exact in-frame CDS** (divisible by 3) sitting *between* `vector_5p_oh` and `vector_3p_oh`. In `examples/avr_pik/design.yaml`, `vector_5p_oh = AATG` supplies the upstream start codon on `pJOG417-CEN_stop.gb`, so `avr-pikd.fasta` begins at codon 2. Always confirm plasmid junctions with `gg-nnk verify` + `acceptor_vector` before ordering.
* **Reproducibility:**
  Both `generate_primer_dataframe` (`seed=42`) and `simulate_library` (`seed=42`) use dedicated random seeds so runs produce identical primer sets and simulation outputs across machines.
* **Automated tests (`tests/`):**
  15 `pytest` tests (`tests/test_design.py`, `test_handles.py`, `test_mutate.py`, `test_qc.py`, `test_validate_and_simulate.py`) lock down every critical behavior — including exact circular reconstruction of the 7,662 bp `pJOG417-CEN_stop_AVR-PikD.gb` plasmid, repeat-safe LRR coordinates, NNK-induced BsaI detection, pairwise cross-dimer rejection, template-mispriming rejection in `verify_library`, and multi-allele Amplicon-EZ merging.
