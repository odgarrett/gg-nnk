# GG-NNK Split-Screen Code Walkthrough (`src/gg_nnk/`)

This guide is designed to be read **side-by-side with the Python source files open in your editor**. Every file in `src/gg_nnk/` is walked through in the exact order data flows when you design, verify, simulate, and sequence a library — covering every class, function, loop, index calculation, and edge-case check with exact line numbers.

Rather than summarizing *what* the code does from afar, this walkthrough explains the **reasoning behind how each biological requirement was translated into Python** — why a specific data structure, coordinate rule, or check was written the way it was — so you can audit every line as if you wrote it yourself.

> **Companion guide for manuscript analyses:** Everything specific to the preprint benchmarks, epPCR simulations, technoeconomic model, indel forensics, and archived v1 order audit lives in [`paper/PAPER_CODE_WALKTHROUGH.md`](paper/PAPER_CODE_WALKTHROUGH.md).

---

## How the Package Is Organized

When you run `import gg_nnk` or invoke `gg-nnk` from the terminal, Python enters one of ten files under `src/gg_nnk/`:

```mermaid
flowchart TD
    INIT["__init__.py<br/>Public imports"]
    CLI["cli.py<br/>Command-line subcommands"] --> M["models.py<br/>Settings, genetic code, DNA helpers"]
    M --> D["design.py<br/>Fragment splitting & overhang selection"]
    D -->|"fragments_df"| MU["mutate.py<br/>Combinatorial NNK fragments & Type IIS scan"]
    MU -->|"mut_df"| H["handles.py<br/>2D orthogonal primer & handle design"]
    MU --> A["assemble.py<br/>Full oligo assembly, pricing & Excel export"]
    H -->|"primer_df"| A
    A -->|"oligo_df, primers, Excel"| V["validate.py<br/>In silico digestion, ligation & pre-order QC"]
    A --> S["simulate.py<br/>Assembly simulation & shared variant metrics"]
    FQ["Amplicon-EZ R1/R2 FASTQ.gz"] --> Q["qc.py<br/>Paired-end merging & flank extraction"]
    S -->|"LibrarySummary"| P["plots.py<br/>Diagnostic figures"]
    Q -->|"LibrarySummary"| P
```

Read the sections below with each corresponding file open in the other half of your screen.

---

## Package Entry Point: `src/gg_nnk/__init__.py`

Open [`src/gg_nnk/__init__.py`](src/gg_nnk/__init__.py).

**Lines 3–48 — Re-exporting the public API:**
Instead of making users remember which internal file holds each function (e.g., `from gg_nnk.mutate import generate_mutant_fragments`), `__init__.py` imports every user-facing class and function from the internal modules into the top-level package namespace. That way notebooks and scripts can simply write `from gg_nnk import plan_fragments, verify_library, simulate_library`.

**Lines 50–94 — Version and `__all__`:**
`__version__` records the package version, and `__all__` explicitly lists every symbol meant to be public (internal helpers prefixed with `_`, like `_beam_select_cuts` or `_resolve_fragment_positions`, are intentionally omitted so autocomplete stays clean).

---

## Settings, Genetic Code, and DNA Helpers: `src/gg_nnk/models.py`

Open [`src/gg_nnk/models.py`](src/gg_nnk/models.py). Every other module imports from `models.py`, and `models.py` imports from *none* of them — preventing circular imports and keeping shared biological definitions in one single place.

### Genetic Code, Degenerate Bases, and Sequence Helpers (Lines 15–89)

**Lines 15–52 — Static biological lookup tables (`CODON_TABLE`, `AA_ALPHABET`, `IUPAC_BASES`):**
* `CODON_TABLE` (lines 15–32) is a plain Python dictionary rather than calling Biopython's `Seq.translate()` inside hot loops. Why? When `qc.py` or `simulate.py` translates 50,000 sequencing reads, looking up 3-letter slices in a plain dictionary is ~10× faster than constructing a Biopython `Seq` object per read, and we keep full control over stop-codon representation (`"*"`) and unknown codons (`"X"`).
* `AA_ALPHABET` (line 34) fixes a single canonical 21-character row/column order (`A` through `Y`, ending with `*`) so heatmaps in `plots.py` and matrices in `simulate.py` can never accidentally disagree on which row index belongs to which amino acid.
* `IUPAC_BASES` (lines 36–52) maps every IUPAC ambiguity letter to a tuple of the concrete bases it represents (e.g., `"K": ("G", "T")`, `"N": ("A", "C", "G", "T")`). Using tuples instead of lists makes them immutable and slightly faster to iterate over.

**Lines 54–63 — Fast IUPAC-aware reverse complement (`_COMPLEMENT_TABLE`, `rev_comp`):**
A classic mistake when writing a quick `rev_comp` function is only mapping `A/C/G/T`, which silently fails on degenerate oligos containing `NNK` (where the reverse complement of `K` = `G/T` must be `M` = `C/A`). Lines 54–57 precompute a single character translation table via `str.maketrans` covering both uppercase and lowercase IUPAC letters. Line 62 then runs `seq.translate(_COMPLEMENT_TABLE)[::-1]`, which executes the character swap in compiled C inside Python and reverses the string in one slice — orders of magnitude faster than looping over characters in Python.

**Lines 65–75 — In-frame translation and synonymous codons (`translate_dna`, `synonymous_codons`):**
* `translate_dna` (lines 65–70) enforces `len(seq_u) % 3 == 0` up front (line 68) rather than silently truncating trailing bases like some bioinformatics tools do. Silent truncation hides frameshift bugs; crashing loudly catches them immediately. Line 70 steps through the string in jumps of 3 (`range(0, len(seq_u), 3)`) and falls back to `"X"` if a codon contains `N` or an ambiguous base.
* `synonymous_codons` (lines 73–75) scans `CODON_TABLE` for every triplet encoding a given amino acid. It is used in `mutate.py` when proposing silent WT codon swaps to break internal Type IIS sites.

**Lines 78–88 — Exact degenerate motif match probability (`iupac_match_probability`):**
Suppose a 6-nt window across an NNK codon and neighboring WT bases reads `"KAGACC"`, and we want to know what fraction of molecules in that oligo pool actually spell the reverse BsaI site `"GAGACC"`.
* Line 80 checks that the lengths match.
* Lines 82–87 start `prob = 1.0` and walk paired characters `(d_base, t_base)` with `zip`. At each position, `options = IUPAC_BASES.get(d_base)` retrieves the allowed bases. If `t_base` is not in `options`, the motif is impossible and we return `0.0` immediately (early exit saves work across thousands of windows). Otherwise, assuming equimolar hand-mixed / machine-mixed phosphoramidites at every degenerate position, each concrete choice occurs with probability `1 / len(options)`, so dividing `prob /= len(options)` multiplies the independent per-base probabilities cleanly.
* Check it by hand on `"KAGACC"` vs. `"GAGACC"`: position 0 (`K` → `G` out of `{G, T}`) divides by 2 (`0.5`); positions 1–5 are exact concrete matches (`÷ 1`). Result: `0.5` (50% of oligos at codon K88 are cleaved by BsaI!).

### Type IIS Enzyme Presets (Lines 91–137)

**Lines 91–128 — `EnzymeSpec` and `ENZYMES`:**
`@dataclass(frozen=True)` (line 91) turns `EnzymeSpec` into a lightweight read-only record so no downstream function can accidentally overwrite `BsaI`'s recognition sequence. Each preset stores:
* `site_f` (`GGTCTC`) and `site_r` (`GAGACC`, its reverse complement — stored explicitly so we never have to recompute it inside tight loops).
* `spacer_len` (`1` nt between recognition site and cut site) and `overhang_len` (`4` nt sticky end).
* `fidelity_file`: the filename inside `src/gg_nnk/data/` holding Pryor et al. (2020)'s empirical ligation counts for that enzyme (`BsmBI` and `Esp3I` are isoschizomers so both point to `bsmbi_pryor2020.csv.gz`).

**Lines 131–136 — Case-insensitive lookup (`get_enzyme`):**
Users inevitably type `"bsai"`, `"BsaI"`, or `"BsaI "` in YAML files. Comparing `key.lower() == name.strip().lower()` prevents frustrating typos while raising a clear list of supported enzymes if someone asks for an unbundled enzyme.

### Configuration Models and Input Parsers (Lines 139–292)

**Lines 139–178 — `PrimerConfig` and `DesignConfig`:**
All user settings live in two nested dataclasses (`PrimerConfig` for the `primers:` block, `DesignConfig` for everything else). Using `field(default_factory=...)` on lines 167 and 175 is a key Python best practice: mutable defaults like lists or sub-objects must never be assigned directly (`protected_residues: list[int] = []`) because Python would share the same list object across separate `DesignConfig` instances. `base_dir` (line 177) remembers the folder where `design.yaml` lives so relative paths inside the YAML work regardless of what directory you run the command from.

**Lines 179–204 — YAML I/O and path resolution (`from_yaml`, `to_yaml`, `resolve_path`):**
* `from_yaml` (lines 180–187) calls `Path(path).resolve()` to get an absolute path, loads YAML via `yaml.safe_load`, pops the nested `primers` dictionary out first so it can instantiate `PrimerConfig(**primers_raw)`, and then passes the remaining keys into `DesignConfig(..., base_dir=cfg_path.parent)`.
* `to_yaml` (lines 189–194) strips `base_dir` before writing so saved configs remain portable across computers.
* `resolve_path` (lines 196–203) checks whether a path is relative (`not p.is_absolute()`) and joins it to `self.base_dir` when present.

**Lines 205–242 — Loading the target CDS (`resolve_sequence`):**
Biologists supply sequences in many ways: pasted straight into YAML, as a FASTA file, as a GenBank plasmid with an annotated feature, or as a bare text file. `resolve_sequence` handles all four cleanly:
* Lines 212–214 strip whitespace and test `re.fullmatch(r"[ACGT]+", cleaned_inline) and len(cleaned_inline) >= 12`. If it is purely DNA bases of at least 4 codons, treat it as an inline sequence; otherwise treat it as a file path (lines 216–218).
* Lines 219–238 branch on file extension: FASTA uses `next(SeqIO.parse(..., "fasta"))`; GenBank uses `SeqIO.read(..., "genbank")`, and if `self.feature_label` is set (lines 225–234), searches `record.features` checking both `"label"` (SnapGene/Benchling convention) and `"gene"` qualifiers, then calls `matches[0].extract(record.seq)` — which automatically reverse-complements the feature if it sits on the minus strand!
* Lines 240–241 enforce the hard biological rule that the coding sequence must be a whole number of codons (`len(seq) % 3 == 0`).

**Lines 244–277 — Translating `mutable_sites` into 0-indexed codons (`resolve_mutable_codons`):**
This is where external **1-indexed** residue numbering is converted once and for all into internal **0-indexed** Python indices:
* Lines 247–248: `"all"` (or `None`) returns `list(range(n_codons))`.
* Lines 250–255: If `spec` is a string, strip spaces and check whether it looks like a residue-by-residue mask of exact length `n_codons` (`set(stripped).issubset({".", "-", "X", "x", "1", "0"})`). If so, return `[i for i, ch in enumerate(stripped) if ch in {"X", "x", "1"}]` (already 0-indexed!). Otherwise split on commas into tokens like `["2-5", "10"]`.
* Lines 259–277: Loop over tokens using a `set` (`indices`) to automatically deduplicate overlapping ranges. Each integer `tok` becomes `tok - 1`; each range `"lo-hi"` adds `range(lo - 1, hi)` (remember Python's `range(a, b)` stops at `b - 1`, so `range(lo - 1, hi)` includes `lo - 1` through `hi - 1` inclusive — i.e., 1-indexed `lo` through `hi` inclusive!). Every value is bounds-checked against `1..n_codons` before returning `sorted(indices)`.

**Lines 279–291 — Per-site degenerate codon map (`resolve_codon_map`):**
If `degenerate_codon` is a plain string like `"NNK"`, line 284 assigns it to every mutable codon. If the user passed a YAML dictionary (e.g., `{default: NNK, 45: NDT, 46: VNK}`), lines 285–290 look up `c + 1` (checking both integer and string keys, because YAML parsers sometimes leave keys as strings) and fall back to `"default"`.

### Report Dataclasses (Lines 294–351)

**Lines 294–351 — `TypeIISHazard`, `QCIssue`, and `QCReport`:**
These three dataclasses structure validation output so both humans (`summary_text()`, lines 340–350) and downstream scripts/AI agents (`to_dict()` / `to_json()`, lines 329–338) see the exact same fields. Notice `QCIssue` separates `severity` (`"error"` vs `"warning"`), `check` (machine-readable category like `"type_iis_nnk"`), `message` (human explanation), and `details` (extra structured context like codon list and cleavage fraction).

---

## Fragment Splitting, Staggering, and Overhang Optimization: `src/gg_nnk/design.py`

Open [`src/gg_nnk/design.py`](src/gg_nnk/design.py). This is the algorithmic heart of library planning. The biological problem: chop a coding sequence of length $L$ into short fragments (so the final oligos with handles + BsaI sites stay under `max_oligo_length_nt`, e.g., 160 nt) while choosing 4-nt overhangs that (1) never clash in a one-pot T4 ligation reaction, (2) ligate efficiently, and (3) preserve 100% single and pairwise codon mutability.

### Loading and Caching the Pryor et al. (2020) Ligation Data (Lines 16–46)

**Lines 16–25 — `load_fidelity_matrix`:**
Reads the gzipped $256 \times 256$ CSV bundled inside `src/gg_nnk/data/` via `importlib.resources` (the modern Python way to load package data reliably whether the package is installed editable or from a wheel). `@lru_cache(maxsize=4)` (line 16) means Python keeps the parsed DataFrame in memory after the first call instead of re-reading and decompressing the file thousands of times during overhang search.

**Lines 28–39 — Pre-indexed NumPy lookup (`_load_fast_fidelity`):**
During overhang search, `score_overhang_set` gets called tens of thousands of times. Doing `df.loc[...]` in pandas on every call takes milliseconds; indexing a raw `float64` NumPy array takes microseconds (~500× faster). So `_load_fast_fidelity` converts the DataFrame once into:
1. `mat`: raw $256 \times 256$ `float64` NumPy array (line 34).
2. `oh_to_idx`: dictionary mapping each 4-mer string to its integer row/column index `0..255` (line 33).
3. `eff_map`: normalized Watson-Crick ligation efficiency for every 4-mer (lines 35–38). It computes the median on-target ligation count across all 240 non-palindromic overhangs (`o != rev_comp(o)`) and divides each overhang's on-target count `mat[i, rc_idxs[i]]` by that median. An overhang with `eff_map = 1.2` ligates 20% better than the median 4-mer; an overhang like `TTTT` with `eff_map = 0.25` is sluggish and gets avoided as a tie-breaker.

**Lines 42–45 — `is_palindrome`:**
A 4-nt overhang is palindromic if it equals its own reverse complement (e.g., `GATC`, `AATT`, `CATG`). Two fragments carrying the same palindromic end will self-ligate head-to-head instead of joining to the next fragment, so palindromes are banned immediately.

### Scoring a Set of Overhangs in One Tube (Lines 48–121)

**Lines 48–102 — `score_overhang_set`:**
Suppose one Golden Gate tube contains fragments exposing overhangs $S = \{\text{AATG}, \text{GAGA}, \dots, \text{GCTT}\}$. Because DNA is double-stranded, cutting each junction exposes **both** the top-strand overhang $o$ and its reverse complement $\text{rc}(o)$ on the opposing fragment.
* **Lines 65–74 — Instant disqualification pass:** Walks `oh_list`, maintaining a set `seen` of all exposed 4-mers (`o` and `rc_o`). If `o == rc_o` (palindrome) OR `o in seen` OR `rc_o in seen` (two junctions share an overhang or one is the reverse complement of another), the reaction cannot assemble uniquely — return `0.0` immediately.
* **Lines 76–88 — Fast NumPy path (when `matrix is None`):** Converts `seen` into an integer index array `pool_idxs` of length $2|S|$. Then for each junction pair `(o, rc_o)`:
  * `correct = mat[i_f, i_r] + mat[i_r, i_f]` (line 83) sums on-target Watson-Crick ligation counts in both matrix orientations for exact symmetry.
  * `denom = mat[i_f, pool_idxs].sum() + mat[i_r, pool_idxs].sum()` (line 84) sums *every* ligation event involving either end of that junction against *every* exposed end floating in the same tube (`pool_idxs`).
  * `fidelity *= correct / denom` (line 87) multiplies the per-junction fidelity across all junctions, matching the Potapov (2018) / Pryor (2020) NEB Ligase Fidelity formula. If any junction has zero denominator or zero correct counts, returns `0.0`.
* **Lines 90–102 — Custom DataFrame path:** Identical math if a caller passes a custom `matrix` DataFrame directly.

**Lines 105–120 — `overhang_ligation_efficiency`:**
Returns the normalized Watson-Crick efficiency from `eff_map` (fast path, lines 112–114) or computes it directly from a custom `matrix` (lines 115–120).

### Evaluating Single and Pairwise Codon Coverage (Lines 123–194)

**Lines 123–134 — `FragmentPlan` dataclass:**
Packages the planned `fragments_df` together with its summary metadata (`sublibrary_fidelities`, `n_sublibraries`, `mode`, `single_codon_coverage`, `pairwise_codon_coverage`, `uncovered_codons`).

**Lines 136–193 — `evaluate_fragment_plan_coverage`:**
How do we mathematically verify that our staggered junctions leave zero blind spots?
* **Lines 154–174 — Per-sublibrary mutable codon walk:** For each `library` grouped in order of `frag`, initializes a nucleotide cursor `pos = 0` and walks fragment by fragment:
  * For every fragment after fragment 1 (`idx_in_lib > 0`, line 161), advances `pos += 4` to skip over the 4-nt internal overhang that sits *between* fragments in the CDS.
  * Checks `ref_u[pos:end] == mseq` (line 164) — acting as a built-in alignment sanity check.
  * Loops `for nt in range(pos, end - 2)` (lines 168–172). Why `end - 2`? Because a complete 3-nt codon starting at `nt` occupies `[nt, nt + 1, nt + 2]`, so the last possible start index inside `[pos, end)` is `end - 3` (which is where `range(pos, end - 2)` stops!). Checking `nt % 3 == 0` ensures we only count complete, in-frame codons that do not overlap either neighboring 4-nt overhang.
* **Lines 176–178 — Single-codon coverage:** Unions the sets across all sub-libraries (`set().union(*lib_mutable.values())`). Any mutable codon missing from that union is reported in `uncovered`.
* **Lines 180–193 — Pairwise co-mutability coverage:** Loops over every unordered pair `(c1, c2)` of mutable codons (`i` from `0..M-1`, `c2` from `m_list[i+1:]`) and checks `any((c1 in s and c2 in s) for s in lib_sets)` — i.e., is there at least one sub-library in which *both* `c1` and `c2` are unobstructed and can therefore be mutated together (whether on the same fragment or across two fragments during Golden Gate assembly)?

### Turning Cut Coordinates into Fragment Rows (Lines 196–227)

**Lines 196–227 — `_build_sublibrary_rows`:**
Given a sorted list of internal 4-nt overhang start positions `cut_positions = [c_1, c_2, ..., c_{F-1}]`, there are `n_frags = len(cut_positions) + 1` fragments:
* **Line 208 (`start`):** Fragment 0 starts at `0` (because `vec_5p` lies *outside* the CDS). Fragment `f_idx > 0` starts at `cut_positions[f_idx - 1] + 4` (right after its 4-nt `5'-oh`).
* **Line 209 (`end`):** The last fragment ends at `len(ref_seq)` (because `vec_3p` lies *outside* the CDS). Earlier fragments end at `cut_positions[f_idx]` (right before their 4-nt `3'-oh`).
* **Lines 210–211 (`oh_5`, `oh_3`):** External ends use `vec_5p` / `vec_3p`; internal ends slice the 4 bases directly out of `ref_seq`.
* **Lines 214–224 (`is_constant`):** Counts how many target mutable codons fall inside `[start, end)`. If zero (common in conserved stretches of a targeted LRR design), marks `is_constant = True`.

### Searching for High-Fidelity Overhang Combinations (Lines 230–279)

**Lines 230–278 — `_beam_select_cuts`:**
Think about why a naive left-to-right greedy picker fails: you might pick the single nicest overhang at cut 1, the nicest compatible one at cut 2, and then at cut 5 discover every overhang near cut 5 clashes with cut 1! Exhaustively testing every combination across 15 cuts ($14^{15}$ combinations) is impossible.
The clean middle ground is **keeping the top `beam_width` (60) partial overhang sets at every step**:
* **Line 246:** Starts with one empty partial choice: `beams = [(1.0, 1.0, [])]`, where each tuple holds `(cumulative_fidelity, worst_single_overhang_efficiency, chosen_cut_positions)`.
* **Lines 248–275:** Walks cut window by cut window (`k = 0 .. K-1`):
  * For every surviving partial solution in `beams`, tries every candidate position `pos` in the next `window` (lines 251–269):
    * Computes `frag_len = pos - prev_end` (line 255) and skips if the resulting fragment would be too short (`< min_frag_nt`) or too long (`> max_frag_nt`, which would exceed the oligo length limit).
    * On the final cut (`is_last`, lines 258–261), also checks `tail_len = len(ref_seq) - (pos + 4)` so the final fragment respects the exact same length bounds.
    * Rejects palindromes (`is_palindrome(oh)`, line 263).
    * Scores the expanded overhang set `used_ohs + [oh]` with `score_overhang_set` (line 265) — notice `used_ohs` always includes `vec_5p` and `vec_3p` (line 253) so internal overhangs can never clash with the vector!
    * Tracks `min(prev_min_eff, eff)` (line 269) — tracking the *weakest* overhang in the set rather than the average prevents one terrible bottleneck overhang from hiding behind five great ones.
  * **Lines 274–275:** Sorts all expanded partial solutions by `(round(fidelity, 5), min_eff)` descending — rounding fidelity to 5 decimals means two `1.00000`-fidelity sets break ties cleanly by ligation efficiency — and trims back to the top 60 (`next_beams[:beam_width]`).
* **Lines 277–278:** After the last window, `beams[0]` is the highest-fidelity, highest-bottleneck-efficiency overhang set found.

### Targeted Conserved-Junction Mode vs. Full-Gene Staggered Mode (Lines 281–509)

**Lines 281–377 — `_try_conserved_junction_plan`:**
If a biologist is mutating only 35 binding-interface residues on a 429-aa LRR domain, why pay 3× for 3 staggered sub-libraries if every 4-nt Golden Gate junction can be tucked inside conserved, non-mutable regions?
* **Lines 294–309:** If all codons are mutable, returns `None` immediately. Otherwise builds a boolean array `forbidden_nt` marking the 3 bases of every mutable codon (`forbidden_nt[3*c : 3*c+3] = True`), and collects every non-palindromic position `p` in `[12, L - 16)` where `not forbidden_nt[p : p+4].any()`.
* **Lines 311–351:** Tries several fragment counts around `ceil(L / target_step) - 1`. For each `n_cuts`, places evenly spaced ideal centers `k * step`, grabs conserved cut positions within `±max(18, 0.45 * step)` of each center, sorts each window by distance to center (tie-broken by ligation efficiency), caps each window to 15 candidates (line 333), and calls `_beam_select_cuts`. Stops early as soon as fidelity reaches `>= 0.96` (line 350).
* **Lines 353–377:** Requires at least `0.85` fidelity and verifies `s_cov == 1.0` and `p_cov == 1.0` (lines 365–367) before returning a 1-sublibrary `FragmentPlan` (`mode="targeted_conserved_junctions"`). If conserved windows are too tight to hit 85% fidelity or 100% coverage, returns `None` so `plan_fragments` gracefully falls back to 3× staggering.

**Lines 380–508 — `plan_fragments`:**
The main entry point tying everything together:
* **Lines 398–399:** Computes how many nucleotides of `mut_seq` fit inside `max_oligo_length_nt` after subtracting the fixed flanking DNA on both sides: `2 * (primer_length + enzyme_site + spacer + overhang)` (default `2 * (20 + 6 + 1 + 4) = 62 nt`, leaving `98 nt` for `mut_seq` at a 160-nt cap).
* **Lines 401–416:** If `stagger` is `"auto"` or `1`, tries `_try_conserved_junction_plan` first. If that succeeds, returns it immediately; otherwise chooses `n_libs = 3` (for `"auto"`) or the explicit integer `stagger`.
* **Lines 418–427:** Marks any `protected_residues` as `protected_nt` (places where junctions shouldn't land even in staggered mode), and picks `n_frags = max(2, round(L / fragment_length_nt))`, bumping `n_frags` up if the average fragment length would get within 10 nt of `max_frag_nt` (line 425) so there is room to shift cut sites around.
* **Lines 433–496:** Builds each staggered sub-library `lib_idx = 0 .. n_libs - 1`:
  * **Lines 435–438:** For 3 sub-libraries, shifts cut centers by `[0, +1/3, -1/3]` of a fragment step (`frac_shift`). Using `-1/3` instead of `+2/3` keeps the third sub-library symmetrically spaced near the 5' end rather than pushing the first cut too far into the gene!
  * **Lines 442–466:** Around each shifted center, collects non-palindromic, non-protected candidates that stay **at least 7 nt away** from every cut already chosen in earlier sub-libraries (`all(abs(p - u) >= 7 for u in used_cut_zones)`, line 451). Why 7 nt? A 4-nt overhang can span up to 2 codons (6 nt); a 7-nt separation guarantees that two sub-libraries' junctions can **never** touch the same codon, locking in 100% pairwise co-mutability! If a tiny sequence region has no position 7 nt away, lines 453–459 gracefully relax to a slightly wider window with 5-nt separation.
  * **Lines 468–496:** Runs `_beam_select_cuts`, appends chosen cuts to `used_cut_zones`, records fidelity, and builds the rows via `_build_sublibrary_rows`.
* **Lines 498–508:** Evaluates single and pairwise coverage across the finished table and returns `FragmentPlan`.

**Lines 511–536 — `load_fragments_table`:**
Lets users supply a hand-curated CSV or Excel file (`fragments_override`), normalizing `"fragment"` → `"frag"`, verifying the 5 required columns (`library`, `frag`, `mut_seq`, `5'-oh`, `3'-oh`), casting types, stripping whitespace/uppercasing DNA, and sorting cleanly by `(library, frag)`.

---

## Combinatorial Mutant Fragments & Type IIS Hazard Scan: `src/gg_nnk/mutate.py`

Open [`src/gg_nnk/mutate.py`](src/gg_nnk/mutate.py). Once `fragments_df` defines the wild-type fragments, `mutate.py` generates all 0-, 1-, and 2-mutant combinations and scans every mutant oligo for accidental Type IIS restriction sites.

### Repeat-Safe Fragment Positioning (Lines 19–55)

**Lines 19–54 — `_resolve_fragment_positions`:**
Why can't we just call `ref_seq.find(mut_seq)` for every fragment? Because on repetitive proteins like leucine-rich repeats (LRRs) or tandem zinc fingers, two repeats occasionally share an identical 30–50 nt stretch; `find()` would return the first repeat's position for both fragments and scramble codon coordinates!
* **Lines 28–53:** Groups `fragments_df` by `library`, sorts by `frag`, and tracks a running `cursor = 0`.
  * For every fragment after the first (`idx_in_lib > 0`, lines 33–43), checks whether the 4 bases right at `cursor` match `row["5'-oh"]`. If yes, simply advances `cursor += len(oh_5)` — zero searching, immune to repeats!
  * Only if a user passed a hand-edited non-contiguous fragment table does it fall back to `ref_u.find(mseq, cursor)` (searching *forward* from `cursor` first, line 38) or global `ref_u.find(mseq)` (line 46).
  * Stores `positions[orig_idx] = (cursor, end)` in a dictionary keyed by original DataFrame index so line 54 returns coordinates aligned to the caller's exact row order even if the input table wasn't sorted.

### Combinatorial Degenerate Codon Replacement (Lines 57–129)

**Lines 57–128 — `generate_mutant_fragments`:**
* **Lines 77–83:** Resolves `mutable_set`, builds `cmap` (per-codon degenerate triplet map), and gets exact `(start_pos, end_pos)` for every fragment via `_resolve_fragment_positions`.
* **Lines 86–101 — Finding intact in-frame mutable codons inside a fragment:**
  Loops `i` from `0` to `len(inner_seq) - 3` (remember `range(0, len - 2)` stops at `len - 3`). Adds `global_nt = start_pos + i`.
  * Why `global_nt % 3 == 0`? Whenever a Golden Gate overhang starts at frame +1 or +2, `start_pos` is not divisible by 3, so `inner_seq[0]` is the middle or last base of a split codon. Checking `global_nt % 3 == 0` skips that partial 5' codon automatically, and stopping at `len(inner_seq) - 3` skips any partial 3' codon automatically.
  * For every intact codon inside `mutable_set`, records `(local_nt_idx, global_codon_idx)` in `mutable_local`.
* **Lines 102–115 — Emitting the WT row:** Defines a small closure `_make_record` that formats `mut_codons` as a 1-indexed comma-separated string (`c + 1`) and saves `ref_start_nt = start_pos` (which `validate.py` and `scan_type_iis_hazards` will use later). Emits the 0-mutant WT row first (line 115) — even for constant fragments where `mutable_local` is empty!
* **Lines 118–126 — Combinatorial 1..`max_muts` generation:** Uses Python's `itertools.combinations(mutable_local, k)` for `k = 1` up to `min(max_muts, len(mutable_local))`. Because strings in Python are immutable, line 120 copies `inner_seq` into a mutable list of characters `chars = list(inner_seq)`, replaces each chosen triplet slice `chars[local_i : local_i + 3] = list(deg)`, and joins back into a string.

### Suggesting Silent Fixes and Scanning Type IIS Cut Sites (Lines 131–269)

**Lines 131–176 — `_suggest_synonymous_fix`:**
When a BsaI site forms across a mutated codon and its WT neighbor(s), you obviously cannot change the mutated codon (it's supposed to be `NNK`!). You *can*, however, silently swap one of the adjacent WT codons in the input gene so the 6-nt recognition site can never form.
* **Lines 139–145:** Finds every complete 0-indexed codon overlapping `[window_start, window_start + site_len)`.
* **Lines 146–175:** Loops over those codons, skipping any codon in `mutated_codons_0idx`. For each WT neighbor, iterates over every synonymous codon `alt` of the same amino acid:
  * Builds a patched copy of `ref_seq` with `alt` at `c_idx` and `"NNK"` at every `mc in mutated_codons_0idx` (lines 157–160).
  * Extracts the local region extending `site_len - 1` bases to either side of `c_idx` (lines 161–163) — checking the wider region ensures the silent swap doesn't accidentally create a *new* BsaI site with its other neighbor!
  * Slides a 6-nt window across `region` checking `iupac_match_probability` on both `+` and `-` strands (lines 165–173). The first `alt` with zero hits on either strand is returned as a concrete suggestion (line 175).
  * If every neighbor is a 1-codon amino acid (`M`/`W`) or cannot break the motif silently (like `W63`/`H65` flanking `V64` in AVR-Pik), line 176 returns a fallback suggestion to try a different enzyme.

**Lines 179–268 — `scan_type_iis_hazards`:**
* **Lines 193–214 — WT scan:** Searches `ref_u` for exact occurrences of `site_f` (`+` strand) and `site_r` (`-` strand) using a `while True` loop advancing `start = pos + 1` (advancing by `1`, not `site_len`, so even overlapping sites are caught). Each hit is recorded with `kind="wt_internal"` and `cleavage_fraction=1.0`.
* **Lines 218–267 — NNK-induced probabilistic scan:**
  * Loops over mutant rows (`n_mut_codons > 0`), concatenating the full digested insert `insert = oh_5 + mseq + oh_3` (line 225) — including `oh_5` and `oh_3` is vital because an NNK codon near the edge of `mut_seq` can combine with overhang bases to create a BsaI site!
  * Slides a 6-nt window across `insert` (line 232). Line 235 skips pure `ACGT` windows (`all(ch in "ACGT" for ch in win)`) because WT-only sites were already caught above.
  * Computes `prob = iupac_match_probability(win, motif)` on both strands (lines 237–239).
  * **Lines 240–244 — Global coordinate mapping & deduplication:** Because `insert` starts `len(oh_5)` bases *before* `mut_seq`, the window's coordinate in `ref_seq` is `global_nt = ref_start + (i - len(oh_5))`. Adding `(global_nt, strand, win)` to `seen_nnk` prevents the same single-codon hazard (e.g., `K88`'s `KAGACC`) from being reported 15 extra times across every double-mutant oligo containing `K88` or across sub-libraries L1/L2/L3!
  * Lines 245–267 map `global_nt` to 1-indexed codons, call `_suggest_synonymous_fix`, and append a `TypeIISHazard(kind="nnk_induced", ...)`.

---

## 2D Orthogonal Primer & Handle Design: `src/gg_nnk/handles.py`

Open [`src/gg_nnk/handles.py`](src/gg_nnk/handles.py). To amplify 54 distinct `(library, fragment, mutation_tier)` sub-pools out of one shared IDT oPool using only 15 primers, every primer must have matched $T_m$, zero hairpins, zero cross-dimers with every other primer, zero binding to the target gene, and zero restriction sites at the handle–BsaI junction.

### Melting Temperature Calculation (Lines 17–94)

**Lines 17–57 — `calc_local_tm`:**
Calls Biopython's `MeltingTemp.Tm_NN` using SantaLucia (1998) `DNA_NN4` thermodynamic parameters and Owczarzy (2008) salt correction (`saltcorr=7`, which properly accounts for divalent $\text{Mg}^{2+}$ and chelation by dNTPs). Line 30 switches `Mg` between `2.0 mM` (NEB Q5 buffer) and `1.5 mM` (standard Taq buffer), keeping `dnac1=conc_nm` (`500 nM` single-primer concentration) and `dnac2=0.0` (standard formula when the template is vastly lower concentration than the primer). Line 57 adds optional `offset` so users can calibrate to a local bench calculator if desired.

**Lines 60–93 — `get_neb_tm` and `compute_tm`:**
`get_neb_tm` queries NEB's public REST API (`https://tmapi.neb.com/tm/...`) inside a `try/except` block (returning `None` cleanly on network timeout rather than crashing). `compute_tm` dispatches between `"local"` and `"neb"`, sleeping 0.2 s after each NEB call (line 91) to avoid hammering NEB's server.

### The Four-Layer Orthogonality Filter (Lines 96–173)

**Lines 96–172 — `check_orthogonality`:**
Returns `True` only if `new_seq` clears all four independent barriers (returning `False` on the very first violation):
* **Self-complementarity (lines 122–127):** Computes `rev_new = rev_comp(seq)`. Slides an 8-mer window across `seq` checking if any 8-mer appears in `rev_new` (hairpins / homodimers), and checks whether the 3' 5-mer (`seq[-5:]`, where polymerase extends!) appears anywhere in `rev_new`.
* **Type IIS enzyme safety across handle junctions (lines 129–140):**
  * Line 133 rejects any handle containing `GGTCTC` or `GAGACC` internally.
  * Lines 135–140 test the **exact boundary sequences** created when `assemble.py` glues the handle next to BsaI:
    * On the 5' end, `fwd_junc = seq + sf` must contain `sf` **exactly once** (`.count(sf) == 1`) and `sr` zero times — catching cases where the last 2–5 bases of the handle accidentally combine with `GGTCTC` to form a shifted or opposite-strand site!
    * On the 3' end, remember the top strand has `GAGACC` followed by `rev_comp(primer)` — i.e., `rev_junc = sr + rev_new` — which must contain `sr` exactly once and `sf` zero times.
* **Off-target binding to the coding sequence (lines 142–151):**
  For every template in `forbidden_templates`, checks **both** the top strand `t_u` and bottom strand `t_rc`. Rejects if any internal **9-mer** (`seq[i:i+9]`) OR the primer's critical **3' 6-mer** (`seq[-6:]`) matches either strand. This is the exact rule that catches `AVR-Pik_NNK_L1M0_R` (whose 3' 6-mer `CCAGAC` matched the minus strand at nt 222–227 and created the `-111 nt` chimera!).
* **Pairwise homology and cross-dimers against ALL existing primers (lines 153–170):**
  Inside `for ex in existing_seqs:`, checks **both directions symmetrically** (because checking `seq`'s 3' end against `ex` is NOT the same as checking `ex`'s 3' end against `seq`!):
  * **Homology (lines 158–163):** No shared 8-mer between `seq` and `ex_u`, and neither primer's 3' 5-mer may appear in the other. Prevents primer A from mis-amplifying oligos tagged with primer B's handle inside the single oPool.
  * **Cross-dimer (lines 165–170):** Same check against `rev_ex` and `rev_new`, preventing primer-dimers in the PCR tube. (Notice the comment on line 165: the original v1 notebook accidentally un-indented the cross-dimer block outside the `for ex` loop so it only checked the *last* primer in the list! Keeping it inside the loop guarantees all $P(P-1)/2$ pairs are checked.)

### Generating and $T_m$-Tuning Primers (Lines 175–380)

**Lines 175–207 — `generate_candidate_seq`:**
Why sample exact `target_gc_count` instead of sampling random uniform bases? Because when `optimize_primer` wants to raise or lower $T_m$ by 1–2 °C, incrementing or decrementing GC count by 1 base steers $T_m$ smoothly instead of blindly guessing!
* Lines 190–195 pick one `"G"` or `"C"` for the 3' clamp (`clamp`), sample `gc_count - 1` remaining `G`/`C` bases and `at_count` `A`/`T` bases, shuffle only the prefix, and glue `clamp` onto the 3' end.
* Line 198 rejects homopolymer runs of 4+ identical bases (`AAAA`, `CCCC`, `GGGG`, `TTTT`).
* Line 201 rejects `sum(b in "GC" for b in seq[-5:]) > 3` — a 3' clamp helps Q5 prime cleanly, but 4–5 G/C bases in a row at the 3' end causes sticky nonspecific mispriming.

**Lines 210–278 — `optimize_primer`:**
A hill-climbing search around `target_tm`:
* Lines 226–228 bound GC count between 25% and 75% of primer length and start at 50% (`current_gc`).
* Lines 230–233 track `history` (so we never waste time testing the same candidate twice) and `best_seq` / `best_err` (a safety fallback in case `max_attempts = 250` expires just slightly outside `tm_tolerance`).
* Lines 236–275 draw a candidate, skip if already seen or if `check_orthogonality` fails (note: failing orthogonality does *not* burn an `attempts` tick, which is crucial in `tm_source="neb"` mode so we only make API calls for orthogonal candidates!). Once `tm` is computed, if `|tm - target_tm| <= tm_tolerance`, return immediately (line 268); otherwise nudge `current_gc` down by 1 if too hot (`diff > 0`) or up by 1 if too cold (`diff < 0`).

**Lines 281–379 — `generate_primer_dataframe`:**
Orchestrates the 2D primer matrix:
* **Line 302:** Creates a local `rng = random.Random(seed)` so primer generation is 100% reproducible without touching Python's global `random` state.
* **Line 304:** Builds `forbidden = [ref_seq.upper()] + [s.upper() for s in extra_forbidden_seqs]`.
* **Lines 308–338 (Forward primers, 1 per `frag`):** Calls `optimize_primer`, appends `seq` to `existing_seqs` so every subsequent primer must be orthogonal to it, and stores `"handle_seq": seq` (identical to `primer_seq`), `"frag": int(frag_num)`, and `lib`/`muts` as `NaN`.
* **Lines 340–376 (Reverse primers, 1 per `(library, n_mut_codons)` pair):** Drops duplicates on `["library", "n_mut_codons"]`, sorts cleanly, calls `optimize_primer` against the *entire* growing `existing_seqs` (including all forward primers!), and stores **`"handle_seq": rev_comp(seq)`** (line 371) — because the reverse primer anneals to the top strand synthesized in the IDT oPool!

---

## Oligo Assembly, IDT Pricing, and Order Export: `src/gg_nnk/assemble.py`

Open [`src/gg_nnk/assemble.py`](src/gg_nnk/assemble.py).

### Piecewise IDT Pricing Model (Lines 13–133)

**Lines 13–57 — `PricingSchedule`, `PRICING_PRESETS`, `get_pricing_schedule`:**
Models IDT's real-world oPool pricing structure, where small pools pay a flat minimum fee (`flat_rate_usd` up to `flat_max_bases = 3,300` nt) and larger pools pay marginal per-base rates across brackets (`3,301–50,000`, `50,001–100,000`, `100,001+`). Both `idt_standard` (list) and `idt_uc` (academic UC discount) are built in.

**Lines 60–77 — `calculate_idt_opool_cost`:**
Walks the marginal tiers exactly like income tax brackets:
* If `num_bases <= 3300`, returns `flat_rate_usd` (line 69).
* Otherwise starts at `cost = flat_rate_usd` and loops over `(lower, upper, rate)`. If `num_bases < lower`, stops (`break`). Otherwise computes `bases_in_tier = min(num_bases, upper) - lower + 1` (line 75 — the `+ 1` is critical because `lower` and `upper` are both inclusive, e.g., `3301..50000` is `46,700` bases!) and adds `bases_in_tier * rate`.

**Lines 80–132 — `calculate_primer_cost` and `compare_pooling_costs`:**
* `calculate_primer_cost` sums primer nucleotide lengths and multiplies by `primer_usd_per_base`.
* `compare_pooling_costs` compares ordering **one single oPool + 2D primers** (`single_total`) against ordering a separate oPool for every `(library, n_mut_codons)` group (`oligo_df.groupby(["library", "n_mut_codons"])`, lines 110–113) + `2 * n_frags` per-fragment primers (lines 115–118). Grouping like this shows immediately how much money single-pool 2D multiplexing saves by avoiding repeated flat-minimum fees on small WT and 1-mut pools.

### Gluing Handles, Enzyme Sites, and Overhangs into Full Oligos (Lines 135–210)

**Lines 135–152 — `attach_handles`:**
Splits `primer_df` into forward rows (`frag.notna()`) and reverse rows (`lib.notna()`), builds two dictionaries (`fwd_map[frag] -> handle_seq` and `rev_map[(lib, muts)] -> handle_seq`), and fills `5'-handle` and `3'-handle` columns in O(1) dictionary lookups per oligo.

**Lines 155–182 — `build_full_oligo` and `assemble_oligos`:**
* `assemble_oligos` checks `len(spacer) == spec.spacer_len` (line 173) so nobody accidentally puts a 2-nt spacer on BsaI (which would shift the cut site by 1 base and destroy every overhang!).
* `build_full_oligo` (line 162) concatenates the 9 parts in exact 5'→3' top-strand order:
  `h5 + site_f + spacer + oh_5 + mut_seq + oh_3 + spacer + site_r + h3`.
* Line 181 appends `oligo_length` so synthesis lengths are immediately visible in `oligo_df.csv`.

**Lines 185–209 — `export_order_files`:**
Creates `out_dir` if missing (`mkdir(parents=True, exist_ok=True)`), writes `oligo_df.csv`, `primers.csv`, and builds the exact 2-column Excel upload sheet `idt_oligo_order.xlsx` (`"Pool name"`, `"Sequence"`) expected by IDT's oPool web portal.

---

## In Silico Golden Gate Assembly & Pre-Order Verification: `src/gg_nnk/validate.py`

Open [`src/gg_nnk/validate.py`](src/gg_nnk/validate.py). Never order DNA until `verify_library` reports `passed=True` (`0` errors). Every function here acts like a virtual wet lab that digests your vector and oligos, ligates them strictly by 4-nt sticky ends, and audits every single primer and mutant sequence.

### Circular Sequence Comparison & Vector Digestion (Lines 27–107)

**Lines 27–33 — `circular_sequences_equal`:**
Two circular plasmids can be 100% biologically identical even if SnapGene saved one starting at the AmpR promoter and our assembly stitched the other starting at the BsaI backbone junction (or on the opposite strand). Rather than rotating base-by-base in a loop, line 33 uses a classic circular-string trick: check `len(a) == len(b)` and test whether `b in (a + a)` or `rev_comp(b) in (a + a)`. Every possible circular rotation of `a` appears as a contiguous substring of `a + a`!

**Lines 36–106 — `digest_acceptor_vector`:**
Reads a circular `.gb` or `.fasta` acceptor vector and simulates Type IIS digestion:
* **Line 57 (`doubled = seq + seq`):** Uses the same doubling trick so that even if a BsaI recognition site or the plasmid backbone wraps across position `0` of the GenBank file, slicing never wraps out of bounds.
* **Lines 59–81:** Finds every `site_f` (`GGTCTC`) and `site_r` (`GAGACC`) with start index `< n`. Requires **exactly 1** forward site and **1** reverse site (a standard convergent stuffer dropout cassette) — otherwise raises an informative error.
* **Lines 83–97 — Extracting the exact cut overhangs and backbone:**
  Trace the strand biology carefully here:
  * In a Golden Gate acceptor vector, the **upstream** site points *outward* into the vector (so `site_r = GAGACC` sits on the top strand at `pos_r`, meaning `GGTCTC` is on the bottom strand cutting upstream toward the 5' end of the top strand). Stepping back by `sp + oh_len` (`oh5_start = (pos_r - sp - oh_len) % n`, line 87) gives `vec_5p_oh`.
  * The **downstream** site points *outward* on the right (`site_f = GGTCTC` sits on the top strand at `pos_f`, cutting downstream toward the 3' end). Stepping forward by `len(site_f) + sp` (`oh3_start = (pos_f + len(site_f) + sp) % n`, line 91) gives `vec_3p_oh`.
  * Everything between `oh3_start + oh_len` walking clockwise around the circle up to `oh5_start` is the retained plasmid `backbone` (lines 95–97; the stuffer between `pos_r` and `pos_f` drops out!).

### Digesting Oligos and Walking the Ligation Chain (Lines 109–200)

**Lines 109–132 — `digest_oligo`:**
Simulates cutting one PCR-amplified oligo with BsaI/BsmBI:
* Line 120 finds the leftmost `site_f` (`seq.find`), and line 121 finds the rightmost `site_r` (`seq.rfind`).
* Lines 125–128 step inward past the spacers (`sp`) to extract `oh_5` (4 nt), `core` (the `mut_seq` interior), and `oh_3` (4 nt), checking `oh5_end <= oh3_start` so malformed tiny sequences fail cleanly.

**Lines 135–200 — `assemble_sublibrary_insilico`:**
Takes all WT oligos (`n_mut_codons == 0`) for one sub-library and ligates them strictly by sticky-end matching — **ignoring the `frag` column order** so it genuinely tests whether the 4-nt overhangs alone assemble the fragments in the right order!
* **Lines 148–153:** Digests each WT oligo and builds a dictionary `pieces[oh_5] = (core, oh_3, frag_id)`. If two fragments share the same `5'-oh`, raises a `ValueError`.
* **Lines 156–179 — Walking the sticky-end chain:**
  * Starts at `cur_oh = vec_5p_oh`.
  * Loops `while cur_oh != vec_3p_oh`:
    * Checks `cur_oh in visited` (detects circular mis-ligation loops) and `cur_oh not in pieces` (detects broken chains where a needed overhang doesn't exist).
    * Looks up `(core, next_oh, frag_id) = pieces[cur_oh]`.
    * **Lines 169–171 (critical coordinate detail!):** Only appends `cur_oh` to `assembled_parts` when `assembled_parts` is non-empty! Why? Because `vec_5p_oh` (the first `cur_oh`) sits *outside* the CDS on the vector, whereas every *subsequent* `cur_oh` is an internal 4-nt junction that IS part of the CDS!
    * Advances `cur_oh = next_oh`.
  * **Line 176:** Checks `len(frag_order) == len(pieces)` so an un-ligated orphan fragment cannot silently sit unused in the tube.
* **Lines 181–200:** Joins `assembled_cds`, scores the actual ligated `overhang_chain` via `score_overhang_set`, and — if `vector_digest` was provided — stitches `backbone + vec_5p_oh + assembled_cds + vec_3p_oh` into a full circular plasmid!

### The Six Pre-Order Audits in `verify_library` (Lines 203–443)

Open lines 203–443 of [`src/gg_nnk/validate.py`](src/gg_nnk/validate.py). `verify_library` runs six sequential checks, accumulating fatal `errors` and reviewable `warnings`:

* **IDT Excel order consistency (lines 229–239):** Reads `idt_oligo_order.xlsx` and checks `idt_df["Sequence"].equals(oligo_df["full_oligo"])` row-for-row so no manual spreadsheet edit can corrupt your order.
* **Synthesis length bounds (lines 241–256):** Errors if `max_len > 350` (IDT's hard oPool limit); warns if `max_len > 150` (where synthesis deletion rates climb).
* **Primer orthogonality, template mispriming, and handle specificity (lines 258–305):**
  * Lines 259–275 loop over every primer `i` in `primer_df`, pass all other primers as `others` AND `forbidden_templates=[ref_u]` into `check_orthogonality`. Running this check here (not just during generation) guarantees that even hand-edited or externally supplied `primers.csv` sheets cannot sneak a template-mispriming primer past QC!
  * Lines 278–305 verify exact amplification specificity directly against `oligo_df["full_oligo"]` using substring search (`str.contains(handle, regex=False)` — setting `regex=False` is both faster and safer): every forward handle must match **only** its assigned `frag`, and every reverse handle must match **only** its assigned `(library, n_mut_codons)` pair.
* **Acceptor vector overhangs & in silico Golden Gate assembly (lines 307–364):**
  * Lines 308–330 digest `acceptor_vector` (if configured) and verify its cut overhangs match `config.vector_5p_oh` and `config.vector_3p_oh`.
  * Lines 332–364 group WT oligos by `library`, run `assemble_sublibrary_insilico`, verify `res["assembled_cds"] == ref_u` base-for-base, warn if predicted fidelity `< 90%`, and record assembled circular plasmids.
* **Exhaustive per-oligo mutant alignment & reading-frame check (lines 366–391):**
  Loops over **every single oligo** (WT + 1-mut + 2-mut):
  * Digests `full_oligo` and checks that `(oh5, core, oh3)` match the metadata columns (`5'-oh`, `mut_seq`, `3'-oh`).
  * Slices the matching WT stretch `wt_slice = ref_u[ref_start : ref_start + len(core)]`, checks every base of `core` is a valid IUPAC code, and collects the set of 0-indexed codons `(ref_start + idx) // 3` where `c_mut != c_wt` into `diff_codons`.
  * Checks `len(diff_codons) == int(row["n_mut_codons"])` — immediately catching any frameshift, misaligned codon, or missing/extra mutation!
* **Type IIS recognition-site hazard audit (lines 393–418):**
  Calls `scan_type_iis_hazards(oligo_df, ref_u, enzyme=config.enzyme)`: WT internal sites become fatal `errors` (`type_iis_wt`), while probabilistic NNK-induced sites become `warnings` (`type_iis_nnk`) complete with cleavage percentage and silent-swap suggestion.
* **Lines 420–442:** Computes cost summary, packs key metrics into `summary`, and returns `QCReport(passed=len(errors) == 0, ...)`.

---

## Assembly Simulation & Shared Variant Metrics: `src/gg_nnk/simulate.py`

Open [`src/gg_nnk/simulate.py`](src/gg_nnk/simulate.py). One of the cleanest architectural decisions in `gg-nnk` lives here: **simulated libraries (`simulate.py`), empirical Amplicon-EZ reads (`qc.py`), and epPCR simulations (`paper/analysis/eppcr_models.py`) all pass through the exact same `summarize_variant_counts()` function and produce the exact same `LibrarySummary` object.** That guarantees zero metric drift between simulation and real sequencing data.

### `LibrarySummary` and Shannon Entropy Helper (Lines 16–36)

* `LibrarySummary` (lines 16–27) holds the library name, WT reference(s), full classified `variant_df`, `aa_counts` (`L_aa × 21`), `single_aa_counts` (`L_aa × 21`), `pos_mut_rate`, `nt_spectrum` (`4 × 4`), and the `metrics` summary dictionary.
* `_shannon_entropy_bits` (lines 30–35) filters to `counts > 0` (avoiding `0 * log2(0) = NaN`), normalizes to probabilities `p`, and returns $-\sum p \log_2 p$.

### The Shared Variant Classifier & Metrics Engine (Lines 38–288)

**Lines 38–287 — `summarize_variant_counts`:**
Takes any `{nt_seq: read_count}` dictionary (which collapses duplicate identical reads first — huge speed win because WT and common variants only get translated and aligned once, then weighted by `cnt_i`!):
* **Lines 52–72 — Setup:** Accepts either a single WT string or a `{name: seq}` dictionary of multiple alleles (like `AVR-PikD`, `AVR-PikA L1/L3`, `AVR-PikA L2`). Verifies all references share the same length, pre-translates each WT allele (`ref_aas`), pre-builds integer index maps (`aa_to_col`, `base_to_idx`), and allocates zero-filled `int64` NumPy accumulators (`aa_mat`, `single_aa_mat`, `pos_mut_counts`, `nt_spec`).
* **Lines 83–188 — Main classification loop (one iteration per unique DNA sequence):**
  * **Lines 90–106 (`ambiguous_N`):** Any sequence with `N` or non-`ACGT` characters is recorded immediately and skipped from translation.
  * **Lines 108–124 (`frameshift_indel`):** Any sequence whose length differs from `ref_len` is classified as a frameshift/indel (`is_frameshift=True`) and skipped from in-frame translation.
  * **Lines 126–141 — Closest-reference assignment (multi-allele support):** For a single reference, simply counts nucleotide mismatches against `ref_items[0]`. For multiple alleles, loops over every reference in `ref_items` and picks the allele with the smallest nucleotide Hamming distance (`d = sum(a != b for a, b in zip(seq_u, rnt))`). That way a single-mutant derived from `AVR-PikA` is scored as 1 mutation relative to `AVR-PikA` rather than 4+ mutations relative to `AVR-PikD`!
  * **Lines 143–147 — 12-channel nucleotide spectrum:** For every mismatched base `(b_wt, b_mut)`, adds `cnt_i` to `nt_spec[base_to_idx[b_wt], base_to_idx[b_mut]]`.
  * **Lines 149–168 — Protein translation & mutually exclusive fate assignment:** Translates `seq_u`, compares against `wt_aa_seq` to build `mut_positions = [(pos, aa_m), ...]`, and assigns fate in strict priority order:
    1. `n_nt_muts == 0` → `"wt"`
    2. `n_aa_muts == 0` → `"synonymous"` (DNA changed, protein identical)
    3. `has_stop` (`"*" in aa_seq`) → `"premature_stop"` (checked *before* `"missense"`, so a clone with 2 missense mutations + 1 stop is honestly counted as a dead premature stop!)
    4. Otherwise → `"missense"` (productive full-length variant!).
  * **Lines 170–174 — Accumulating matrices:** For each `(pos, aa_m)` in `mut_positions`, adds `cnt_i` to `aa_mat` and `pos_mut_counts[pos]`, and if `n_aa_muts == 1`, also adds `cnt_i` to `single_aa_mat`.
* **Lines 190–205:** Sorts `variant_df` by descending read count and wraps the NumPy matrices in labeled pandas DataFrames (`1..n_aa` 1-indexed positions!).
* **Lines 206–235 — Completeness & per-site effective alphabet ($N_{\text{eff}}$):**
  Iterates over each residue `pos = 0..n_aa-1` and the 19 non-WT sense amino acids (relative to `primary_aa`, skipping `wt_a` and `"*"`). Counts how many of the `19 * n_aa` possible substitutions were observed across all reads (`observed_all_reads`) and strictly in single-AA mutants (`observed_single_only`), records missing substitutions like `"C72H"`, and computes per-site Shannon entropy `_shannon_entropy_bits(arr)` over the 19 non-WT counts.
* **Lines 237–276 — Final summary metrics:**
  * Transitions (`A↔G` = indices `0↔2`; `C↔T` = indices `1↔3`) divided by transversions (`nt_spec.sum() - ts`) gives `ts_tv_ratio`.
  * `mean_aa_muts` averages `n_aa_muts` over `full_length_reads`.
  * `effective_alphabet_neff = 2.0 ** mean_H` exponentiates the mean per-site entropy into effective amino acids.
  * `unique_missense_aa` counts distinct protein sequences among productive missense reads (`missense_df["aa_seq"].nunique()`).

### Fast Degenerate-Base Expansion & Assembly Simulator (Lines 290–417)

**Lines 290–317 — `_sample_degenerate_sequences`:**
How do you randomly expand `NNK` across 50,000 simulated fragments in milliseconds instead of waiting 30 seconds for Python string loops?
* **Lines 297–301:** Converts every ambiguous IUPAC code's allowed bases into a tiny NumPy `uint8` ASCII byte array (e.g., `"K"` → `[71, 84]` for `'G'`, `'T'`).
* **Lines 306–310:** Packs all template strings for that fragment tier into a 2D `uint8` array `tmpl_arr` of shape `(n_templates, seq_len)`, then indexes `out = tmpl_arr[chosen_indices].copy()` to create a `(n_samples, seq_len)` byte matrix in one shot.
* **Lines 311–315:** For each ambiguous IUPAC code (`N`, `K`, etc.), `mask = (out == ord(code))` locates every cell holding that letter across *all* 50,000 fragments simultaneously, and `out[mask] = choices[rng.integers(0, len(choices), size=n_hits)]` fills them all in compiled C!
* **Line 317:** Decodes each row back to a plain Python DNA string (`row.tobytes().decode("ascii")`).

**Lines 320–416 — `simulate_library`:**
Models the actual bench workflow step by step:
* **Lines 346–360 — Transformant allocation across sub-libraries:** Normalizes `ratios` (`w_0, w_1, w_2`) and `sublibrary_weights` (equimolar by default, or skewed to simulate pooling imbalance), then draws how many assembled colonies come from each sub-library via `rng.multinomial(n_transformants, lib_w)`.
* **Lines 363–397 — Per-fragment independent sampling:** Inside each sub-library, loops fragment by fragment:
  * **Lines 373–379:** Checks which mutation tiers (`0`, `1`, `2`) exist for this fragment and re-normalizes `tier_probs` over those tiers (so a constant fragment with only WT tier `0` automatically gets probability `1.0` for WT!).
  * **Lines 381–391:** Draws each clone's mutation tier (`chosen_tiers`), groups clones belonging to each tier via `np.nonzero(chosen_tiers == t)[0]`, uniformly picks a random template oligo within that tier, and expands all `NNK` bases in bulk using `_sample_degenerate_sequences`.
  * **Lines 393–397:** Appends the internal `3'-oh` to every fragment except the last one (reconstructing the WT junction sequence between fragments).
* **Lines 399–407 — Stitching clones & optional oligo synthesis deletions:** Concatenates each clone's fragments into a full CDS. If `p_del_per_nt > 0`, draws `n_dels ~ Binomial(len(cds), p_del_per_nt)` and deletes `n_dels` random positions without replacement.
* **Lines 409–416 — Sequencing readout:** Draws `n_reads` indices **with replacement** from `0..pool_size-1` (modeling PCR + Illumina sampling of the transformed library — capturing bottlenecking if `n_transformants` is small!), counts unique sequences, and delegates to `summarize_variant_counts`.

---

## Amplicon-EZ Paired-End Merging & Multi-Allele QC: `src/gg_nnk/qc.py`

Open [`src/gg_nnk/qc.py`](src/gg_nnk/qc.py). External merging binaries (PEAR, FLASH, BBMerge) are annoying to install across Mac/Linux/Windows and break reproducibility in notebooks. Because Amplicon-EZ produces short, heavily overlapping paired-end reads (2×250 bp across a ~300–400 bp amplicon), we can write a fast, exact, zero-dependency merger in ~100 lines of pure Python.

### File Streaming and Fuzzy Flank Anchoring (Lines 16–44)

**Lines 16–20 — `_open_fastq`:** Transparently opens `.fastq.gz` with `gzip.open(..., "rt")` or plain `.fastq` with `Path.open`, streaming line by line without loading large files into RAM.

**Lines 23–43 — `_find_anchor`:**
To extract the CDS cleanly between known vector flanking sequences (`flank_5p` and `flank_3p`):
* **Lines 25–27 (fast path):** Tries exact `seq.find(anchor)` first — succeeds in microseconds on ~98% of reads.
* **Lines 28–43 (fuzzy fallback):** If a single Illumina sequencing error fell inside the 9–10 bp vector flank, an exact search would discard a perfectly good mutant read. Instead, slides `anchor` across `seq`, counting mismatches with an early break (`if mm >= best_mm: break`) and returning immediately on the first 1-mismatch hit (`if best_mm == 1: return best_pos`).

### Paired-End Merging via 12-mer Offset Voting (Lines 46–156)

**Lines 46–155 — `merge_paired_read`:**
* **Lines 61–67:** Uppercases `R1`, reverse-complements `R2` onto the top strand (`s2 = rev_comp(r2_seq.upper())`), and reverses `R2`'s quality string (`q2 = r2_qual[::-1]`) so every quality character stays paired with its exact nucleotide.
* **Lines 69–85 — The 12-mer offset-voting trick:**
  If `s1` and `s2` overlap at true alignment shift `offset = pos_in_s1 - pos_in_s2`, then any matching 12-mer at `s1[i:i+12]` and `s2[j:j+12]` satisfies `i - j == offset`.
  * Lines 72–76 index **every** 12-mer of `s2` (`step = 1`, skipping any containing `N`) into a dictionary `s2_index[kmer] = j`.
  * Lines 78–82 probe `s1` every **4 bp** (`range(0, l1 - k + 1, 4)`) and increment `offset_votes[i - j] += 1`.
  * *Why step=1 on `s2` and step=4 on `s1`?* Because every position of `s2` is indexed, regardless of whether the true offset is `0, 1, 2, or 3 mod 4`, every 4th base of `s1` still lands on an indexed 12-mer of `s2`! That cuts probing time by 4× without losing any sensitivity on ~100–250 bp overlaps.
* **Lines 87–107 — Verifying the top 2 candidate offsets:**
  For each of the 2 highest-voted offsets (`offset_votes.most_common(2)`):
  * Computes exact overlap start in each read: if `offset >= 0`, `s2` begins inside `s1` (`ov_start_1 = offset, ov_start_2 = 0`); if `offset < 0` (read-through past the adapter!), `s1` begins inside `s2` (`ov_start_1 = 0, ov_start_2 = -offset`). Both cases collapse neatly into `max(0, offset)` and `max(0, -offset)` (lines 91–92)!
  * Overlap length is `ov_len = min(l1 - ov_start_1, l2 - ov_start_2)`. Rejects overlaps `< min_overlap` (20 bp) or with `mm_rate > max_mismatch_rate` (20%), scoring valid candidates by `ov_len * (1 - mm_rate)` (number of matching bases).
* **Lines 109–155 — Phred+33 Q-score-weighted consensus:**
  * Lines 114–115 grab the non-overlapping 5' overhang (`prefix_seq`, `prefix_q`).
  * Lines 119–141 walk every base across the overlap, decoding Phred quality via `ord(char) - 33`:
    * Agree (`b1 == b2`): keep the base and boost quality to `min(41, p1 + p2)` (two independent measurements multiply error probabilities, so Phred scores add!).
    * One read is `"N"`: trust the non-`"N"` read and its quality.
    * Disagree (`b1 != b2`): pick the higher-quality read **only if** its Phred score is `>= min_consensus_q` (20, i.e., 99% base accuracy); otherwise call `"N"`. Set the merged quality to `|p1 - p2|` (Bayes ratio of error probabilities in log space!). Exact ties become `"N"` with quality `0`.
  * Lines 143–155 attach the non-overlapping 3' overhang (`suffix_seq`, `suffix_q`), compute `mean_q` across the merged read, and return `(merged, mean_q)`.

### Reference Loading and Streaming FASTQ Analysis (Lines 158–268)

**Lines 158–178 — `load_reference_fastas`:** Flexible loader accepting a single path, a list of FASTA paths (for multi-allele pools like AVR-PikD + AVR-PikA), or a `{name: path_or_dna}` mapping.

**Lines 181–267 — `analyze_amplicon_fastq`:**
* Lines 213–229 open both FASTQ files simultaneously and read 4 lines per record (header, sequence, `+`, quality), stopping cleanly at EOF or optional `max_reads` (used for depth-matched downsampling controls!).
* Lines 231–258 run the funnel: merge (`merge_paired_read`) → quality filter (`mean_q >= min_mean_q`) → locate `flank_5p` (`p5`) → search **strictly downstream of `cds_start = p5 + len(f5)`** for `flank_3p` (`p3_rel`) → slice `cds = merged_seq[cds_start : cds_start + p3_rel]` → increment `cds_counts[cds] += 1`. Every drop reason is tallied in `stats`.
* Lines 260–267 pass `cds_counts` straight to `summarize_variant_counts`, attach `stats` under `summary.metrics["read_processing"]`, and return `(summary, stats)`.

---

## Diagnostic Plotting & Command-Line Tool: `src/gg_nnk/plots.py` & `src/gg_nnk/cli.py`

### Unified Diagnostic Plots (`src/gg_nnk/plots.py`)

Open [`src/gg_nnk/plots.py`](src/gg_nnk/plots.py). Every function takes an optional `ax` (so callers can either plot standalone in a notebook OR embed into multi-panel manuscript figures!) and consumes `LibrarySummary`:

* **`_set_clean_style` (lines 15–17):** Removes top and right plot borders for clean journal aesthetics.
* **`plot_mutation_heatmap` (lines 20–70):** Transposes `aa_counts` (or `single_aa_counts`) to `(21, L_aa)` (line 33), optionally applies `np.log10(mat + 1.0)` (line 34 — adding `1` keeps zero counts mapped cleanly to `0.0`), renders with `imshow(..., interpolation="nearest")`, and overlays white dots with thin black outlines at the WT residue of every column (lines 41–49). Automatically picks x-tick spacing (`step = 10` for genes $\ge 60$ aa, else `5`) labeled 1-indexed (`x + 1`).
* **`plot_positional_coverage` (lines 73–123):** Plots `pos_mut_rate * 100` as bars with a dashed mean line. If `fragments_df` is supplied (lines 90–115), walks each sub-library with a running `cursor` and computes each 4-nt junction's exact midpoint in 1-indexed residue coordinates: `(cursor + 2.0) / 3.0 + 0.5` (line 101 — since nucleotide `0..2` is codon 1 centered at `1.0`, nucleotide center `cursor + 2.0` divided by 3 plus `0.5` lands right on the affected residue!). Draws color-coded downward triangles (`v`) staggered slightly in height by sub-library (`y_top * (0.94 + 0.04 * (lib_id - 1))`) so overlapping markers remain legible.
* **`plot_edit_distance_hist` (lines 126–159):** Accepts either one `LibrarySummary` or a list (lines 133–136). Computes bar horizontal offsets `(i - (n - 1) / 2) * width` (line 149) so grouped bars for Simulated vs. Observed sit centered cleanly over each integer `k = 0..max_k`.
* **`plot_variant_fate_breakdown` (lines 162–213):** Builds a 100% stacked horizontal bar chart by accumulating `left += vals` across the 6 fate categories (lines 186–204), hiding `ambiguous_N` if `< 0.05%` and printing centered bold percentage labels inside any bar segment `>= 6%` wide (choosing white text on dark blue/red segments and black text on light segments, line 201).
* **`plot_nt_spectrum` (lines 216–259):** Orders the 12 substitution channels with the 4 transitions first and 8 transversions second (lines 230–234), draws a vertical dotted divider at `x = 3.5` (line 250), and annotates each library's legend entry with its `Ts/Tv` ratio.
* **`plot_library_dashboard` (lines 262–283):** Combines the four main diagnostic plots into a 3-row GridSpec (`heatmap` spanning row 0, `positional coverage` spanning row 1, `edit distance` + `fate breakdown` side by side on row 2) and optionally saves at 200 DPI.

### Command-Line Interface (`src/gg_nnk/cli.py`)

Open [`src/gg_nnk/cli.py`](src/gg_nnk/cli.py). `cli.py` is intentionally thin — zero biological logic lives here; it only parses command-line flags, calls the package functions above, saves files, and prints either human-readable text or `--json`:

* **`_cmd_plan` (lines 23–47):** Loads `DesignConfig`, calls `plan_fragments`, saves `fragments.csv`.
* **`_cmd_build` (lines 50–110):** Resolves `mutable_codons` & `codon_map`; uses `--fragments` CLI override > `cfg.fragments_override` > `plan_fragments` (lines 57–65); runs `generate_mutant_fragments` → `generate_primer_dataframe` → `assemble_oligos` → `export_order_files` → `compare_pooling_costs`; writes `fragments.csv` and `cost_summary.json`.
* **`_cmd_verify` (lines 113–137):** Reads `oligo_df.csv`, `primers.csv`, and `idt_oligo_order.xlsx` (if present), runs `verify_library`, saves `qc_report.json`, and returns exit code `0` if `report.passed` else `1` (so shell scripts and automated workflows halt immediately on QC errors).
* **`_cmd_simulate` (lines 140–180):** Parses `"60:20:20"` into a 3-tuple of floats (lines 148–151), runs `simulate_library`, saves `simulated_variants.csv`, `simulation_metrics.json`, and `simulation_dashboard.png`.
* **`_cmd_qc` (lines 183–222):** Loads one or more reference FASTAs (`nargs="+"`), runs `analyze_amplicon_fastq`, saves gzipped `variant_counts.csv.gz`, `aa_substitution_counts.csv`, `qc_metrics.json`, and `qc_dashboard.png`.
* **`build_parser` & `main` (lines 225–287):** Uses Python's standard-library `argparse` subparsers, attaching each subcommand's handler via `set_defaults(func=...)` so `main()` simply parses arguments and executes `int(args.func(args))`.

---

## Automated Verification Suite (`tests/`)

Every subtle coordinate rule and edge case described above is locked down by **15 automated `pytest` tests** (`tests/test_design.py`, `tests/test_handles.py`, `tests/test_mutate.py`, `tests/test_qc.py`, `tests/test_validate_and_simulate.py`), including:
* Base-for-base circular plasmid reconstruction of the 7,662 bp `pJOG417-CEN_stop_AVR-PikD.gb` reference plasmid via `digest_acceptor_vector` + `assemble_sublibrary_insilico` + `circular_sequences_equal`.
* Repeat-safe coordinate resolution on an artificial tandem-repeat LRR coding sequence where `ref_seq.find()` would fail.
* Targeted conserved-junction 1-sublibrary planning vs. 3× staggered planning with 100% single and pairwise codon coverage.
* Rejection of pairwise cross-dimers, handle–enzyme junction BsaI creation, and template-mispriming primers inside both `check_orthogonality` and `verify_library`.
* Detection and silent-swap suggestion for WT and NNK-induced BsaI hazards.
* Pure-Python Q-score-weighted paired-end merging and multi-allele Amplicon-EZ assignment.
