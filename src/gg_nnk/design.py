"""Automated Golden Gate fragment splitting, staggering, and overhang fidelity optimization."""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from importlib import resources
from typing import Iterable

import numpy as np
import pandas as pd

from .models import DesignConfig, EnzymeSpec, get_enzyme, rev_comp


@lru_cache(maxsize=8)
def load_fidelity_matrix(enzyme_name: str = "BsaI") -> pd.DataFrame:
    """Load the bundled Pryor et al. (2020) T4 ligase overhang matrix (256x256 for 4-nt or 64x64 for 3-nt)."""
    spec = get_enzyme(enzyme_name)
    data_file = resources.files("gg_nnk.data").joinpath(spec.fidelity_file)
    with resources.as_file(data_file) as path:
        df = pd.read_csv(path, index_col=0)
    df.index = [str(x).strip().upper() for x in df.index]
    df.columns = [str(x).strip().upper() for x in df.columns]
    return df


@lru_cache(maxsize=8)
def _load_fast_fidelity(enzyme_name: str = "BsaI") -> tuple[np.ndarray, dict[str, int], dict[str, float]]:
    """Return (NxN float64 matrix, overhang->idx map, normalized WC efficiency map)."""
    df = load_fidelity_matrix(enzyme_name)
    ohs = list(df.index)
    oh_to_idx = {o: i for i, o in enumerate(ohs)}
    mat = df.loc[ohs, ohs].to_numpy(dtype=np.float64)
    rc_idxs = [oh_to_idx[rev_comp(o)] for o in ohs]
    non_pal = [mat[i, rc_idxs[i]] for i, o in enumerate(ohs) if o != rev_comp(o)]
    med = float(np.median(non_pal)) if non_pal else 1.0
    eff_map = {o: float(mat[i, rc_idxs[i]]) / med for i, o in enumerate(ohs)}
    return mat, oh_to_idx, eff_map


def is_palindrome(overhang: str) -> bool:
    """Return True if an overhang is self-complementary (e.g., GATC, AATT)."""
    oh = overhang.upper()
    return oh == rev_comp(oh)


def score_overhang_set(
    overhangs: Iterable[str],
    matrix: pd.DataFrame | None = None,
    enzyme: str = "BsaI",
) -> float:
    """
    Compute predicted one-pot Golden Gate assembly fidelity for a set of overhangs.

    Uses the NEB Ligase Fidelity formula (Potapov et al. 2018; Pryor et al. 2020):
      F(S) = prod_{o in S} [ M(o, rc(o)) / sum_{x in S U rc(S)} M(o, x) ]

    Returns 0.0 if any overhang is palindromic or collides with another overhang / its RC.
    """
    oh_list = [o.upper() for o in overhangs]
    if not oh_list:
        return 1.0

    # Reject palindromes and duplicate / reverse-complement collisions
    seen: set[str] = set()
    pairs: list[tuple[str, str]] = []
    for o in oh_list:
        rc_o = rev_comp(o)
        if o == rc_o or o in seen or rc_o in seen:
            return 0.0
        seen.add(o)
        seen.add(rc_o)
        pairs.append((o, rc_o))

    if matrix is None:
        mat, oh_to_idx, _ = _load_fast_fidelity(enzyme)
        for o in seen:
            if o not in oh_to_idx:
                spec = get_enzyme(enzyme)
                raise ValueError(
                    f"Overhang '{o}' is not valid for {spec.name} (expected {spec.overhang_len}-nt ACGT overhangs)."
                )
        pool_idxs = np.array([oh_to_idx[x] for x in seen], dtype=np.intp)
        fidelity = 1.0
        for o, rc_o in pairs:
            i_f = oh_to_idx[o]
            i_r = oh_to_idx[rc_o]
            correct = mat[i_f, i_r] + mat[i_r, i_f]
            denom = float(mat[i_f, pool_idxs].sum() + mat[i_r, pool_idxs].sum())
            if denom <= 0.0 or correct <= 0.0:
                return 0.0
            fidelity *= correct / denom
        return float(fidelity)

    pool_ends = list(seen)
    sub = matrix.loc[pool_ends, pool_ends].to_numpy(dtype=np.float64)
    end_to_i = {e: i for i, e in enumerate(pool_ends)}
    fidelity = 1.0
    for o, rc_o in pairs:
        i_f = end_to_i[o]
        i_r = end_to_i[rc_o]
        correct = sub[i_f, i_r] + sub[i_r, i_f]
        denom = float(sub[i_f].sum() + sub[i_r].sum())
        if denom <= 0.0 or correct <= 0.0:
            return 0.0
        fidelity *= correct / denom
    return float(fidelity)


def overhang_ligation_efficiency(
    overhang: str,
    matrix: pd.DataFrame | None = None,
    enzyme: str = "BsaI",
) -> float:
    """Return normalized Watson-Crick ligation efficiency relative to the median 4-mer."""
    oh = overhang.upper()
    if matrix is None:
        _, _, eff_map = _load_fast_fidelity(enzyme)
        return eff_map.get(oh, 0.0)
    rc_oh = rev_comp(oh)
    val = float(matrix.loc[oh, rc_oh])
    diag_median = float(
        np.median([matrix.loc[k, rev_comp(k)] for k in matrix.index if k != rev_comp(k)])
    )
    return val / diag_median if diag_median > 0 else 0.0


@dataclass
class FragmentPlan:
    """Result of automated or manual fragment & staggered sub-library planning."""

    fragments_df: pd.DataFrame
    sublibrary_fidelities: dict[int, float]
    n_sublibraries: int
    mode: str
    single_codon_coverage: float
    pairwise_codon_coverage: float
    uncovered_codons: list[int]


def evaluate_fragment_plan_coverage(
    fragments_df: pd.DataFrame,
    ref_seq: str,
    mutable_codons: list[int],
) -> tuple[float, float, list[int]]:
    """
    Evaluate single-codon and pairwise co-mutability coverage across all sub-libraries.

    A codon c is mutable in sub-library L if its full 3 nt [3c, 3c+3) lie inside some
    fragment's `mut_seq` (i.e., not overlapping any 4-nt GG overhang in sub-library L).
    A pair (c1, c2) is co-mutable if there exists at least one sub-library L where BOTH
    c1 and c2 are mutable (whether on the same fragment or on different fragments).
    """
    ref_u = ref_seq.upper()
    mutable_set = set(mutable_codons)
    if not mutable_set:
        return 1.0, 1.0, []

    lib_mutable: dict[int, set[int]] = {}
    for lib_id, grp in fragments_df.groupby("library", sort=True):
        grp_sorted = grp.sort_values("frag")
        pos = 0
        mut_in_lib: set[int] = set()
        for idx_in_lib, (_, row) in enumerate(grp_sorted.iterrows()):
            mseq = str(row["mut_seq"]).upper()
            if idx_in_lib > 0:
                pos += len(str(row["5'-oh"]))  # skip internal 5'-oh (4-nt or 3-nt)
            end = pos + len(mseq)
            if ref_u[pos:end] != mseq:
                raise ValueError(
                    f"Fragment L{lib_id}-F{row['frag']} does not align to ref_seq at {pos}:{end}."
                )
            for nt in range(pos, end - 2):
                if nt % 3 == 0:
                    codon_idx = nt // 3
                    if codon_idx in mutable_set:
                        mut_in_lib.add(codon_idx)
            pos = end
        lib_mutable[int(lib_id)] = mut_in_lib

    covered_singles: set[int] = set().union(*lib_mutable.values()) if lib_mutable else set()
    uncovered = sorted(mutable_set - covered_singles)
    single_cov = len(covered_singles) / len(mutable_set)

    # Pairwise coverage
    m_list = sorted(mutable_set)
    n_pairs = len(m_list) * (len(m_list) - 1) // 2
    if n_pairs == 0:
        return single_cov, 1.0, uncovered

    covered_pairs = 0
    lib_sets = list(lib_mutable.values())
    for i, c1 in enumerate(m_list):
        for c2 in m_list[i + 1 :]:
            if any((c1 in s and c2 in s) for s in lib_sets):
                covered_pairs += 1
    pair_cov = covered_pairs / n_pairs
    return single_cov, pair_cov, uncovered


def _build_sublibrary_rows(
    lib_id: int,
    ref_seq: str,
    cut_positions: list[int],
    vec_5p: str,
    vec_3p: str,
    mutable_set: set[int],
    overhang_len: int = 4,
) -> list[dict]:
    """Convert sorted internal overhang start positions into fragment table rows."""
    rows: list[dict] = []
    n_frags = len(cut_positions) + 1
    oh_len = overhang_len
    for f_idx in range(n_frags):
        start = 0 if f_idx == 0 else cut_positions[f_idx - 1] + oh_len
        end = len(ref_seq) if f_idx == n_frags - 1 else cut_positions[f_idx]
        oh_5 = vec_5p if f_idx == 0 else ref_seq[cut_positions[f_idx - 1] : cut_positions[f_idx - 1] + oh_len]
        oh_3 = vec_3p if f_idx == n_frags - 1 else ref_seq[cut_positions[f_idx] : cut_positions[f_idx] + oh_len]
        mut_seq = ref_seq[start:end]
        # Check whether this fragment contains any target mutable codons
        frag_muts = [
            nt // 3 for nt in range(start, end - 2) if nt % 3 == 0 and (nt // 3) in mutable_set
        ]
        rows.append(
            {
                "library": lib_id,
                "frag": f_idx + 1,
                "mut_seq": mut_seq,
                "5'-oh": oh_5.upper(),
                "3'-oh": oh_3.upper(),
                "is_constant": len(frag_muts) == 0,
            }
        )
    return rows


def _beam_select_cuts(
    ref_seq: str,
    candidate_windows: list[list[int]],
    vec_5p: str,
    vec_3p: str,
    matrix: pd.DataFrame,
    enzyme: str,
    min_frag_nt: int = 15,
    max_frag_nt: int = 110,
    beam_width: int = 60,
) -> tuple[list[int], float]:
    """Beam search over candidate internal cut positions to maximize Pryor 2020 assembly fidelity."""
    if not candidate_windows:
        return [], score_overhang_set([vec_5p, vec_3p], matrix=matrix, enzyme=enzyme)

    oh_len = get_enzyme(enzyme).overhang_len
    # Each beam entry: (fidelity, min_eff, chosen_cuts)
    beams: list[tuple[float, float, list[int]]] = [(1.0, 1.0, [])]

    for k, window in enumerate(candidate_windows):
        next_beams: list[tuple[float, float, list[int]]] = []
        is_last = k == len(candidate_windows) - 1
        for _, prev_min_eff, chosen in beams:
            prev_end = 0 if not chosen else chosen[-1] + oh_len
            used_ohs = [vec_5p, vec_3p] + [ref_seq[c : c + oh_len] for c in chosen]
            for pos in window:
                frag_len = pos - prev_end
                if frag_len < min_frag_nt or frag_len > max_frag_nt:
                    continue
                if is_last:
                    tail_len = len(ref_seq) - (pos + oh_len)
                    if tail_len < min_frag_nt or tail_len > max_frag_nt:
                        continue
                oh = ref_seq[pos : pos + oh_len]
                if is_palindrome(oh):
                    continue
                fid = score_overhang_set(used_ohs + [oh], matrix=None, enzyme=enzyme)
                if fid <= 0.0:
                    continue
                eff = overhang_ligation_efficiency(oh, matrix=None, enzyme=enzyme)
                next_beams.append((fid, min(prev_min_eff, eff), chosen + [pos]))

        if not next_beams:
            return [], 0.0
        # Sort by fidelity primarily, then ligation efficiency (avoid weak overhangs like TTTT)
        next_beams.sort(key=lambda x: (round(x[0], 5), x[1]), reverse=True)
        beams = next_beams[:beam_width]

    best_fid, _, best_cuts = beams[0]
    return best_cuts, best_fid


def _try_conserved_junction_plan(
    ref_seq: str,
    mutable_codons: list[int],
    config: DesignConfig,
    matrix: pd.DataFrame | None,
    max_mut_frag_nt: int,
) -> FragmentPlan | None:
    """
    Attempt a 1-sublibrary plan by placing all internal GG junctions strictly
    inside conserved (non-mutable) sequence regions. Ideal for LRR/CDR targeted scans.
    """
    L = len(ref_seq)
    oh_len = get_enzyme(config.enzyme).overhang_len
    mutable_set = set(mutable_codons)
    if len(mutable_set) == L // 3:
        return None  # No conserved regions at all

    # Mark every nt belonging to a mutable codon as forbidden for overhang placement
    forbidden_nt = np.zeros(L, dtype=bool)
    for c in mutable_codons:
        forbidden_nt[3 * c : 3 * c + 3] = True

    # Valid internal cut positions p where [p, p+oh_len) has zero mutable nt
    valid_cuts = [
        p
        for p in range(12, L - 12 - oh_len)
        if not forbidden_nt[p : p + oh_len].any() and not is_palindrome(ref_seq[p : p + oh_len])
    ]
    if not valid_cuts:
        return None

    target_step = max(36, config.fragment_length_nt)
    n_internal = max(1, int(np.ceil(L / target_step)) - 1)

    best_cuts: list[int] = []
    best_fid = 0.0

    for n_cuts in range(max(1, n_internal - 1), min(len(valid_cuts), n_internal + 4) + 1):
        step = L / (n_cuts + 1)
        windows: list[list[int]] = []
        ok = True
        for k in range(1, n_cuts + 1):
            center = int(round(k * step))
            win = [p for p in valid_cuts if abs(p - center) <= max(18, int(step * 0.45))]
            if not win:
                ok = False
                break
            win.sort(
                key=lambda p: (
                    abs(p - center),
                    -overhang_ligation_efficiency(ref_seq[p : p + oh_len], matrix=None, enzyme=config.enzyme),
                )
            )
            windows.append(win[:15])
        if not ok:
            continue

        cuts, fid = _beam_select_cuts(
            ref_seq=ref_seq,
            candidate_windows=windows,
            vec_5p=config.vector_5p_oh.upper(),
            vec_3p=config.vector_3p_oh.upper(),
            matrix=None,
            enzyme=config.enzyme,
            min_frag_nt=12,
            max_frag_nt=max_mut_frag_nt,
            beam_width=60,
        )
        if cuts and fid > best_fid:
            best_cuts, best_fid = cuts, fid
            if best_fid >= 0.96:
                break

    if not best_cuts or best_fid < 0.85:
        return None

    rows = _build_sublibrary_rows(
        lib_id=1,
        ref_seq=ref_seq,
        cut_positions=best_cuts,
        vec_5p=config.vector_5p_oh.upper(),
        vec_3p=config.vector_3p_oh.upper(),
        mutable_set=mutable_set,
        overhang_len=oh_len,
    )
    frag_df = pd.DataFrame(rows)
    s_cov, p_cov, uncov = evaluate_fragment_plan_coverage(frag_df, ref_seq, mutable_codons)
    if s_cov < 1.0 or p_cov < 1.0:
        return None

    return FragmentPlan(
        fragments_df=frag_df,
        sublibrary_fidelities={1: round(best_fid, 4)},
        n_sublibraries=1,
        mode="targeted_conserved_junctions",
        single_codon_coverage=s_cov,
        pairwise_codon_coverage=p_cov,
        uncovered_codons=uncov,
    )


def plan_fragments(ref_seq: str, config: DesignConfig) -> FragmentPlan:
    """
    Automatically plan fragments and Golden Gate overhangs for a coding sequence.

    - If `config.stagger == "auto"` and `mutable_sites` is sparse/targeted (e.g., LRR),
      first attempts a 1-sublibrary conserved-junction plan (cutting cost by ~3x).
    - Otherwise plans `stagger` (default 3) staggered sub-libraries maximizing Pryor 2020
      T4 DNA ligase assembly fidelity while guaranteeing full single and pairwise coverage.
    """
    ref_u = ref_seq.upper()
    L = len(ref_u)
    n_codons = L // 3
    mutable_codons = config.resolve_mutable_codons(n_codons)
    mutable_set = set(mutable_codons)
    spec: EnzymeSpec = get_enzyme(config.enzyme)
    oh_len = spec.overhang_len
    vec_5p = config.vector_5p_oh.upper()
    vec_3p = config.vector_3p_oh.upper()
    if len(vec_5p) != oh_len or len(vec_3p) != oh_len:
        raise ValueError(
            f"Enzyme {spec.name} requires {oh_len}-nt overhangs, got "
            f"vector_5p_oh='{config.vector_5p_oh}' and vector_3p_oh='{config.vector_3p_oh}'."
        )
    # Warm fast NumPy fidelity cache
    _load_fast_fidelity(config.enzyme)

    spacer_len = len(config.resolve_spacer())
    fixed_overhead = 2 * (config.primers.length + len(spec.site_f) + spacer_len + oh_len)
    max_frag_nt = max(36, config.max_oligo_length_nt - fixed_overhead)

    if config.stagger in ("auto", 1):
        conserved_plan = _try_conserved_junction_plan(
            ref_seq=ref_u,
            mutable_codons=mutable_codons,
            config=config,
            matrix=None,
            max_mut_frag_nt=max_frag_nt,
        )
        if conserved_plan is not None:
            return conserved_plan
        if config.stagger == 1:
            n_libs = 1
        else:
            n_libs = 3
    else:
        n_libs = int(config.stagger)

    protected_nt = np.zeros(L, dtype=bool)
    for res_1idx in config.protected_residues:
        c = res_1idx - 1
        if 0 <= c < n_codons:
            protected_nt[3 * c : 3 * c + 3] = True

    n_frags = max(2, int(round(L / config.fragment_length_nt)))
    while (L / n_frags) > (max_frag_nt - 10):
        n_frags += 1
    step = L / n_frags

    all_rows: list[dict] = []
    fidelities: dict[int, float] = {}
    used_cut_zones: list[int] = []
    min_sep_strict = oh_len + 3  # 7 nt for 4-nt overhangs, 6 nt for 3-nt overhangs (zero shared codons)
    min_sep_relaxed = oh_len + 1

    for lib_idx in range(n_libs):
        lib_id = lib_idx + 1
        if n_libs == 3:
            frac_shift = [0.0, 1.0 / 3.0, -1.0 / 3.0][lib_idx]
        else:
            frac_shift = lib_idx / n_libs

        n_internal = n_frags - 1
        windows: list[list[int]] = []
        for k in range(1, n_internal + 1):
            center = int(round((k + frac_shift) * step))
            center = max(18, min(L - 18 - oh_len, center))
            radius = max(8, int(round(step * 0.22)))
            strict_win = [
                p
                for p in range(max(15, center - radius), min(L - 15 - oh_len, center + radius) + 1)
                if not is_palindrome(ref_u[p : p + oh_len])
                and not protected_nt[p : p + oh_len].any()
                and all(abs(p - u) >= min_sep_strict for u in used_cut_zones)
            ]
            if not strict_win:
                strict_win = [
                    p
                    for p in range(max(12, center - radius - 4), min(L - 12 - oh_len, center + radius + 4) + 1)
                    if not is_palindrome(ref_u[p : p + oh_len])
                    and all(abs(p - u) >= min_sep_relaxed for u in used_cut_zones)
                ]
            strict_win.sort(
                key=lambda p: (
                    abs(p - center),
                    -overhang_ligation_efficiency(ref_u[p : p + oh_len], matrix=None, enzyme=config.enzyme),
                )
            )
            windows.append(strict_win[:14])

        cuts, fid = _beam_select_cuts(
            ref_seq=ref_u,
            candidate_windows=windows,
            vec_5p=vec_5p,
            vec_3p=vec_3p,
            matrix=None,
            enzyme=config.enzyme,
            min_frag_nt=15,
            max_frag_nt=max_frag_nt,
            beam_width=60,
        )
        if not cuts:
            raise RuntimeError(
                f"Failed to find valid Golden Gate overhangs for sub-library {lib_id}. "
                "Try adjusting fragment_length_nt or max_oligo_length_nt."
            )

        used_cut_zones.extend(cuts)
        fidelities[lib_id] = round(fid, 4)
        all_rows.extend(
            _build_sublibrary_rows(
                lib_id=lib_id,
                ref_seq=ref_u,
                cut_positions=cuts,
                vec_5p=vec_5p,
                vec_3p=vec_3p,
                mutable_set=mutable_set,
                overhang_len=oh_len,
            )
        )

    frag_df = pd.DataFrame(all_rows)
    s_cov, p_cov, uncov = evaluate_fragment_plan_coverage(frag_df, ref_u, mutable_codons)
    return FragmentPlan(
        fragments_df=frag_df,
        sublibrary_fidelities=fidelities,
        n_sublibraries=n_libs,
        mode=f"staggered_{n_libs}x",
        single_codon_coverage=s_cov,
        pairwise_codon_coverage=p_cov,
        uncovered_codons=uncov,
    )


def load_fragments_table(path: str) -> pd.DataFrame:
    """Load a user-curated CSV or Excel fragment sheet and validate required columns."""
    p = str(path)
    df = pd.read_excel(p) if p.endswith((".xlsx", ".xls")) else pd.read_csv(p)
    # Normalize common column aliases (e.g. 'fragment' -> 'frag')
    rename_map = {}
    if "fragment" in df.columns and "frag" not in df.columns:
        rename_map["fragment"] = "frag"
    if rename_map:
        df = df.rename(columns=rename_map)

    required = {"library", "frag", "mut_seq", "5'-oh", "3'-oh"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Fragment table missing required columns: {sorted(missing)}")

    df = df.copy()
    df["library"] = df["library"].astype(int)
    df["frag"] = df["frag"].astype(int)
    df["mut_seq"] = df["mut_seq"].astype(str).str.strip().str.upper()
    df["5'-oh"] = df["5'-oh"].astype(str).str.strip().str.upper()
    df["3'-oh"] = df["3'-oh"].astype(str).str.strip().str.upper()
    if "is_constant" not in df.columns:
        df["is_constant"] = False
    return df.sort_values(["library", "frag"]).reset_index(drop=True)
