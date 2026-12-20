"""Vectorized epPCR library simulators (GeneMorph II Mutazyme II, Taq/Mn2+, and empirical oxo-dNTP)."""

from __future__ import annotations

from collections import Counter
from typing import Mapping

import numpy as np

from nnk_oligo.simulate import LibrarySummary, summarize_variant_counts
from info_density import (
    MUTAZYME_II_INDEL_SHARE,
    MUTAZYME_II_SPECTRUM,
    TAQ_MN_INDEL_SHARE,
    TAQ_MN_SPECTRUM,
)


def simulate_eppcr_library(
    ref_seq: str,
    muts_per_kb: float = 9.0,
    spectrum: Mapping[tuple[str, str], float] = MUTAZYME_II_SPECTRUM,
    indel_share: float = MUTAZYME_II_INDEL_SHARE,
    n_reads: int = 38_733,
    seed: int = 42,
    name: str = "GeneMorph_II_sim",
) -> LibrarySummary:
    """
    Simulate an error-prone PCR library on `ref_seq` at a given `muts_per_kb` mutation rate.

    Uses the base-specific mutational spectrum (e.g., Agilent GeneMorph II Mutazyme II Table II,
    Taq/Mn2+, or empirical oxo-dNTP spectrum) and frameshift indel fraction, outputting the exact
    same `LibrarySummary` container as `nnk_oligo.simulate` and `nnk_oligo.qc`.
    """
    rng = np.random.default_rng(seed)
    seq = ref_seq.upper()
    L = len(seq)
    bases = ["A", "C", "G", "T"]

    # Compute relative mutability of each base and conditional target probabilities
    base_weights = {}
    cond_probs = {}
    for b in bases:
        outs = [x for x in bases if x != b]
        ws = np.array([float(spectrum.get((b, x), 0.0)) for x in outs], dtype=float)
        tot = float(ws.sum())
        base_weights[b] = tot
        cond_probs[b] = (outs, ws / tot if tot > 0 else np.ones(3) / 3.0)

    # Site-specific relative mutation probability along ref_seq
    site_w = np.array([base_weights[ch] for ch in seq], dtype=float)
    site_p = site_w / site_w.sum()

    # Mean total mutational events per molecule (point substitutions + indels)
    lam_total = (muts_per_kb / 1000.0) * L
    lam_sub = lam_total * (1.0 - indel_share)
    lam_indel = lam_total * indel_share

    n_subs = rng.poisson(lam_sub, size=n_reads)
    n_indels = rng.poisson(lam_indel, size=n_reads)

    counts: Counter[str] = Counter()
    for i in range(n_reads):
        k_sub = int(n_subs[i])
        k_ind = int(n_indels[i])
        chars = list(seq)

        if k_sub > 0:
            k_eff = min(k_sub, L)
            positions = rng.choice(L, size=k_eff, replace=False, p=site_p)
            for pos in positions:
                outs, probs = cond_probs[chars[pos]]
                chars[pos] = str(rng.choice(outs, p=probs))

        if k_ind > 0:
            # 1-nt deletion (dominant in Mutazyme II: 4.8% del vs 0.7% ins)
            del_pos = int(rng.integers(0, len(chars)))
            del chars[del_pos]

        counts["".join(chars)] += 1

    return summarize_variant_counts(counts, seq, name=name)
