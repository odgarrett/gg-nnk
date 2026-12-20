"""Core data models, configuration loading, and DNA sequence utilities."""

from __future__ import annotations

import json
import re
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Literal

import yaml
from Bio import SeqIO

# Standard genetic code (DNA codons -> 1-letter amino acid, '*' for stop)
CODON_TABLE: dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

AA_ALPHABET: list[str] = list("ACDEFGHIKLMNPQRSTVWY*")

IUPAC_BASES: dict[str, tuple[str, ...]] = {
    "A": ("A",),
    "C": ("C",),
    "G": ("G",),
    "T": ("T",),
    "R": ("A", "G"),
    "Y": ("C", "T"),
    "S": ("G", "C"),
    "W": ("A", "T"),
    "K": ("G", "T"),
    "M": ("A", "C"),
    "B": ("C", "G", "T"),
    "D": ("A", "G", "T"),
    "H": ("A", "C", "T"),
    "V": ("A", "C", "G"),
    "N": ("A", "C", "G", "T"),
}

_COMPLEMENT_TABLE = str.maketrans(
    "ACGTRYSWKMBDHVNacgtryswkmbdhvn",
    "TGCAYRSWMKVHDBNtgcayrswmkvhdbn",
)


def rev_comp(seq: str) -> str:
    """Return the reverse complement of a DNA/IUPAC sequence."""
    return seq.translate(_COMPLEMENT_TABLE)[::-1]


def translate_dna(seq: str) -> str:
    """Translate an in-frame DNA sequence (length divisible by 3) to 1-letter AAs."""
    seq_u = seq.upper()
    if len(seq_u) % 3 != 0:
        raise ValueError(f"DNA length {len(seq_u)} is not divisible by 3.")
    return "".join(CODON_TABLE.get(seq_u[i : i + 3], "X") for i in range(0, len(seq_u), 3))


def synonymous_codons(aa: str) -> list[str]:
    """Return all standard DNA codons encoding a given 1-letter amino acid."""
    return [c for c, a in CODON_TABLE.items() if a == aa]


def iupac_match_probability(degenerate_seq: str, target_seq: str) -> float:
    """Return the fraction of concrete molecules in `degenerate_seq` equal to `target_seq`."""
    if len(degenerate_seq) != len(target_seq):
        return 0.0
    prob = 1.0
    for d_base, t_base in zip(degenerate_seq.upper(), target_seq.upper()):
        options = IUPAC_BASES.get(d_base)
        if not options or t_base not in options:
            return 0.0
        prob /= len(options)
    return prob


@dataclass(frozen=True)
class EnzymeSpec:
    """Type IIS restriction enzyme specification for Golden Gate assembly."""

    name: str
    site_f: str
    site_r: str
    spacer_len: int = 1
    overhang_len: int = 4
    fidelity_file: str = "bsai_pryor2020.csv.gz"


ENZYMES: dict[str, EnzymeSpec] = {
    "BsaI": EnzymeSpec(
        name="BsaI",
        site_f="GGTCTC",
        site_r="GAGACC",
        spacer_len=1,
        overhang_len=4,
        fidelity_file="bsai_pryor2020.csv.gz",
    ),
    "BsmBI": EnzymeSpec(
        name="BsmBI",
        site_f="CGTCTC",
        site_r="GAGACG",
        spacer_len=1,
        overhang_len=4,
        fidelity_file="bsmbi_pryor2020.csv.gz",
    ),
    "Esp3I": EnzymeSpec(
        name="Esp3I",
        site_f="CGTCTC",
        site_r="GAGACG",
        spacer_len=1,
        overhang_len=4,
        fidelity_file="esp3i_pryor2020.csv.gz",
    ),
    "BbsI": EnzymeSpec(
        name="BbsI",
        site_f="GAAGAC",
        site_r="GTCTTC",
        spacer_len=2,
        overhang_len=4,
        fidelity_file="bbsi_pryor2020.csv.gz",
    ),
    "SapI": EnzymeSpec(
        name="SapI",
        site_f="GCTCTTC",
        site_r="GAAGAGC",
        spacer_len=1,
        overhang_len=3,
        fidelity_file="sapi_pryor2020.csv.gz",
    ),
}

_ENZYME_ALIASES: dict[str, str] = {
    "bsai-hf": "BsaI",
    "bsai-hfv2": "BsaI",
    "bsmbi-v2": "BsmBI",
    "bbsi-hf": "BbsI",
    "bpii": "BbsI",
    "lgui": "SapI",
}


def get_enzyme(name: str) -> EnzymeSpec:
    """Look up a Type IIS enzyme preset (case-insensitive, supports NEB/isoschizomer aliases)."""
    norm = name.strip().lower()
    if norm in _ENZYME_ALIASES:
        return ENZYMES[_ENZYME_ALIASES[norm]]
    for key, spec in ENZYMES.items():
        if key.lower() == norm:
            return spec
    raise ValueError(f"Unknown enzyme '{name}'. Supported: {sorted(ENZYMES)}")


@dataclass
class PrimerConfig:
    """Parameters controlling 2D orthogonal amplification handle generation."""

    prefix: str = "NNK_"
    length: int = 20
    target_tm: float = 60.0
    tm_tolerance: float = 0.5
    tm_source: Literal["local", "neb"] = "local"
    polymerase: str = "q5"
    conc_nm: int = 500
    tm_offset: float = 0.0
    seed: int = 42


@dataclass
class DesignConfig:
    """Configuration for a full or targeted NNK Golden Gate library."""

    name: str = "nnk_library"
    sequence: str = ""
    feature_label: str | None = None
    acceptor_vector: str | None = None
    enzyme: str = "BsaI"
    vector_5p_oh: str = "AATG"
    vector_3p_oh: str = "GCTT"
    spacer: str | None = None
    mutable_sites: str | list[int | str] = "all"
    protected_residues: list[int] = field(default_factory=list)
    degenerate_codon: str | dict[int, str] = "NNK"
    max_mutations_per_fragment: int = 2
    fragment_length_nt: int = 48
    max_oligo_length_nt: int = 160
    stagger: int | Literal["auto"] = "auto"
    fragments_override: str | None = None
    pool_name: str = "Pool1"
    primers: PrimerConfig = field(default_factory=PrimerConfig)
    pricing: str = "idt_uc"
    base_dir: Path | None = None

    def resolve_spacer(self) -> str:
        """Return explicit spacer or default poly-A spacer matching the enzyme's spacer_len."""
        spec = get_enzyme(self.enzyme)
        if self.spacer is None:
            return "A" * spec.spacer_len
        sp = self.spacer.strip().upper()
        if len(sp) != spec.spacer_len:
            raise ValueError(
                f"Enzyme {spec.name} requires spacer length {spec.spacer_len}, got '{self.spacer}'."
            )
        return sp

    @classmethod
    def from_yaml(cls, path: str | Path) -> "DesignConfig":
        """Load a DesignConfig from a YAML file, resolving relative paths against its parent."""
        cfg_path = Path(path).resolve()
        with cfg_path.open("r", encoding="utf-8") as fh:
            raw: dict[str, Any] = yaml.safe_load(fh) or {}
        primers_raw = raw.pop("primers", {}) or {}
        primers = PrimerConfig(**primers_raw)
        return cls(**raw, primers=primers, base_dir=cfg_path.parent)

    def to_yaml(self, path: str | Path) -> None:
        """Write configuration to YAML (omitting transient base_dir)."""
        data = asdict(self)
        data.pop("base_dir", None)
        with Path(path).open("w", encoding="utf-8") as fh:
            yaml.safe_dump(data, fh, sort_keys=False)

    def resolve_path(self, rel_or_abs: str | Path | None) -> Path | None:
        """Resolve a path relative to the YAML file's directory if needed."""
        if rel_or_abs is None:
            return None
        p = Path(rel_or_abs)
        if not p.is_absolute() and self.base_dir is not None:
            return (self.base_dir / p).resolve()
        return p.resolve()

    def resolve_sequence(self) -> str:
        """Load and clean the coding sequence from inline DNA, FASTA, or GenBank."""
        seq_spec = self.sequence.strip()
        if not seq_spec:
            raise ValueError("DesignConfig.sequence is empty.")

        # Treat as inline DNA if it contains only DNA characters and whitespace
        cleaned_inline = re.sub(r"\s+", "", seq_spec).upper()
        if re.fullmatch(r"[ACGT]+", cleaned_inline) and len(cleaned_inline) >= 12:
            seq = cleaned_inline
        else:
            seq_path = self.resolve_path(seq_spec)
            if seq_path is None or not seq_path.exists():
                raise FileNotFoundError(f"Sequence file not found: {seq_spec}")
            suffix = seq_path.suffix.lower()
            if suffix in {".fa", ".fasta", ".fna"}:
                record = next(SeqIO.parse(str(seq_path), "fasta"))
                seq = str(record.seq).upper()
            elif suffix in {".gb", ".gbk", ".genbank"}:
                record = SeqIO.read(str(seq_path), "genbank")
                if self.feature_label:
                    matches = [
                        feat
                        for feat in record.features
                        if self.feature_label in feat.qualifiers.get("label", [])
                        or self.feature_label in feat.qualifiers.get("gene", [])
                    ]
                    if not matches:
                        raise ValueError(f"Feature '{self.feature_label}' not found in {seq_path}")
                    seq = str(matches[0].extract(record.seq)).upper()
                else:
                    seq = str(record.seq).upper()
            else:
                seq = re.sub(r"\s+", "", seq_path.read_text(encoding="utf-8")).upper()

        if len(seq) % 3 != 0:
            raise ValueError(f"Coding sequence length ({len(seq)} nt) must be divisible by 3.")
        return seq

    def resolve_mutable_codons(self, n_codons: int) -> list[int]:
        """Return sorted 0-indexed mutable codon positions in [0, n_codons)."""
        spec = self.mutable_sites
        if spec == "all" or spec is None:
            return list(range(n_codons))

        if isinstance(spec, str):
            # Support either residue mask ("..X.XX..") or comma-separated 1-indexed ranges ("2-5,10")
            stripped = re.sub(r"\s+", "", spec)
            if set(stripped).issubset({".", "-", "X", "x", "1", "0"}) and len(stripped) == n_codons:
                return [i for i, ch in enumerate(stripped) if ch in {"X", "x", "1"}]
            tokens: list[int | str] = [tok.strip() for tok in stripped.split(",") if tok.strip()]
        else:
            tokens = list(spec)

        indices: set[int] = set()
        for tok in tokens:
            if isinstance(tok, int):
                idx = tok - 1
                if not (0 <= idx < n_codons):
                    raise ValueError(f"Mutable site {tok} out of range 1..{n_codons}")
                indices.add(idx)
            elif isinstance(tok, str) and "-" in tok:
                lo_s, hi_s = tok.split("-", 1)
                lo, hi = int(lo_s), int(hi_s)
                if not (1 <= lo <= hi <= n_codons):
                    raise ValueError(f"Mutable range '{tok}' out of range 1..{n_codons}")
                indices.update(range(lo - 1, hi))
            else:
                idx = int(tok) - 1
                if not (0 <= idx < n_codons):
                    raise ValueError(f"Mutable site {tok} out of range 1..{n_codons}")
                indices.add(idx)
        return sorted(indices)

    def resolve_codon_map(self, n_codons: int) -> dict[int, str]:
        """Return mapping from 0-indexed mutable codon -> degenerate codon string (e.g., 'NNK')."""
        mutable = self.resolve_mutable_codons(n_codons)
        if isinstance(self.degenerate_codon, str):
            default_codon = self.degenerate_codon.upper()
            return {c: default_codon for c in mutable}
        codon_map: dict[int, str] = {}
        default_codon = str(self.degenerate_codon.get("default", "NNK")).upper()
        for c in mutable:
            # Allow 1-indexed int or str keys in YAML dict
            val = self.degenerate_codon.get(c + 1, self.degenerate_codon.get(str(c + 1), default_codon))
            codon_map[c] = str(val).upper()
        return codon_map


@dataclass
class TypeIISHazard:
    """A wild-type or NNK-induced internal Type IIS recognition site hazard."""

    kind: Literal["wt_internal", "nnk_induced"]
    enzyme: str
    strand: Literal["+", "-"]
    nt_start: int
    codon_positions_1idx: list[int]
    context_seq: str
    cleavage_fraction: float
    suggestion: str = ""
    library: int | None = None
    frag: int | None = None


@dataclass
class QCIssue:
    """Single structured validation error or warning for humans and AI agents."""

    severity: Literal["error", "warning"]
    check: str
    message: str
    details: dict[str, Any] = field(default_factory=dict)


@dataclass
class QCReport:
    """Structured pass/fail validation report for a generated oligo library."""

    passed: bool
    summary: dict[str, Any] = field(default_factory=dict)
    errors: list[QCIssue] = field(default_factory=list)
    warnings: list[QCIssue] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return {
            "passed": self.passed,
            "summary": self.summary,
            "errors": [asdict(e) for e in self.errors],
            "warnings": [asdict(w) for w in self.warnings],
        }

    def to_json(self, indent: int = 2) -> str:
        return json.dumps(self.to_dict(), indent=indent)

    def summary_text(self) -> str:
        status = "PASS" if self.passed else "FAIL"
        lines = [f"=== NNK Oligo QC Report: {status} ==="]
        for k, v in self.summary.items():
            lines.append(f"  {k}: {v}")
        lines.append(f"  Errors: {len(self.errors)} | Warnings: {len(self.warnings)}")
        for e in self.errors:
            lines.append(f"  [ERROR] ({e.check}) {e.message}")
        for w in self.warnings:
            lines.append(f"  [WARN]  ({w.check}) {w.message}")
        return "\n".join(lines)
