"""nnk_oligo: Single-pool multiplexed NNK Golden Gate mutagenesis library toolkit."""

from .assemble import (
    PRICING_PRESETS,
    PricingSchedule,
    assemble_oligos,
    calculate_idt_opool_cost,
    calculate_primer_cost,
    compare_pooling_costs,
    export_order_files,
)
from .design import (
    FragmentPlan,
    evaluate_fragment_plan_coverage,
    load_fidelity_matrix,
    load_fragments_table,
    plan_fragments,
    score_overhang_set,
)
from .handles import (
    calc_local_tm,
    check_orthogonality,
    generate_primer_dataframe,
)
from .models import (
    AA_ALPHABET,
    CODON_TABLE,
    ENZYMES,
    DesignConfig,
    EnzymeSpec,
    PrimerConfig,
    QCIssue,
    QCReport,
    TypeIISHazard,
    get_enzyme,
    rev_comp,
    translate_dna,
)
from .mutate import generate_mutant_fragments, scan_type_iis_hazards
from .qc import analyze_amplicon_fastq, load_reference_fastas, merge_paired_read
from .simulate import LibrarySummary, simulate_library, summarize_variant_counts
from .validate import (
    assemble_sublibrary_insilico,
    circular_sequences_equal,
    digest_acceptor_vector,
    digest_oligo,
    verify_library,
)

__version__ = "0.1.0"

__all__ = [
    "AA_ALPHABET",
    "CODON_TABLE",
    "ENZYMES",
    "PRICING_PRESETS",
    "DesignConfig",
    "EnzymeSpec",
    "FragmentPlan",
    "LibrarySummary",
    "PrimerConfig",
    "PricingSchedule",
    "QCIssue",
    "QCReport",
    "TypeIISHazard",
    "analyze_amplicon_fastq",
    "assemble_oligos",
    "assemble_sublibrary_insilico",
    "calc_local_tm",
    "calculate_idt_opool_cost",
    "calculate_primer_cost",
    "check_orthogonality",
    "circular_sequences_equal",
    "compare_pooling_costs",
    "digest_acceptor_vector",
    "digest_oligo",
    "evaluate_fragment_plan_coverage",
    "export_order_files",
    "generate_mutant_fragments",
    "generate_primer_dataframe",
    "get_enzyme",
    "load_fidelity_matrix",
    "load_fragments_table",
    "load_reference_fastas",
    "merge_paired_read",
    "plan_fragments",
    "rev_comp",
    "scan_type_iis_hazards",
    "score_overhang_set",
    "simulate_library",
    "summarize_variant_counts",
    "translate_dna",
    "verify_library",
]
