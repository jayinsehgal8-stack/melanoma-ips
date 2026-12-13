"""Exploratory melanoma IPS scoring and reproducibility helpers."""
from .ips import (
    CP_WEIGHTS,
    GENE_ALIASES,
    architecture_scores,
    cp_gene_contributions,
    ips_display_score,
    perturb_gene,
    score_pillars,
    validate_reference_definition,
    within_sample_zscores,
)
from .statistics import (
    binary_auroc,
    paired_auc_bootstrap,
    paired_auc_difference,
    paired_delong,
    pair_ranking_decomposition,
)

__all__ = [
    "CP_WEIGHTS", "GENE_ALIASES", "architecture_scores", "cp_gene_contributions",
    "ips_display_score", "perturb_gene", "score_pillars",
    "validate_reference_definition", "within_sample_zscores", "binary_auroc",
    "paired_auc_bootstrap", "paired_auc_difference", "paired_delong",
    "pair_ranking_decomposition",
]
