"""IPS scoring primitives; full historical reproduction requires source inputs."""
from __future__ import annotations

import numpy as np
import pandas as pd

CP_WEIGHTS = dict.fromkeys(("PDCD1", "CTLA4", "LAG3", "TIGIT", "HAVCR2", "CD274", "PDCD1LG2", "IDO1"), -1)
CP_WEIGHTS.update({"CD27": 1, "ICOS": 1})

# Apply an alias only if the reference symbol itself is absent from the matrix.
GENE_ALIASES = {"IARS": "IARS1", "DARS": "DARS1", "SDPR": "CAVIN2"}
PILLAR_ORDER = ("MHC", "CP", "EC", "SC")


def within_sample_zscores(expression: pd.DataFrame) -> pd.DataFrame:
    """Standardize gene rows for each sample column, using R sd's ddof=1."""
    if expression.shape[0] < 2:
        raise ValueError("At least two genes required")
    x = expression.astype(float)
    mean, sd = x.mean(axis=0, skipna=False), x.std(axis=0, ddof=1, skipna=False)
    if not np.isfinite(mean.to_numpy()).all() or not np.isfinite(sd.to_numpy()).all() or (sd <= 0).any():
        raise ValueError("Expression must be finite and nonconstant")
    return x.sub(mean, axis=1).div(sd, axis=1)


def cp_gene_contributions(zscores: pd.DataFrame) -> pd.DataFrame:
    """Signed CP terms; requires all ten genes, with the original denominator 10."""
    missing = sorted(set(CP_WEIGHTS) - set(zscores.index))
    if missing:
        raise ValueError(f"Missing CP genes: {missing}")
    return zscores.loc[list(CP_WEIGHTS)].mul(pd.Series(CP_WEIGHTS), axis=0) / 10.0


def architecture_scores(pillars: pd.DataFrame) -> pd.DataFrame:
    """Compute S+, S0, S- from already verified MHC, CP, EC, SC."""
    keys = list(PILLAR_ORDER)
    if any(k not in pillars.columns for k in keys):
        raise ValueError("Expected MHC, CP, EC, SC")
    x = pillars[keys].astype(float)
    if not np.isfinite(x.to_numpy()).all():
        raise ValueError("Pillars must be finite")
    base = x.MHC + x.EC + x.SC
    return pd.DataFrame({"Splus": base + x.CP, "S0": base, "Sminus": base - x.CP}, index=x.index)


def perturb_gene(splus: pd.Series, s0: pd.Series, contribution: pd.Series) -> pd.DataFrame:
    """Ablation, reversal and additions to CP-omitted IPS."""
    if not (splus.index.equals(s0.index) and splus.index.equals(contribution.index)):
        raise ValueError("Patient indices must match exactly")
    return pd.DataFrame({"ablation": splus - contribution, "reversal": splus - 2 * contribution,
                         "add_original_to_S0": s0 + contribution, "add_reversed_to_S0": s0 - contribution},
                        index=splus.index)


def resolve_gene_symbol(gene: str, expression_symbols, aliases: dict[str, str] | None = None) -> str | None:
    """Resolve an exact symbol first, then a known alias; return None if absent."""
    available = expression_symbols if isinstance(expression_symbols, set) else set(expression_symbols)
    if gene in available:
        return gene
    alias_map = GENE_ALIASES if aliases is None else aliases
    alias = alias_map.get(gene)
    return alias if alias in available else None


def score_pillars(
    expression: pd.DataFrame,
    gene_definitions: pd.DataFrame,
    *,
    aliases: dict[str, str] | None = None,
) -> pd.DataFrame:
    """Reconstruct the four IPS pillars from expression and the reference gene table.

    `expression` is genes x samples in the input's intended scoring scale.
    Standardization uses every measured gene in each sample and sample SD
    (`ddof=1`), as in the supplied IPS R implementation. Missing genes are
    omitted within their feature group; a fully absent feature propagates NaN
    to its pillar, matching the R implementation's downstream behavior.
    """
    required = {"GENE", "NAME", "CLASS", "WEIGHT"}
    if not required.issubset(gene_definitions.columns):
        raise ValueError(f"Gene definitions must contain {sorted(required)}")
    if expression.index.has_duplicates or expression.columns.has_duplicates:
        raise ValueError("Expression gene and sample identifiers must be unique")
    if expression.empty or not np.isfinite(expression.to_numpy(dtype=float)).all():
        raise ValueError("Expression must be a nonempty finite matrix")

    defs = gene_definitions.copy()
    defs["GENE"] = defs["GENE"].astype(str)
    defs["NAME"] = defs["NAME"].astype(str)
    defs["CLASS"] = defs["CLASS"].astype(str)
    defs["WEIGHT"] = pd.to_numeric(defs["WEIGHT"], errors="raise").astype(float)
    if defs.empty or not np.isfinite(defs["WEIGHT"].to_numpy()).all():
        raise ValueError("Gene definitions must be nonempty with finite weights")
    feature_classes = defs.groupby("NAME", sort=False)["CLASS"].nunique()
    if (feature_classes != 1).any():
        raise ValueError("Each feature NAME must belong to exactly one CLASS")
    if not set(defs["CLASS"]).issubset(PILLAR_ORDER):
        raise ValueError(f"CLASS values must be among {PILLAR_ORDER}")

    zscores = within_sample_zscores(expression)
    symbols = set(zscores.index)
    feature_scores = {}
    class_by_feature = {}
    for name, group in defs.groupby("NAME", sort=False):
        resolved = [resolve_gene_symbol(gene, symbols, aliases) for gene in group["GENE"]]
        present = [gene for gene in resolved if gene is not None]
        if present:
            mean_z = zscores.loc[present].mean(axis=0, skipna=True)
            feature_scores[name] = mean_z * group["WEIGHT"].mean()
        else:
            feature_scores[name] = pd.Series(np.nan, index=zscores.columns, dtype=float)
        class_by_feature[name] = group["CLASS"].iloc[0]

    feature_matrix = pd.DataFrame(feature_scores)
    pillars = {}
    for pillar in PILLAR_ORDER:
        features = [name for name in feature_matrix.columns if class_by_feature[name] == pillar]
        if not features:
            raise ValueError(f"No features provided for {pillar}")
        pillars[pillar] = feature_matrix[features].mean(axis=1, skipna=False)
    return pd.DataFrame(pillars, index=expression.columns)
