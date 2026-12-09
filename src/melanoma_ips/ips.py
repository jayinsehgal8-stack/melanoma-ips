"""IPS scoring primitives; not a full historical reconstruction."""
import numpy as np
import pandas as pd

CP_WEIGHTS = dict.fromkeys(("PDCD1","CTLA4","LAG3","TIGIT","HAVCR2","CD274","PDCD1LG2","IDO1"), -1)
CP_WEIGHTS.update({"CD27": 1, "ICOS": 1})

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
    keys = ["MHC", "CP", "EC", "SC"]
    if any(k not in pillars.columns for k in keys):
        raise ValueError("Expected MHC, CP, EC, SC")
    x = pillars[keys].astype(float)
    if not np.isfinite(x.to_numpy()).all():
        raise ValueError("Pillars must be finite")
    base = x.MHC + x.EC + x.SC
    return pd.DataFrame({"Splus":base + x.CP, "S0":base, "Sminus":base - x.CP}, index=x.index)

def perturb_gene(splus: pd.Series, s0: pd.Series, contribution: pd.Series) -> pd.DataFrame:
    """Ablation, reversal and additions to CP-omitted IPS."""
    if not (splus.index.equals(s0.index) and splus.index.equals(contribution.index)):
        raise ValueError("Patient indices must match exactly")
    return pd.DataFrame({"ablation":splus-contribution, "reversal":splus-2*contribution, "add_original_to_S0":s0+contribution, "add_reversed_to_S0":s0-contribution},index=splus.index)
