#!/usr/bin/env python3
"""Reproduce aggregate PUCH IPS architecture comparisons from local inputs.

The input expression and clinical files are intentionally not stored in this
repository. Outputs contain cohort-level aggregates and source-file hashes,
never sample identifiers or patient-level predictions.
"""
from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

from melanoma_ips.ips import architecture_scores, resolve_gene_symbol, score_pillars
from melanoma_ips.statistics import paired_auc_bootstrap, paired_delong, binary_auroc


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def parse_codes(text: str) -> set[float]:
    try:
        return {float(part.strip()) for part in text.split(",") if part.strip()}
    except ValueError as exc:
        raise argparse.ArgumentTypeError("response codes must be comma-separated numbers") from exc


def read_inputs(expression_path: Path, metadata_path: Path, genes_path: Path):
    expression = pd.read_csv(expression_path, index_col=0).apply(pd.to_numeric, errors="raise")
    expression.index = expression.index.astype(str)
    expression.columns = expression.columns.astype(str)
    metadata = pd.read_csv(metadata_path, index_col=0)
    metadata.index = metadata.index.astype(str)
    genes = pd.read_csv(genes_path, sep="\t")
    if expression.index.has_duplicates or expression.columns.has_duplicates or metadata.index.has_duplicates:
        raise ValueError("Expression gene/sample IDs and metadata sample IDs must be unique")
    if not np.isfinite(expression.to_numpy()).all():
        raise ValueError("Expression matrix contains non-finite values")
    return expression, metadata, genes


def score_representation(expression: pd.DataFrame, representation: str) -> pd.DataFrame:
    if representation == "provided_log2_fpkm_plus1":
        return expression
    if (expression.to_numpy() < 0).any():
        raise ValueError("Reconstructed TPM requires nonnegative log2(FPKM+1) values")
    fpkm = np.expm1(expression * np.log(2.0))
    fpkm = fpkm.clip(lower=0)
    totals = fpkm.sum(axis=0)
    if (totals <= 0).any() or not np.isfinite(totals.to_numpy()).all():
        raise ValueError("Cannot reconstruct TPM from a sample with zero/non-finite total FPKM")
    tpm = fpkm.div(totals, axis=1) * 1_000_000
    return np.log2(tpm + 1)


def analyze(
    expression: pd.DataFrame,
    metadata: pd.DataFrame,
    genes: pd.DataFrame,
    *,
    representation: str,
    positive_code: float,
    negative_codes: set[float],
    treatment_column: str | None,
    treatment_value: str | None,
    bootstrap_replicates: int,
    seed: int,
) -> dict:
    if "response" not in metadata.columns:
        raise ValueError("Metadata must contain a response column")
    eligible = metadata.copy()
    if treatment_column:
        if treatment_column not in eligible:
            raise ValueError(f"Metadata is missing treatment column {treatment_column!r}")
        eligible = eligible[eligible[treatment_column].astype(str).str.casefold() == str(treatment_value).casefold()]

    samples = [sample for sample in expression.columns if sample in eligible.index]
    if not samples:
        raise ValueError("No expression samples match eligible metadata")
    response = pd.to_numeric(eligible.loc[samples, "response"], errors="raise")
    known_codes = {positive_code} | negative_codes
    if not set(response.unique()).issubset(known_codes):
        raise ValueError("Response contains codes not covered by the positive/negative mapping")
    y = response.eq(positive_code).astype(int)
    if y.nunique() != 2:
        raise ValueError("Matched samples must include both response classes")

    scored_expression = score_representation(expression.loc[:, samples], representation)
    pillars = score_pillars(scored_expression, genes)
    scores = architecture_scores(pillars)
    aucs = {name: binary_auroc(y, scores[name]) for name in ("Splus", "S0", "Sminus")}
    comparisons = {
        "minus_vs_plus": (scores["Sminus"], scores["Splus"]),
        "zero_vs_plus": (scores["S0"], scores["Splus"]),
        "minus_vs_zero": (scores["Sminus"], scores["S0"]),
    }

    symbols = set(scored_expression.index)
    unique_reference_genes = set(genes["GENE"].astype(str))
    resolved = {gene: resolve_gene_symbol(gene, symbols) for gene in unique_reference_genes}
    alias_use = {source: target for source, target in resolved.items() if target and source != target}
    missing = [gene for gene, target in resolved.items() if target is None]
    output = {
        "cohort": "PUCH",
        "representation": representation,
        "n_samples": int(len(samples)),
        "n_responders": int(y.sum()),
        "n_nonresponders": int(len(y) - y.sum()),
        "n_expression_genes": int(scored_expression.shape[0]),
        "n_unique_ips_genes_defined": int(len(unique_reference_genes)),
        "n_ips_genes_missing_after_aliases": int(len(missing)),
        "alias_mappings_used": ";".join(f"{a}->{b}" for a, b in sorted(alias_use.items())),
        "response_mapping": f"{positive_code:g}->1; {','.join(f'{c:g}' for c in sorted(negative_codes))}->0",
        "auroc_splus": aucs["Splus"],
        "auroc_s0": aucs["S0"],
        "auroc_sminus": aucs["Sminus"],
        "n_bootstrap": int(bootstrap_replicates),
        "bootstrap_seed": int(seed),
    }
    for name, (a, b) in comparisons.items():
        delta = paired_delong(y, a, b)
        bootstrap = paired_auc_bootstrap(y, a, b, n_bootstrap=bootstrap_replicates, seed=seed)
        output[f"{name}_delta"] = delta["auroc_difference"]
        output[f"{name}_delong_ci_lower"] = delta["ci_lower"]
        output[f"{name}_delong_ci_upper"] = delta["ci_upper"]
        output[f"{name}_delong_p"] = delta["p_value"]
        output[f"{name}_bootstrap_ci_lower"] = bootstrap["ci_lower"]
        output[f"{name}_bootstrap_ci_upper"] = bootstrap["ci_upper"]
    return output


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--expression", type=Path, required=True, help="genes-by-samples CSV, log2(FPKM+1) as provided")
    parser.add_argument("--metadata", type=Path, required=True, help="sample-indexed CSV with response and treatment columns")
    parser.add_argument("--genes", type=Path, required=True, help="tab-delimited IPS gene definitions (GENE/NAME/CLASS/WEIGHT)")
    parser.add_argument("--output", type=Path, default=Path("results/tables/puch_architecture_reproduced.csv"))
    parser.add_argument("--representation", choices=("both", "provided_log2_fpkm_plus1", "reconstructed_tpm"), default="both")
    parser.add_argument("--positive-code", type=float, default=1)
    parser.add_argument("--negative-codes", type=parse_codes, default=parse_codes("0,-1"))
    parser.add_argument("--treatment-column", default="treatment")
    parser.add_argument("--treatment-value", default="pre")
    parser.add_argument("--bootstrap-replicates", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=20261210)
    args = parser.parse_args()

    expression, metadata, genes = read_inputs(args.expression, args.metadata, args.genes)
    representations = ("provided_log2_fpkm_plus1", "reconstructed_tpm") if args.representation == "both" else (args.representation,)
    rows = [
        analyze(
            expression, metadata, genes,
            representation=representation,
            positive_code=args.positive_code,
            negative_codes=args.negative_codes,
            treatment_column=args.treatment_column,
            treatment_value=args.treatment_value,
            bootstrap_replicates=args.bootstrap_replicates,
            seed=args.seed,
        )
        for representation in representations
    ]
    input_hashes = {
        "expression_sha256": sha256(args.expression),
        "metadata_sha256": sha256(args.metadata),
        "gene_definitions_sha256": sha256(args.genes),
    }
    for row in rows:
        row.update(input_hashes)
        row["n_metadata_samples_without_expression"] = int(len(set(metadata.index) - set(expression.columns)))
        row["n_expression_samples_without_metadata"] = int(len(set(expression.columns) - set(metadata.index)))

    args.output.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(args.output, index=False, float_format="%.10g")
    print(f"Wrote {len(rows)} aggregate row(s) to {args.output}; no sample IDs or patient-level predictions were written.")


if __name__ == "__main__":
    main()
