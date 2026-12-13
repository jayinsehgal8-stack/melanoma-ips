#!/usr/bin/env python3
"""Recompute 50 exploratory CP gene/response associations per expression scale.

Uses private cohort inputs, writes only cohort/gene aggregates. The historical
Riaz baseline is not reproduced; its associations use the explicitly defined
source-based 22,187-row TPM conversion and current Entrez gene mapping.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

from audit_baselines import calculate, private_output_dir
from recalculate_perturbations import GENES, kernel

ALIASES = {'IARS': 'IARS1', 'DARS': 'DARS1', 'SDPR': 'CAVIN2'}
COHORTS = ('Hugo', 'Riaz', 'Gide', 'Liu', 'PUCH')
PUBLIC_TABLE = Path(__file__).resolve().parents[1] / 'results' / 'tables' / 'gene_perturbations_five_cohorts_with_Riaz_reconstruction.csv'


def holm(pvalues: np.ndarray) -> np.ndarray:
    """Holm family-wise adjusted p-values, including cumulative monotonicity."""
    p = np.asarray(pvalues, dtype=float)
    if p.ndim != 1 or not len(p) or not np.isfinite(p).all() or ((p < 0) | (p > 1)).any():
        raise ValueError('Expected finite p-values in [0, 1]')
    order = np.argsort(p, kind='stable')
    sorted_adjusted = np.minimum(1, np.maximum.accumulate(p[order] * (len(p) - np.arange(len(p)))))
    out = np.empty(len(p))
    out[order] = sorted_adjusted
    return out


def permuted_spearman_p(values: np.ndarray, labels: np.ndarray, *, iterations: int,
                        seed: int, batch_size: int = 1024) -> np.ndarray:
    """Two-sided response-label permutation p-values; all genes share permutations.

    With binary labels, Spearman rho is a scaled difference in positive-class
    rank sums. Conditional on the class counts, rank-sum deviations have the
    same ordering as absolute Spearman rho, including midrank ties.
    """
    x = np.asarray(values, dtype=float)
    y = np.asarray(labels, dtype=int)
    if x.ndim != 2 or len(y) != x.shape[0] or set(y) != {0, 1} or iterations < 1:
        raise ValueError('Expected rows=patients, columns=genes and positive iteration count')
    if not np.isfinite(x).all():
        raise ValueError('Expression values must be finite')
    ranks = np.column_stack([rankdata(x[:, col], method='average') for col in range(x.shape[1])])
    n_positive = int(y.sum())
    center = n_positive * ranks.mean(axis=0)
    observed = np.abs(ranks[y == 1].sum(axis=0) - center)
    exceed = np.zeros(x.shape[1], dtype=np.int64)
    rng = np.random.default_rng(seed)
    remaining = iterations
    while remaining:
        size = min(batch_size, remaining)
        positions = np.argpartition(rng.random((size, len(y))), n_positive - 1, axis=1)[:, :n_positive]
        deviations = np.abs(ranks[positions].sum(axis=1) - center)
        exceed += np.sum(deviations >= observed - 1e-12, axis=0)
        remaining -= size
    return (exceed + 1) / (iterations + 1)


def source_frames(hugo_path: Path, gide_path: Path, liu_path: Path, riaz_path: Path,
                  gene_info_path: Path, puch_path: Path, reference: pd.DataFrame,
                  puch_clinical: pd.DataFrame) -> dict:
    hugo = pd.read_excel(hugo_path).set_index('Gene')
    hugo = hugo.div(hugo.sum(axis=0), axis=1) * 1e6
    hugo.columns = hugo.columns.str.replace('.baseline', '', regex=False)
    hugo['Pt27'] = hugo[['Pt27A', 'Pt27B']].mean(axis=1)
    gide = pd.read_csv(gide_path, sep='\t').set_index('Gene').iloc[:, 2:]
    gide = gide.groupby(level=0).mean()
    gide.columns = gide.columns.str.replace('_PRE', '', regex=False)
    liu = pd.read_csv(liu_path, sep='\t', index_col=0).T
    riaz = pd.read_csv(riaz_path, index_col=0)
    info = pd.read_csv(gene_info_path, sep='\t', compression='gzip', low_memory=False)
    info = info.loc[info['#tax_id'].eq(9606)].set_index('GeneID')
    ids = riaz.index.astype(int)
    symbols = info.Symbol.reindex(ids)
    if riaz.shape != (22187, 109) or int(symbols.notna().sum()) != 22065:
        raise ValueError('Riaz source dimensions or current annotation do not match the audited source')
    riaz.index = [str(symbol) if pd.notna(symbol) else f'__unmapped_{i}'
                  for i, symbol in enumerate(symbols)]
    puch_log_fpkm = pd.read_csv(puch_path, index_col=0)
    puch_fpkm = np.exp2(puch_log_fpkm) - 1
    if len(puch_log_fpkm.columns) != 55 or not set(puch_log_fpkm.columns).issubset(puch_clinical.index):
        raise ValueError('PUCH expression/clinical sample matching failed')
    frames = {}
    for cohort, raw, transform in [('Hugo', hugo, 'direct-log2'),
                                   ('Gide', gide, 'direct-log2'),
                                   ('Liu', liu, 'direct-log2')]:
        rr = reference.loc[reference.cohort.eq(cohort)]
        frames[cohort] = (raw, list(rr.patient), rr.response.to_numpy(dtype=int), transform)
    rr = reference.loc[reference.cohort.eq('Riaz')]
    samples = {col.split('_Pre_', 1)[0]: col for col in riaz.columns if '_Pre_' in col}
    if len(samples) < len(rr) or not set(rr.patient).issubset(samples):
        raise ValueError('Riaz source pretreatment samples do not match the saved patients')
    selected = riaz.loc[:, [samples[p] for p in rr.patient]].copy()
    selected.columns = list(rr.patient)
    frames['Riaz'] = (selected, list(rr.patient), rr.response.to_numpy(dtype=int), 'FPKM-to-TPM')
    frames['PUCH'] = (puch_fpkm, list(puch_fpkm.columns),
                       (puch_clinical.loc[puch_fpkm.columns, 'response'] > 0).to_numpy(dtype=int),
                       'FPKM-to-TPM')
    return frames


def transformed(frame: pd.DataFrame, patients: list[str], transform: str) -> pd.DataFrame:
    x = frame.loc[:, patients].apply(pd.to_numeric, errors='raise')
    if transform == 'FPKM-to-TPM':
        x = x.div(x.sum(axis=0), axis=1) * 1e6
    return np.log2(x + 1)


def associations(frames: dict, genes: pd.DataFrame, reference: pd.DataFrame,
                 *, tolerance: float = 1e-8, permutations: int = 100000,
                 seed: int = 20261213, public_baselines: pd.DataFrame | None = None) -> pd.DataFrame:
    if set(frames) != set(COHORTS):
        raise ValueError('Expected exactly Hugo, Riaz, Gide, Liu and PUCH')
    rows = []
    for cohort in COHORTS:
        frame, patients, labels, transform = frames[cohort]
        y = np.asarray(labels, dtype=int)
        if len(patients) != len(set(patients)) or set(y) != {0, 1} or y.size != len(patients):
            raise ValueError(f'{cohort}: invalid patients or binary response labels')
        if cohort in ('Hugo','Riaz','Gide','Liu'):
            rr = reference.loc[reference.cohort.eq(cohort)].set_index('patient').loc[patients]
            if not np.array_equal(y, rr.response.to_numpy(dtype=int)):
                raise ValueError(f'{cohort}: response labels disagree with saved reference')
        pillars, meta, cp = calculate(frame, genes, patients, transform, ALIASES, return_cp=True)
        if not np.isfinite(pillars.to_numpy()).all() or meta['CP_gene_sum_max_abs'] > 1e-12:
            raise ValueError(f'{cohort}: invalid IPS pillars or CP decomposition')
        if cohort in ('Hugo','Gide','Liu'):
            expected = rr[['MHC','CP','EC','SC','original_IPS_rawAZ']].to_numpy()
            if not (np.abs(pillars[['MHC','CP','EC','SC','S+']].to_numpy()-expected) <= tolerance).all():
                raise ValueError(f'{cohort}: patient-level original IPS baseline did not reproduce')
        if cohort == 'Riaz' and meta['gene_universe'] != 22187:
            raise ValueError('Riaz new reconstruction must retain all 22,187 rows in standardization')
        if public_baselines is not None:
            baseline_rows = public_baselines.loc[public_baselines.cohort.eq(cohort)]
            unique = baseline_rows.Splus_AUROC.dropna().unique()
            observed = float(kernel(pillars['S+'].to_numpy(), y).mean())
            if (len(baseline_rows) != 40 or len(unique) != 1
                or not (baseline_rows.n == len(y)).all()
                or not (baseline_rows.responders == int(y.sum())).all()
                or not (baseline_rows.nonresponders == len(y)-int(y.sum())).all()
                or not np.isclose(observed, unique[0], atol=1e-10, rtol=0)):
                raise ValueError(f'{cohort}: source expression baseline differs from the published aggregate')
        log_expression = transformed(frame, patients, transform)
        means = log_expression.mean(axis=0).to_numpy(dtype=float)
        sd = log_expression.std(axis=0, ddof=1).to_numpy(dtype=float)
        first = log_expression.loc[~log_expression.index.duplicated(keep='first')]
        cp_genes = genes.loc[genes.CLASS.eq('CP'), ['GENE','WEIGHT']]
        if set(cp_genes.GENE) != set(GENES) or len(cp_genes) != 10:
            raise ValueError('Reference CP definition differs from the ten specified genes')
        values_by_scale = {'ips_within_sample_z': [], 'log2_expression': []}
        cohort_start = len(rows)
        for gene in GENES:
            if gene not in first.index:
                raise ValueError(f'{cohort}: CP gene {gene} is missing; cannot estimate association')
            raw = first.loc[gene].to_numpy(dtype=float)
            z = (raw-means)/sd
            weight = int(cp_genes.set_index('GENE').loc[gene,'WEIGHT'])
            np.testing.assert_allclose(z*weight/10, cp[gene], rtol=0, atol=1e-12)
            for scale, values in [('ips_within_sample_z', z), ('log2_expression', raw)]:
                if not np.isfinite(values).all() or np.ptp(values) == 0:
                    raise ValueError(f'{cohort}/{gene}/{scale}: invalid expression values')
                rho, pvalue = spearmanr(values, y)
                values_by_scale[scale].append(values)
                rows.append(dict(cohort=cohort, gene=gene, expression_scale=scale,
                                 n=len(y), responders=int(y.sum()), nonresponders=int(len(y)-y.sum()),
                                 gene_AUROC=float(kernel(values,y).mean()),
                                 spearman_rho=float(rho), spearman_p_two_sided_asymptotic=float(pvalue),
                                 baseline_status=('historical_pillars_verified' if cohort in ('Hugo','Gide','Liu')
                                                  else 'source_based_historical_unverified' if cohort=='Riaz'
                                                  else 'PUCH_source_based')))
        for scale, arrays in values_by_scale.items():
            # The same independently sampled label permutations are used for
            # all ten genes within this cohort and expression scale.
            perm_p = permuted_spearman_p(np.column_stack(arrays), y,
                                         iterations=permutations, seed=seed)
            scale_offset = int(scale == 'log2_expression')
            for index, pvalue in enumerate(perm_p):
                rows[cohort_start + index * 2 + scale_offset]['spearman_p_permutation'] = float(pvalue)
    out = pd.DataFrame(rows)
    for _, indices in out.groupby('expression_scale', sort=False).groups.items():
        if len(indices) != 50:
            raise ValueError('Holm adjustment must cover exactly 50 tests per expression scale')
        out.loc[indices, 'holm_p_50'] = holm(out.loc[indices, 'spearman_p_two_sided_asymptotic'].to_numpy())
        out.loc[indices, 'holm_permutation_p_50'] = holm(out.loc[indices, 'spearman_p_permutation'].to_numpy())
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('hugo_fpkm','gide_counts','liu_expression','riaz_fpkm','gene_info','puch_expression','puch_clinical','genes','reference','output'):
        parser.add_argument('--'+name.replace('_','-'), type=Path, required=True)
    parser.add_argument('--permutations', type=int, default=100000)
    parser.add_argument('--seed', type=int, default=20261213)
    parser.add_argument('--public-perturbations', type=Path, default=PUBLIC_TABLE)
    args = parser.parse_args()
    private_output_dir(args.output.parent)
    genes = pd.read_csv(args.genes, sep='\t')
    reference = pd.read_csv(args.reference)
    cli = pd.read_csv(args.puch_clinical, index_col=0)
    frames = source_frames(args.hugo_fpkm, args.gide_counts, args.liu_expression,
                           args.riaz_fpkm, args.gene_info, args.puch_expression, reference, cli)
    out = associations(frames, genes, reference, permutations=args.permutations,
                       seed=args.seed, public_baselines=pd.read_csv(args.public_perturbations))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.output, index=False)
    summary = out.assign(significant=out.holm_permutation_p_50 < .05).groupby(['expression_scale','cohort']).significant.sum()
    print(summary.to_string())
    print(f'Wrote {len(out)} cohort/gene/scale aggregates to {args.output}')


if __name__ == '__main__':
    main()
