#!/usr/bin/env python3
"""Compare selected draft IPS numerical claims to public aggregate results.

Only reported manuscript point estimates are encoded here; unavailable model
and biomarker outputs are explicitly flagged as reported-only.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def audit(architectures: pd.DataFrame, puch: pd.DataFrame, perturbations: pd.DataFrame):
    records = []

    def add(section, claim, stated, calculated=None, provenance='reported_only'):
        status = ('reported_only_unverified' if calculated is None else
                  'matches_at_reported_3_decimals' if round(float(stated), 3) == round(float(calculated), 3)
                  else 'numerical_conflict')
        records.append(dict(manuscript_section=section, claim=claim,
                            manuscript_reported=stated, independently_calculated=calculated,
                            status=status, calculation_provenance=provenance))

    dev = architectures.set_index('cohort')
    if set(dev.index) != {'Hugo', 'Riaz', 'Gide', 'Liu'}:
        raise ValueError('Four distinct development architecture rows required')
    for label, col, reported in [('S+ mean', 'Splus_AUROC', .463),
                                  ('S0 mean', 'S0_AUROC', .647),
                                  ('S− mean', 'Sminus_AUROC', .648)]:
        add('Abstract; 3.3', label, reported, dev[col].mean(),
            'saved patient pillars; includes unresolved historical Riaz source preprocessing')
    for cohort, label, column, expected in [('Hugo','reversal − S+', 'Sminus_AUROC', -.030),
                                             ('Riaz','historical reversal − S+', 'Sminus_AUROC', +.210),
                                             ('Gide','reversal − S+', 'Sminus_AUROC', +.529),
                                             ('Liu','reversal − S+', 'Sminus_AUROC', +.032)]:
        add('3.3', cohort+' '+label, expected,
            dev.loc[cohort,column] - dev.loc[cohort,'Splus_AUROC'],
            'historical saved patient pillars' if cohort == 'Riaz' else 'source-verified pillars')

    pp = puch.set_index('representation')
    if 'reconstructed_tpm' not in pp.index or 'provided_log2_fpkm_plus1' not in pp.index:
        raise ValueError('Both PUCH expression representations required')
    main = pp.loc['reconstructed_tpm']
    for label, column, expected in [('PUCH S+', 'auroc_splus', .453),
                                    ('PUCH S0', 'auroc_s0', .662),
                                    ('PUCH S−', 'auroc_sminus', .713),
                                    ('reversal − base', 'minus_vs_plus_delta', .260),
                                    ('omission − base', 'zero_vs_plus_delta', .209),
                                    ('reversal − omission', 'minus_vs_zero_delta', .051),
                                    ('reversal − base CI lower', 'minus_vs_plus_delong_ci_lower', .059),
                                    ('reversal − base CI upper', 'minus_vs_plus_delong_ci_upper', .461),
                                    ('reversal − omission CI lower', 'minus_vs_zero_delong_ci_lower', -.029),
                                    ('reversal − omission CI upper', 'minus_vs_zero_delong_ci_upper', .130)]:
        add('Abstract; 3.4–3.5', label, expected, main[column], 'PUCH source-based reproduced aggregate')
    add('3.4', 'PUCH alternate S+', .484, pp.loc['provided_log2_fpkm_plus1','auroc_splus'],
        'PUCH supplied-expression aggregate')

    changes = perturbations.loc[perturbations.modification.isin(('ablation','reversal'))].set_index(
        ['cohort', 'gene', 'modification'])
    for cohort, genes in [('Gide', [('IDO1',.247),('PDCD1',.232),('TIGIT',.170),('CD274',.145),('CD27',-.035)]),
                          ('PUCH', [('IDO1',.174),('PDCD1',.021),('TIGIT',.117),('CD274',.042),('CD27',-.073)]),
                          ('Riaz', [('IDO1',.149),('CTLA4',.121),('TIGIT',.108),('CD27',-.108)])]:
        for gene, reported in genes:
            row = changes.loc[(cohort,gene,'reversal')]
            label = 'new Riaz source sensitivity; not historical IPS' if cohort == 'Riaz' else 'source-based gene perturbation'
            add('3.10', cohort+' '+gene+' reversal ΔAUROC', reported, row.delta_AUROC_vs_Splus, label)
    for cohort, expected in [('Gide',.108),('PUCH',.110),('Riaz',.085)]:
        row = changes.loc[(cohort,'IDO1','ablation')]
        add('3.10', cohort+' IDO1 ablation ΔAUROC', expected,
            row.delta_AUROC_vs_Splus,
            'new Riaz source sensitivity; not historical IPS' if cohort == 'Riaz' else 'source-based gene perturbation')

    add('Table 3; 3.3', 'historical Riaz S+ AUROC', .390, dev.loc['Riaz','Splus_AUROC'],
        'historical saved pillars only; fails source-expression baseline gate')
    new_riaz = changes.loc[('Riaz','IDO1','ablation')].Splus_AUROC
    records.append(dict(manuscript_section='Table 3 versus new Figure 3',claim='Riaz historical versus new S+ discrepancy',
                        manuscript_reported=.390, independently_calculated=new_riaz,
                        status='different_preprocessing_unresolved',
                        calculation_provenance='new source-based Riaz sensitivity; do not replace historical table values'))
    for claim, stated in [('learned lambda development mean AUROC',.622),
                          ('four-pillar ridge development mean AUROC',.615),
                          ('PUCH CYT AUROC',.735),('PUCH TLS12 PCA AUROC',.763)]:
        add('Abstract; 3.6; 3.10',claim,stated)
    return pd.DataFrame(records)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--architecture',type=Path,required=True)
    p.add_argument('--puch',type=Path,required=True)
    p.add_argument('--perturbations',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    out=audit(pd.read_csv(a.architecture),pd.read_csv(a.puch),pd.read_csv(a.perturbations))
    a.output.parent.mkdir(parents=True,exist_ok=True)
    out.to_csv(a.output,index=False)
    print(out.status.value_counts().to_string())
    if out.status.eq('numerical_conflict').any():
        raise SystemExit('One or more stated numerical claims differ from the public aggregates')


if __name__=='__main__':main()
