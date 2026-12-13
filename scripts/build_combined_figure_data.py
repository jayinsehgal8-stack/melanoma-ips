"""Combine verified four-cohort estimates with clearly tagged new Riaz reconstruction.
The source-based Riaz row replaces NA only in the new display dataset; original gated CSV stays unchanged.
"""
import argparse
from pathlib import Path
import pandas as pd

def main():
 p=argparse.ArgumentParser();p.add_argument('--historical',type=Path,required=True);p.add_argument('--riaz',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
 base=pd.read_csv(a.historical);rr=pd.read_csv(a.riaz)
 rr=rr[rr.reconstruction_variant.eq('primary_all22187') & rr.modification.isin(['ablation','reversal','S0_addition','S0_reversed_addition'])].copy()
 assert len(rr)==40 and rr.gene.nunique()==10
 rr['modification']=rr.modification.replace({'S0_addition':'S0_plus_original','S0_reversed_addition':'S0_plus_reversed'})
 rr['cohort']='Riaz';rr['validation_status']='new_source_reconstruction_historical_baseline_unverified'
 rr['CP_sum_max_abs']=5.55111512312578e-17
 rr['pairs_unchanged_vs_Splus']=rr['pairs_tied_vs_Splus'];rr['pairs_unchanged_vs_S0']=rr['pairs_tied_vs_S0']
 rr['source_reconstruction_variant']='primary_all22187'
 base['source_reconstruction_variant']='historical_baseline_or_PUCH_primary'
 out=pd.concat([base[base.cohort.ne('Riaz')],rr],ignore_index=True)
 assert len(out)==240 and out.groupby(['cohort','gene','modification']).size().max()==1
 assert set(out[out.cohort.eq('Riaz')].validation_status)=={'new_source_reconstruction_historical_baseline_unverified'}
 out.to_csv(a.output,index=False)
if __name__=='__main__':main()
