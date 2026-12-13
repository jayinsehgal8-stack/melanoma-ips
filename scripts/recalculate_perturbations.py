"""Recalculate four single-gene IPS changes from source expression, audit against prior CSV.
Run after audit_baselines.py, using the same --inputs and --output arguments.
Outputs only source-computed AUROCs; blocked cohorts have NA numeric cells.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from audit_baselines import calculate,locate

GENES=['PDCD1','CTLA4','LAG3','TIGIT','HAVCR2','CD274','PDCD1LG2','CD27','ICOS','IDO1']
MODS=['ablation','reversal','S0_plus_original','S0_plus_reversed']
def kernel(v,y):
    a=np.asarray(v)[np.asarray(y)==1];b=np.asarray(v)[np.asarray(y)==0]
    return (a[:,None]>b[None,:]).astype(float)+.5*(a[:,None]==b[None,:])
def estimates(scores,y,boot_pos,boot_neg):
    splus=scores['S+'];s0=scores['S0'];k0=kernel(splus,y);k1=kernel(s0,y);n=k0.size
    rows=[]
    for gene in GENES:
        for mod in MODS:
            k=kernel(scores[(gene,mod)],y)
            out={'gene':gene,'modification':mod,'n':len(y),'responders':int(np.sum(y)),'nonresponders':int(len(y)-np.sum(y)),
                 'Splus_AUROC':k0.mean(),'S0_AUROC':k1.mean(),'modified_AUROC':k.mean(),
                 'responder_nonresponder_pairs':n}
            for tag,base in [('Splus',k0),('S0',k1)]:
                diff=k-base
                out['delta_AUROC_vs_'+tag]=diff.mean()
                out['pairs_improved_vs_'+tag]=int((diff>0).sum())
                out['pairs_worsened_vs_'+tag]=int((diff<0).sum())
                out['pairs_unchanged_vs_'+tag]=int((diff==0).sum())
                # Class-stratified, paired patient bootstrap: draw same patients for new and baseline score.
                draws=np.sum((boot_pos@diff)*boot_neg,axis=1)/n
                out['delta_vs_'+tag+'_CI95_low'],out['delta_vs_'+tag+'_CI95_high']=np.quantile(draws,[.025,.975])
            rows.append(out)
    return rows

def main():
    p=argparse.ArgumentParser();p.add_argument('--inputs',type=Path,required=True);p.add_argument('--output',type=Path,default=Path('deliverables'));p.add_argument('--prior',type=Path,default=None);a=p.parse_args()
    a.output.mkdir(exist_ok=True,parents=True);g=pd.read_csv(locate(a.inputs,'IPS_genes*'),sep='\t');alias={'IARS':'IARS1','DARS':'DARS1','SDPR':'CAVIN2'}
    ref=pd.read_csv(locate(a.inputs,'final_patient_level_scores*'));all_rows=[]
    h=pd.read_excel(locate(a.inputs,'GSE78220_PatientFPKM*')).set_index('Gene')
    h=h.div(h.sum(axis=0),axis=1)*1e6
    h.columns=h.columns.str.replace('.baseline','',regex=False)
    h['Pt27']=h[['Pt27A','Pt27B']].mean(axis=1)
    frames={
      'Hugo':h,
      'Gide':pd.read_csv(locate(a.inputs,'cancercell_normalized_counts_genenames*'),sep='\t').set_index('Gene').iloc[:,2:],
      'Liu':pd.read_csv(locate(a.inputs,'41591_2019_654_MOESM3*'),sep='\t',index_col=0).T,
    }
    frames['Gide']=frames['Gide'].groupby(level=0).mean()
    frames['Gide'].columns=frames['Gide'].columns.str.replace('_PRE','',regex=False)
    e=pd.read_csv(locate(a.inputs,'mel_puch_exp*'),index_col=0)
    frames.update({'PUCH':np.exp2(e)-1,'PUCH_alt_sensitivity':e})
    cli=pd.read_csv(locate(a.inputs,'mel_puch_cli*'),index_col=0)
    for cohort,d in frames.items():
        if cohort.startswith('PUCH'):
            patients=list(e.columns);y=(cli.loc[patients,'response']>0).astype(int).to_numpy();transform='FPKM-to-TPM' if cohort=='PUCH' else 'already-log2'
        else:
            rr=ref[ref.cohort.eq(cohort)];patients=list(rr.patient);y=rr.response.to_numpy();transform='direct-log2'
        pillars,meta,cp=calculate(d,g,patients,transform,alias,return_cp=True)
        assert meta['CP_gene_sum_max_abs']<1e-12,meta
        scores={'S+':pillars['S+'].to_numpy(),'S0':(pillars.MHC+pillars.EC+pillars.SC).to_numpy()}
        for gene in GENES:
            cj=cp[gene];scores[(gene,'ablation')]=scores['S+']-cj;scores[(gene,'reversal')]=scores['S+']-2*cj
            scores[(gene,'S0_plus_original')]=scores['S0']+cj;scores[(gene,'S0_plus_reversed')]=scores['S0']-cj
        rng=np.random.default_rng(20261207)
        bp=np.eye(sum(y),dtype=float)[rng.integers(sum(y),size=(10000,sum(y)))].sum(axis=1)
        bn=np.eye(len(y)-sum(y),dtype=float)[rng.integers(len(y)-sum(y),size=(10000,len(y)-sum(y)))].sum(axis=1)
        rows=estimates(scores,y,bp,bn)
        for row in rows:
            row.update(cohort=cohort,validation_status=('verified' if cohort in ('Hugo','Gide','Liu') else 'AUC_crosscheck_only'),CP_sum_max_abs=meta['CP_gene_sum_max_abs'])
        all_rows.extend(rows)
    for cohort,n,r in [('Riaz',49,10)]:
        for gene in GENES:
            for mod in MODS:all_rows.append(dict(cohort=cohort,gene=gene,modification=mod,n=n,responders=r,nonresponders=n-r,validation_status='blocked_baseline',CP_sum_max_abs=np.nan))
    out=pd.DataFrame(all_rows)
    order=['Hugo','Riaz','Gide','Liu','PUCH','PUCH_alt_sensitivity'];out['sort']=out.cohort.map({v:i for i,v in enumerate(order)})
    out=out.sort_values(['sort','gene','modification']).drop(columns='sort')
    out.to_csv(a.output/'gene_perturbations_five_cohorts.csv',index=False)
    if a.prior:
        prior=pd.read_csv(a.prior)
        merged=out.merge(prior,on=['cohort','gene','modification'],suffixes=('_new','_prior'))
        metrics=['Splus_AUROC','S0_AUROC','modified_AUROC','delta_AUROC_vs_Splus','delta_AUROC_vs_S0']
        for name,part in merged.groupby('cohort'):
            print(name,{v:round(float((part[v+'_new']-part[v+'_prior']).abs().max()),12) for v in metrics})
    print('Wrote',len(out),'rows',a.output/'gene_perturbations_five_cohorts.csv')
if __name__=='__main__': main()
