"""Reconstruct IPS pillars from attached source matrices; audit against saved references.
Run: python audit_baselines.py --inputs /path/to/local-inputs --output /path/to/private-output
Requires numpy, pandas, openpyxl. Does not fit or filter to obtain reference matches.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

def locate(root,pattern):
    files=list(root.glob(pattern))
    if len(files)!=1: raise FileNotFoundError(f'Expected one {pattern} in {root}, found {len(files)}')
    return files[0]

def private_output_dir(path):
    """Refuse patient-level output in repository directories that Git tracks."""
    root=Path(__file__).resolve().parents[1]
    resolved=path.resolve()
    if resolved==root: raise ValueError('Patient-level audit output must use a private directory')
    if root in resolved.parents:
        relative=resolved.relative_to(root)
        ignored={'analysis_outputs','ips_analysis_outputs','private_data','raw_data','uploads','data'}
        if relative.parts[0] not in ignored:
            raise ValueError('Patient-level audit must be outside the repository or in a gitignored private-data directory')
    return path

def calculate(frame, genes, patients, transform, aliases, return_cp=False):
    frame=frame.copy()
    frame.index=frame.index.astype(str)
    frame=frame[patients].apply(pd.to_numeric,errors='raise')
    if transform=='FPKM-to-TPM': frame=frame.div(frame.sum(axis=0),axis=1)*1e6
    if transform not in ['already-log2']:
        frame=np.log2(frame+1)
    # Mean and sample SD across the entire measured gene universe for each patient.
    mean=frame.mean(axis=0).to_numpy();std=frame.std(axis=0,ddof=1).to_numpy()
    unique=frame.loc[~frame.index.duplicated(keep='first')]
    group=[];availability=[]
    for _,part in genes.groupby('NAME',sort=False):
        intended=part.GENE.tolist()
        mapped=[name if name in unique.index else aliases.get(name,name) for name in intended]
        present=[name for name in mapped if name in unique.index]
        availability.extend([name for name in mapped if name not in unique.index])
        if not present: group.append(np.full(len(patients),np.nan));continue
        z=(unique.loc[present].to_numpy()-mean)/std
        group.append(np.nanmean(z,axis=0)*part.WEIGHT.mean())
    group=np.array(group)
    pillars=pd.DataFrame(np.stack([group[:10].mean(axis=0),group[10:20].mean(axis=0),group[20:24].mean(axis=0),group[24:26].mean(axis=0)],axis=1),index=patients,columns=['MHC','CP','EC','SC'])
    pillars['S+']=pillars.sum(axis=1)
    meta={'gene_universe':len(frame),'missing_ips_genes':','.join(sorted(set(availability))),'CP_gene_sum_max_abs':float(np.max(np.abs(group[10:20].sum(axis=0)/10-pillars.CP.to_numpy())))}
    if return_cp: return pillars,meta,dict(zip(genes.loc[genes.CLASS.eq('CP'),'GENE'],group[10:20]/10))
    return pillars,meta

def audit(name,frame,genes,reference,transform,aliases,source,notes=''):
    expected=reference[reference.cohort.eq(name)].set_index('patient')
    present=[p for p in expected.index if p in frame.columns]
    out,meta=calculate(frame,genes,present,transform,aliases)
    target=expected.loc[present,['MHC','CP','EC','SC','original_IPS_rawAZ']]
    delta=np.abs(out.to_numpy()-target.to_numpy())
    for i,p in enumerate(present):
        yield dict(cohort=name,patient=p,source=source,transformation=transform,**meta,
                   max_pillar_abs_error=float(np.max(delta[i,:4])),S_plus_abs_error=float(delta[i,4]),
                   baseline_verified=bool(np.max(delta[i])<=1e-8),notes=notes)
    for p in expected.index:
        if p not in present:
            yield dict(cohort=name,patient=p,source=source,transformation=transform,**meta,
                       max_pillar_abs_error=np.nan,S_plus_abs_error=np.nan,baseline_verified=False,notes=notes+'; patient column missing')

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--inputs',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();private_output_dir(a.output);a.output.mkdir(exist_ok=True,parents=True)
    g=pd.read_csv(locate(a.inputs,'IPS_genes*'),sep='\t')
    assert g.GENE.nunique()==160 and g.NAME.nunique()==26
    ref=pd.read_csv(locate(a.inputs,'final_patient_level_scores*'))
    aliases={'IARS':'IARS1','DARS':'DARS1','SDPR':'CAVIN2'}
    rows=[]
    h=pd.read_excel(locate(a.inputs,'GSE78220_PatientFPKM*')).set_index('Gene')
    h=h.div(h.sum(axis=0),axis=1)*1e6
    h.columns=h.columns.str.replace('.baseline','',regex=False)
    h['Pt27']=h[['Pt27A','Pt27B']].mean(axis=1)
    rows.extend(audit('Hugo',h,g,ref,'direct-log2',aliases,'Hugo author FPKM; normalize each biopsy to TPM, average Pt27 TPM, then log2',notes='Pt27 averaged in TPM space before log transformation; source handoff script'))
    l=pd.read_csv(locate(a.inputs,'41591_2019_654_MOESM3*'),sep='\t',index_col=0).T
    rows.extend(audit('Liu',l,g,ref,'direct-log2',aliases,'Liu author matrix'))
    gd=pd.read_csv(locate(a.inputs,'cancercell_normalized_counts_genenames*'),sep='\t').set_index('Gene').iloc[:,2:]
    gd=gd.groupby(level=0).mean()
    gd.columns=gd.columns.str.replace('_PRE','',regex=False)
    rows.extend(audit('Gide',gd,g,ref,'direct-log2',aliases,'Gide normalized count matrix; average duplicate symbols before log2',notes='Two duplicate numeric Gene labels averaged before log transform; source handoff script'))
    r=pd.read_csv(locate(a.inputs,'GSE91061_BMS*fpkm*'),index_col=0)
    r.index=r.index.astype(int);r.columns=[str(c).split('_')[0] for c in r.columns]
    r=r.loc[:,~r.columns.duplicated()]
    info=pd.read_csv(locate(a.inputs,'Homo_sapiens.gene_info*'),sep='\t',compression='gzip',low_memory=False)
    info=info[info['#tax_id'].eq(9606)].set_index('GeneID')
    r.index=[info.Symbol.get(int(gene),'__unmapped_'+str(i)) for i,gene in enumerate(r.index)]
    rows.extend(audit('Riaz',r,g,ref,'FPKM-to-TPM',aliases,'Riaz original hg19 FPKM, all 22187 Entrez rows retained; current NCBI Entrez mapping for gene lookup',notes='Current mapping produces 22065 symbols, plus 122 unmapped rows retained in scaling; saved scoring universe was 20716; historical mapping/filtering unresolved'))
    out=pd.DataFrame(rows)
    # The source ZIP has no saved PUCH patient-level pillar reference.
    out=pd.concat([out,pd.DataFrame([dict(cohort='PUCH',patient='',source='PUCH supplied expression',transformation='FPKM-to-TPM',baseline_verified=False,notes='No patient-level PUCH reference pillars supplied; expression input plus clinical labels available')])],ignore_index=True)
    out.to_csv(a.output/'baseline_reconstruction_audit.csv',index=False)
    print(out.groupby('cohort',dropna=False).agg(patients=('patient','size'),verified=('baseline_verified','sum'),max_pillar_error=('max_pillar_abs_error','max'),max_S_plus_error=('S_plus_abs_error','max')).to_string())
if __name__=='__main__':main()
