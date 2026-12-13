"""Plot source-recalculated perturbations; NA denotes failed full-cohort baseline gate.
Run: python render_heatmap.py --data gene_perturbations_five_cohorts.csv --output deliverables
"""
import argparse
from pathlib import Path
import numpy as np,pandas as pd,matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib import colormaps
GENES=['PDCD1','CTLA4','LAG3','TIGIT','HAVCR2','CD274','PDCD1LG2','CD27','ICOS','IDO1']
COHORTS=['Hugo','Riaz','Gide','Liu','PUCH']

def riaz_status(data):
 rows=data[data.cohort.eq('Riaz') & data.modification.isin(('ablation','reversal'))]
 expected={(gene,mod) for gene in GENES for mod in ('ablation','reversal')}
 if set(zip(rows.gene,rows.modification)) != expected or len(rows) != len(expected):
  raise ValueError('Riaz figure input must contain one row per gene and panel')
 available=rows.delta_AUROC_vs_Splus.notna()
 if available.all() and set(rows.validation_status)=={'new_source_reconstruction_historical_baseline_unverified'}:
  return 'source'
 if (~available).all() and set(rows.validation_status)=={'blocked_baseline'}:
  return 'gated'
 raise ValueError('Riaz figure input mixes missing and source-based estimates or provenance statuses')

def grid(data,cohorts,mod):
 d=data[data.modification.eq(mod)]
 return d.pivot(index='cohort',columns='gene',values='delta_AUROC_vs_Splus').reindex(index=cohorts,columns=GENES).to_numpy()
def draw(data,cohorts,output,stem,supplement=False,limit=None,riaz_mode='source'):
 panels=[grid(data,cohorts,m) for m in ('ablation','reversal')]
 lim=max(float(np.nanmax(np.abs(a))) for a in panels) if limit is None else limit
 lim=max(.05,np.ceil(lim*100)/100)
 cmap=colormaps['RdBu_r'].copy();cmap.set_bad('#e8ebed');norm=TwoSlopeNorm(vmin=-lim,vcenter=0,vmax=lim)
 fig,axes=plt.subplots(2,1,figsize=(14.5,7.4 if not supplement else 4.9),layout='constrained')
 for ax,arr,title in zip(axes,panels,['A  ·  Ablation: remove one CP gene','B  ·  Reversal: change one CP gene’s sign']):
  im=ax.imshow(np.ma.masked_invalid(arr),cmap=cmap,norm=norm,aspect='auto',interpolation='nearest')
  labels=['Riaz†' if c=='Riaz' and np.isfinite(arr[i]).any() else c for i,c in enumerate(cohorts)]
  ax.set_yticks(np.arange(len(cohorts)),labels,fontsize=11)
  ax.set_xticks(np.arange(10),GENES,fontsize=10)
  ax.tick_params(length=0,pad=8)
  ax.set_xticks(np.arange(-.5,10,1),minor=True);ax.set_yticks(np.arange(-.5,len(cohorts),1),minor=True)
  ax.grid(which='minor',color='white',linewidth=1.6);ax.tick_params(which='minor',length=0)
  for spine in ax.spines.values():spine.set_visible(False)
  ax.set_title(title,loc='left',fontweight='bold',fontsize=14,color='#173657',pad=11)
  for i in range(len(cohorts)):
   for j in range(10):
    val=arr[i,j];s='NA' if np.isnan(val) else f'{val:+.3f}'
    ax.text(j,i,s,ha='center',va='center',fontsize=10,weight='semibold' if np.isnan(val) else 'normal',color='white' if np.isfinite(val) and abs(val)>lim*.48 else '#26333f')
 bar=fig.colorbar(im,ax=axes,location='right',shrink=.74,pad=.025,aspect=24)
 bar.set_label('ΔAUROC versus original S+',fontsize=11)
 fig.suptitle('Single-gene checkpoint-pillar perturbations'+('  |  PUCH sensitivity' if supplement else ''),fontsize=18,fontweight='bold',color='#173657')
 caption=('Exploratory, post hoc analyses. Each cell changes one original CP contribution; baseline = original raw IPS S+. '
          'No multiplicity-adjusted gene-level inference. ')
 if supplement:
  caption+='Alternate PUCH expression preprocessing; same patients as primary PUCH, not an independent cohort.'
 else:
  caption+='Hugo, Gide and Liu: saved patient pillars reproduce within 1e-8. '
  if riaz_mode=='source':
   caption+=('†Riaz: new source-based reconstruction using all 22,187 Entrez rows; historical saved baseline does not reproduce. '
             'Its processing and discrepancy are shown in Supplementary Figure S2. ')
  else:
   caption+='Riaz: NA because the historical saved patient-level baseline could not be reproduced. '
  caption+='PUCH: primary reconstructed TPM; alternate shown separately.'
 fig.supxlabel(caption,fontsize=9.3,color='#425466',wrap=True)
 for ext in ('png','pdf','svg'):fig.savefig(output/f'{stem}.{ext}',dpi=300,bbox_inches='tight',facecolor='white')
 plt.close(fig)
def main():
 p=argparse.ArgumentParser();p.add_argument('--data',type=Path,required=True);p.add_argument('--output',type=Path,default=Path('deliverables'));a=p.parse_args();a.output.mkdir(exist_ok=True,parents=True)
 d=pd.read_csv(a.data);riaz_mode=riaz_status(d);arrays=[grid(d,COHORTS,m) for m in ['ablation','reversal']]+[grid(d,['PUCH_alt_sensitivity'],m) for m in ['ablation','reversal']]
 lim=np.ceil(max(float(np.nanmax(np.abs(x))) for x in arrays)*100)/100
 draw(d,COHORTS,a.output,'CP_gene_perturbation_heatmap',limit=lim,riaz_mode=riaz_mode)
 draw(d,['PUCH_alt_sensitivity'],a.output,'CP_gene_perturbation_PUCH_sensitivity',supplement=True,limit=lim)
if __name__=='__main__':main()
