"""Riaz-only new-reconstruction sensitivity heatmap; never merges into historical five-cohort estimates.
Usage: python render_riaz_sensitivity.py --data /path/to/riaz_new_gene_perturbations.csv --output /path/to/figures
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib import colormaps
GENES=['PDCD1','CTLA4','LAG3','TIGIT','HAVCR2','CD274','PDCD1LG2','CD27','ICOS','IDO1']
VARIANTS=['primary_all22187','sensitivity_mapped_only']
LABELS=['All 22,187 Entrez rows','22,065 mapped rows']

def main():
 p=argparse.ArgumentParser();p.add_argument('--data',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();a.output.mkdir(exist_ok=True,parents=True)
 d=pd.read_csv(a.data)
 assert set(d.reconstruction_variant)==set(VARIANTS)
 assert d.groupby(['reconstruction_variant','modification']).size().loc[(VARIANTS[0],'ablation')]==10
 fig,axes=plt.subplots(2,1,figsize=(14.5,5.5),layout='constrained')
 norm=TwoSlopeNorm(vmin=-.25,vcenter=0,vmax=.25);cmap=colormaps['RdBu_r']
 for ax,mod,title in zip(axes,['ablation','reversal'],['A  ·  Ablation: remove one CP gene','B  ·  Reversal: change one CP gene’s sign']):
  arr=d[d.modification.eq(mod)].pivot(index='reconstruction_variant',columns='gene',values='delta_AUROC_vs_Splus').reindex(index=VARIANTS,columns=GENES).to_numpy()
  im=ax.imshow(arr,cmap=cmap,norm=norm,aspect='auto',interpolation='nearest')
  ax.set_xticks(np.arange(10),GENES,fontsize=10);ax.set_yticks([0,1],LABELS,fontsize=10)
  ax.set_xticks(np.arange(-.5,10,1),minor=True);ax.set_yticks(np.arange(-.5,2,1),minor=True)
  ax.tick_params(length=0,pad=7);ax.tick_params(which='minor',length=0)
  ax.grid(which='minor',color='white',linewidth=1.5)
  for spine in ax.spines.values():spine.set_visible(False)
  for i in range(2):
   for j in range(10):
    val=arr[i,j];ax.text(j,i,f'{val:+.3f}',ha='center',va='center',fontsize=10,color='white' if abs(val)>.12 else '#26333f')
  ax.set_title(title,loc='left',fontweight='bold',fontsize=14,color='#173657',pad=10)
 bar=fig.colorbar(im,ax=axes,location='right',shrink=.82,pad=.03,aspect=20)
 bar.set_label('ΔAUROC versus newly computed S+',fontsize=10)
 fig.suptitle('Riaz  |  new source-based reconstruction',fontweight='bold',fontsize=18,color='#173657')
 fig.supxlabel('Same 49 patients (10 responders) under two fixed gene-universe rules; rows are sensitivity analyses, not independent cohorts. '
               'Source-based IPS pillars do not reproduce the historical saved baseline (max |pillar difference| = 0.070521). '
               'Exploratory, post hoc; point estimates only, no multiplicity-adjusted inference. Same ±0.25 color scale as main figure.',
               fontsize=9.2,color='#425466',wrap=True)
 for ext in ['png','pdf','svg']:fig.savefig(a.output/f'CP_gene_perturbation_Riaz_new_reconstruction.{ext}',dpi=300,bbox_inches='tight',facecolor='white')
 plt.close(fig)
if __name__=='__main__':main()
