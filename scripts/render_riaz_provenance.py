"""Riaz reconstruction pathway and historical-baseline discrepancy; run from attached R outputs."""
import argparse
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

def main():
 p=argparse.ArgumentParser();p.add_argument('--comparison',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();a.output.mkdir(exist_ok=True,parents=True)
 x=pd.read_csv(a.comparison)
 x=x[x.level.eq('patient') & x.metric.isin(['MHC','CP','EC','SC','S_plus'])]
 assert x.groupby(['reconstruction_variant','metric']).size().eq(49).all()
 fig,(left,right)=plt.subplots(1,2,figsize=(14.2,7.2),gridspec_kw={'width_ratios':[1,1.25]},layout='constrained')
 left.set_xlim(0,1);left.set_ylim(0,1);left.axis('off')
 left.set_title('A  ·  Source to new score',loc='left',fontsize=15,fontweight='bold',color='#173657',pad=15)
 boxes=[('Original hg19 FPKM','22,187 Entrez rows · 49 pretreatment patients'),('Current gene mapping','22,065 symbols · 122 unmapped IDs'),('Within-sample preprocessing','FPKM → TPM → log₂(TPM + 1)'),('Original IPS architecture','Sample-wide z-score → 26 groups → 4 pillars'),('New Riaz estimates','S+, S0 and ten single-gene CP changes')]
 ys=np.linspace(.83,.12,len(boxes))
 for i,((title,desc),y) in enumerate(zip(boxes,ys)):
  rect=FancyBboxPatch((.04,y-.06),.91,.13,boxstyle='round,pad=0.012,rounding_size=0.015',linewidth=1.2,edgecolor='#a8bbcf',facecolor='#edf3f9',transform=left.transAxes)
  left.add_patch(rect);left.text(.075,y+.025,title,transform=left.transAxes,fontsize=12,weight='bold',color='#173657',va='center')
  left.text(.075,y-.027,desc,transform=left.transAxes,fontsize=10,color='#425466',va='center')
  if i<len(boxes)-1:left.annotate('',xy=(.5,y-.096),xytext=(.5,y-.065),xycoords=left.transAxes,arrowprops={'arrowstyle':'->','color':'#56748d','lw':1.4})
 right.set_title('B  ·  Difference from saved patient scores',loc='left',fontsize=15,fontweight='bold',color='#173657',pad=15)
 metrics=['MHC','CP','EC','SC','S_plus'];labels=['MHC','CP','EC','SC','Raw S+']
 colors={'primary_all22187':'#a23049','sensitivity_mapped_only':'#397fa8'}
 offsets={'primary_all22187':-.14,'sensitivity_mapped_only':.14}
 for variant in colors:
  for i,metric in enumerate(metrics):
   vals=x[(x.reconstruction_variant==variant)&(x.metric==metric)].abs_difference.values
   rng=np.random.default_rng(20261207+i)
   jitter=rng.uniform(-.08,.08,size=len(vals))
   right.scatter(vals,i+offsets[variant]+jitter,s=17,alpha=.48,c=colors[variant],linewidths=0,rasterized=True)
   right.plot([vals.min(),vals.max()],[i+offsets[variant]]*2,c=colors[variant],lw=2,alpha=.85)
 right.set_xlim(0,.082);right.set_ylim(-.6,4.65);right.invert_yaxis()
 right.set_yticks(range(5),labels,fontsize=11);right.set_xlabel('Absolute difference in each patient’s reconstructed and saved score',fontsize=11,labelpad=10)
 right.axvline(0,c='#60758b',lw=1);right.grid(axis='x',alpha=.15)
 for s in ['top','right','left']:right.spines[s].set_visible(False)
 from matplotlib.lines import Line2D
 handles=[Line2D([0],[0],marker='o',color='none',markerfacecolor=c,markersize=8,label=lab) for c,lab in [(colors['primary_all22187'],'All 22,187 rows (main-figure Riaz†)'),(colors['sensitivity_mapped_only'],'Mapped 22,065 rows (sensitivity)')]]
 right.legend(handles=handles,frameon=False,loc='lower right',fontsize=10)
 fig.suptitle('Riaz  |  How the new results were calculated',fontsize=18,fontweight='bold',color='#173657')
 fig.supxlabel('The historical 20,716-gene scoring universe and mapping were not available. '
               'Required match: ≤1e-8; 0 of 49 patients pass. Maximum primary pillar difference = 0.070521. The main Riaz† row is a new reconstruction, '
               'not a reproduction of the historical saved baseline.',fontsize=9.6,color='#425466',wrap=True)
 for ext in ('png','pdf','svg'):fig.savefig(a.output/f'Riaz_reconstruction_provenance.{ext}',dpi=300,bbox_inches='tight',facecolor='white')
 plt.close(fig)
if __name__=='__main__':main()
