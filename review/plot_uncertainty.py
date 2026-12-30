"""Plot conditional intervals from existing refits.

Gitis_bands is Supplement Figure S1 (Section S3).
Alem_bands is Supplement Figure S2 (Section S4).
"""
from pathlib import Path
import numpy as np
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
root=Path(__file__).resolve().parent
def rows(name):return list(csv.DictReader((root/name).open()))
plt.rcParams.update({'font.size':9,'axes.labelsize':9,'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#8094a0','axes.titlesize':10,'pdf.fonttype':42,'axes.titleweight':'bold','xtick.labelsize':8,'ytick.labelsize':8})
ink='#172938'; line='#12537a'; mean='#5ab2b5'; pred='#dbe6f4'; obs='#b04b15'
def plot(ax,data,keys,title,xc,yc):
 x,y,v,lo,hi,l,u=np.array([[float(r[key]) for key in keys] for r in data]).T
 ax.grid(axis='y',color='#E6EAED',lw=.5);ax.set_axisbelow(True)
 ax.fill_between(x,l,u,color=pred);ax.fill_between(x,lo,hi,color=mean);ax.plot(x,v,'-',lw=1.3,color=line)
 ax.scatter(x,y,marker='o',s=16,color=obs,edgecolors='white',linewidths=.45,zorder=4)
 ax.set_title(title,loc='left',color=ink);ax.set_xlabel(xc);ax.set_ylabel(yc)
def save(fig,name):
 h=[Line2D([],[],marker='o',mec='white',color=obs,lw=0,label='Observation'), Line2D([],[],color=line,label='Fitted ratio'),Patch(color=mean,label='Fitted mean, 95%'),Patch(color=pred,label='Prediction, 95%')]
 fig.legend(handles=h,ncol=4,loc='lower center',frameon=False,fontsize=8.3,handlelength=1.4,columnspacing=1.5)
 for ext in ('png','pdf'):
  metadata={'CreationDate':None, 'ModDate':None} if ext=='pdf' else None
  fig.savefig(root/(name+'.'+ext),dpi=300,bbox_inches='tight',pad_inches=.04,metadata=metadata)
 plt.close(fig)
fig,axs=plt.subplots(2,3,figsize=(8.0,4.4),sharey='row',sharex=True)
fig.subplots_adjust(top=.92,bottom=.19,wspace=.15,hspace=.39,left=.08,right=.99)
allg=rows('statistics/results/response_bands.csv')
for i,law in enumerate(('multistage','linear')):
 for j,dep in enumerate(('0.82','1.02','1.62')):
  g=[r for r in allg if r['mode']=='bootstrap' and r['closure']==law and r['depth']==dep]
  assert len(g)==9
  plot(axs[i,j],g,'time obs base mean_lo mean_hi prediction_lo prediction_hi'.split(),f"({chr(97+3*i+j)}) {dep} m", 'Reported time (h)' if i else '', (law.title()+'  ·  R') if j==0 else '')
save(fig,'Gitis_bands')
fig,axs=plt.subplots(1,2,figsize=(8.0,3.12),sharey=True)
fig.subplots_adjust(top=.88,bottom=.29,wspace=.09,left=.08,right=.99)
for j,law in enumerate(('multistage','linear')):
 a=[r for r in rows('profiles/Alem_'+law+'_intervals.csv') if r['phase']=='bootstrap']
 assert len(a)==26
 plot(axs[j],a,'pore_volumes observed saved_curve mean_p025 mean_p975 predictive_p025 predictive_p975'.split(),f'({chr(97+j)}) {law.title()}', 'Injected pore volumes',r'Outlet ratio $c/c_0$' if j==0 else '')
save(fig,'Alem_bands')
