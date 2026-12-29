"""Inspect all saved histories and estimate successive errors. No refits."""
from pathlib import Path
import numpy as np
import csv,sys, json
from run import base,out,jobs
root=base.parents[1]
sys.path.insert(0,str(root/'strengthening/robustness/quality'))
from analyze_quality import metrics
def table(path,rows):
 keys=list(dict.fromkeys(k for r in rows for k in r))
 with (base/path).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
def benchmark(key,task,mode,law,pre,n,dt,R,Y,G):
 if dt or n!=[320,160,160][task]:return
 if task==0: pref='numerics/'+('linear' if law==0 else 'multistage')+('_fixed_rate' if mode else '')
 if task==1: pref='analysis/mode_controls/'+key.replace('flux','rate')
 if task==2: pref='analysis/history/'+key+'_n160'
 ref=np.loadtxt(root/(pref+'.csv'),delimiter=',',skiprows=1)
 cols=[0,2,3,4,5,6,7,8,9]
 if task==1:ref=ref[:,1:]
 if task==2:ref=ref[np.r_[True,np.diff(ref[:,0])>1e-10]]  # duplicate float stamps 0.15/0.30
 assert len(ref)==len(R)
 with np.load(root/(pref+'_fields.npz')) as z:
  fe=float(np.max(abs(Y-z['final'])))
  ge=(float(np.max(abs(G-z['quality_good_pv_after_initial_pv'][-1]))) if task==1 else 0)
  return dict(case=key,grid=n,archive=pref,max_trajectory=float(np.max(abs(R[:,cols]-ref[:,:9]))),max_fields=fe,max_counter=ge)
def order(row,vals):
 a,b,c,d=vals
 de=np.diff(vals);x,y,z=de
 row.update(dict(Q1=a,Q2=b,Q3=c,Q4=d,change12=x,change23=y,change34=z,abs_last=abs(z)))
 if min(abs(de))<1e-10:row['status']='near plateau or quantized';return
 pa,pb=np.log2(abs(x/y)),np.log2(abs(y/z))
 row.update(p_early=pa,p_last=pb)
 if x*y<=0 or y*z<=0:row['status']='nonmonotone';return
 if min(pa,pb)<=0:row['status']='increments not shrinking';return
 if abs(pa-pb)>.25:row['status']='changing apparent order';return
 corr=z/(2**pb-1)
 row.update(status='conditional',estimate=d+corr,abs_est_error=abs(corr))
def main():
 checks=[];records=[];catalog={};cases={};differences=[];orders=[];curves=[]
 for key,task,mode,law,pre,n,dt in jobs():
  stem=f'{key}_n{n}_dt{dt}'
  with np.load(out/(stem+'.npz')) as z:H=z['history'];F=z['final'];G=z['good'];S=z['theta']
  ref=benchmark(key,task,mode,law,pre,n,dt,H,F,G)
  if ref:checks.append(ref)
  rec=dict(case=key,n=n,cap_micro=dt,steps=int(H[-1,14]),max_dt=H[-1,15],min_dt=H[-1,16],mass=H[-1,11],minsat=H[-1,12],minphi=H[-1,13])
  q=dict(work=H[-1,10],duration=H[-1,0],end_hydraulic=H[-1,4+mode],B1=H[-1,6],B2=H[-1,7])
  coord=H[:,1 if task==1 else 0]
  q['mean_hydraulic']=np.trapezoid(H[:,4+mode],coord)/coord[-1]
  if task==1:
   x=np.arange(50,701)*.02
   assert np.max(abs(H[50:,1]-x))<1e-9
   yy=H[50:,2:4]/[.05,.01]
   for ii in (60,80,90):
    theta=S[ii];X,interp=metrics(x,yy,theta)
    q['good'+str(int(round(100*theta)))]=G[ii]
    q['X'+str(int(round(100*theta)))]=X
    q['interp'+str(int(round(100*theta)))]=interp
   curves.extend(dict(case=key,n=n,cap_micro=dt,theta=t,Ngood=g) for t,g in zip(S,G))
  if task==2:
   low=np.array([.002,.0005]);high=np.sqrt(low*[.02,.004]);target=np.where([pre&1,pre&2],high,low)
   U=10*(1-np.sqrt(sum(target/[.5,.7])))**3/(1+2.5*sum(low))
   rec['max_final_deposit_error']=np.max(abs(F[1]-target[:,None]));rec['final_flux_error']=abs(H[-1,4]-U)
   assert rec['max_final_deposit_error']<1e-8
  rec.update(q);records.append(rec);catalog[key,n,dt]=(H,F,G,q);cases[key]=(task,mode)
 table('benchmarks.csv',checks);table('runs.csv',records);table('quality_curves.csv',curves)
 for key,(task,mode) in cases.items():
  for label,series in [('CFL',[(n,0) for n in (160,320,640,1280)]),('space',[(n,16) for n in (160,320,640,1280)]),('time',[(320,d) for d in (64,32,16,8)])]+([('space_fine',[(n,8) for n in (320,640,1280,2560)]),('time_fine',[(1280,d) for d in (16,8,4,2)])] if task==1 else []):
   V=[catalog[key,n,dt] for n,dt in series]
   for i,(a,b) in enumerate(zip(V,V[1:])):
    h,f,g,q=a;hh,ff,gg,qq=b
    dh=abs(h-hh)
    assert np.max(dh[:,int(task==1)])<1e-9
    fine=ff if label.startswith('time') else ff.reshape(2,2,-1,2).mean(axis=-1)
    differences.append(dict(case=key,sequence=label,step=i+1,peak_hydraulic_difference=dh[:,4+mode].max(),
        mean_abs_hydraulic_difference=np.trapezoid(dh[:,4+mode],h[:,int(task==1)])/h[-1,int(task==1)],
        peak_mean_deposit_difference=dh[:,6:8].max(),max_outlet_change=dh[:,2:4].max(),mean_abs_final_field_change=abs(f-fine).mean(),
        max_threshold_curve_change=abs(g-gg).max() if task==1 else ''))
   for k in V[0][-1]:
    rr=dict(case=key,sequence=label,metric=k);order(rr,[v[-1][k] for v in V]);orders.append(rr)
 table('observed_order.csv',orders);table('trajectory_differences.csv',differences)
 print('Benchmarks',len(checks),{k:max(r[k] for r in checks) for k in ['max_trajectory','max_fields','max_counter']})
 print('Worst inventory defect',max(r['mass'] for r in records))
 print('Worst history deposit and flux errors',*(max(r.get(k,0) for r in records) for k in ['max_final_deposit_error','final_flux_error']))
 print('all space caps achieved',[(r['case'],r['n'],r['max_dt']) for r in records if r['cap_micro']==16 and abs(r['max_dt']-16e-6)>1e-10])
 print('steps/time through each horizon',len(records),sum(r['steps'] for r in records))
 assert len(records)==216 and len(checks)==16 and max(r['max_trajectory'] for r in checks)<1e-8 and max(r['max_fields'] for r in checks)<1e-8 and max(r['max_counter'] for r in checks)<1e-8
if __name__=='__main__':main()
