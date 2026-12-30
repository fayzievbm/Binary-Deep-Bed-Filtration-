"""Both full-data and held-out estimates receive independent training error checks."""
import gitis_uncertainty as g
import numpy as np,csv,tempfile
from scipy.optimize import minimize
def read(n):return list(csv.DictReader((g.OUT/n).open()))
def fit():
    rows=read('loo.csv');sel=np.arange(9)!=2
    r=rows[4];assert r['closure']=='multistage' and r['index_omitted']=='3'
    records=[]
    ranked=sorted([i for i in read('fit_search.csv') if i['case']=='omit_3'],key=lambda i:float(i['end_sse']))
    def trans(q):return np.array([q[0],q[1]-q[0],q[2]])
    def obj(q):
        z=trans(q);lo,hi=g.bounds('multistage')
        if np.any(z<lo) or np.any(z>hi):return 20.
        e=g.predict(z,short=True)[0,sel]-g.Y[sel];return e@e
    for seed in [[float(j[x]) for x in ('alpha','chi','B1_over_c0')] for j in ranked[:2]]+[[13,.267,53],[14,.248,55],[12,.29,50]]:
        a,c,b=seed;z=np.log([a,a*c,b])
        simplex=np.vstack([z,z+[.02,0.,.045],z+[0.,.003,0.],z+[0.,0.,.006]])
        f=minimize(obj,z,method='Nelder-Mead',options=dict(xatol=1e-7,fatol=1e-14,maxiter=500,initial_simplex=simplex))
        v=trans(f.x);p=g.predict(v)[0];e=p-g.Y
        records.append(dict(seed_alpha=a,seed_chi=c,seed_ratio=b,**g.reported(v),SSE=e[sel]@e[sel],omitted_error=e[2],omitted_prediction=p[2],success=f.success,evaluations=f.nfev))
        print(records[-1],flush=True)
    g.csvout('omission_3_simplex.csv',records)
    best=min(records,key=lambda d:d['SSE'])
    if best['SSE']<=8*float(r['train_rmse'])**2+1e-14:
        r.update({k:best[k] for k in ('alpha','beta','chi','B1_over_c0','omitted_error','omitted_prediction','success')})
        r['train_rmse']=np.sqrt(best['SSE']/8)
    g.csvout('loo.csv',rows)
    base=np.array([float(x['prediction']) for x in read('assumption_predictions.csv')[:9]])
    stats=[];influence=[];info={}
    for k in g.KINDS:
        rr=[i for i in rows if i['closure']==k];e=np.array([float(i['omitted_error']) for i in rr])
        info[k]=dict(RMSE=g.rmse(e),MAE=float(abs(e).mean()),maximum=float(abs(e).max()))
        for i,t in enumerate(rr):
            influence.append(dict(closure=k,time=g.X[i],error=e[i],share_SSE=e[i]**2/(e@e)))
            if k=='linear':continue
            take=np.arange(9)!=i
            alt=g.predict(np.log([float(t[q]) for q in ('alpha','chi','B1_over_c0')]))[0]
            olderr=base[take]-g.Y[take];err=alt[take]-g.Y[take]
            assert (err@err)<=olderr@olderr+1e-13
            stats.append(dict(fold=i+1,n=8,full_parameter_SSE=olderr@olderr,refitted_SSE=err@err,gain=olderr@olderr-err@err))
    print(info)
    g.dump('cv_summary.json',info);g.csvout('omission_influence.csv',influence);g.csvout('fold_check.csv',stats)
if __name__=='__main__':
    with tempfile.TemporaryDirectory() as t:g.compile_kernel(t);fit()
