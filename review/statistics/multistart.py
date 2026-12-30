"""Recompute the multistage analysis. Linear controls are fixed v1.1.0 results.
Run from any directory with Python 3.12, SciPy and g++ (see review/README.md)."""
import gitis_uncertainty as g
import os,csv,json,math,tempfile,sys,shutil
from concurrent.futures import ProcessPoolExecutor
from scipy.optimize import least_squares
import numpy as np
OUT=g.OUT
OLD=g.HERE.parent/'v110_statistics_input'
def read(filename):return list(csv.DictReader((OLD/filename).open()))
def vec(r):return np.log([float(r[k]) for k in ('alpha','chi','B1_over_c0')])
def nominal(a):return [a,3.42/a,3*a+18]
def fit(job):
    key,obs,opts,om,starts,budget=job
    take=np.arange(9)!=om
    def res(z):return g.residual(z,take,160,obs,dict(opts,short=True))
    history=[];best=None
    for j,v in enumerate(starts):
        z0=np.log(v)
        r=res(z0)
        f=least_squares(res,z0,bounds=g.bounds('multistage'),ftol=1e-10,gtol=1e-10,xtol=1e-9,max_nfev=budget)
        history.append(dict(case=key,seed_number=j+1,init_alpha=v[0],init_chi=v[1],init_ratio=v[2],start_sse=float(r@r),end_sse=2*f.cost,**g.reported(f.x),nfev=f.nfev,stop=f.status))
        if best is None or 2*f.cost<2*best.cost-1.e-13:best=f
    if not best.success:
        f=least_squares(res,best.x,bounds=g.bounds('multistage'),ftol=1e-9,gtol=1e-9,xtol=1e-8,max_nfev=160)
        history.append(dict(case=key,seed_number=len(history)+1,init_alpha=np.exp(best.x[0]),init_chi=np.exp(best.x[1]),init_ratio=np.exp(best.x[2]),start_sse=2*best.cost,end_sse=2*f.cost,**g.reported(f.x),nfev=f.nfev,stop=f.status))
        if f.cost<=best.cost+1e-16:best=f
    pred=g.predict(best.x,**opts)
    full=pred[0,take]-obs[take]
    assert abs(full@full-2*best.cost)<1e-12
    assert full@full<=min(r['start_sse'] for r in history)+1e-12
    return best.x,float(full@full),pred,history,bool(best.success)
def anchors():
    return [[19.06,.179,75.07]]+[nominal(a) for a in [16,17,18,18.5,19,19.5,20,20.5,21,22,23,25,27,14,12,10,30,40,55,65,82]]+[np.exp(vec(read('assumptions.csv')[0]))]
def cv(pool,tmp):
    base=anchors()
    trials=list(pool.map(fit,[('base',g.Y,{},-1,[v],60) for v in base]))
    best=next(r for r in trials if r[1]<=min(x[1] for x in trials)+1e-13)
    z=best[0];print('base',np.exp(z),best[1],flush=True)
    audit=[]
    for i,r in enumerate(trials):
        for item in r[3]:item['seed_number']=i+1;audit.append(item)
    inputs=read('assumptions.csv')+read('loo.csv')
    def to_row(row,answer):
        zz,ss,pred,h,succ=answer
        i=int(row['index_omitted'])-1
        row.update(g.reported(zz));row.update(train_rmse=math.sqrt(ss/(9-int(i>=0))),success=succ)
        if i<0:row.update(deeper_rmse=g.rmse(pred[1:]-g.y[1:]))
        else:row.update(omitted_prediction=pred[0,i],omitted_error=pred[0,i]-g.Y[i])
    to_row(inputs[0],best)
    g.csvout('assumptions.csv',inputs[:18])
    g.curve()
    work=[]
    for row in inputs[2::2]:
        i=int(row['index_omitted'])-1;sc=row['scenario'];opts=g.SCENARIOS[sc]
        key='omit_'+str(i+1) if i>=0 else sc
        st=[np.exp(z),np.exp(vec(row))]+[nominal(a) for a in [12,14,16,17.5,18.5,19.5,20.5,22,24,28,35]]+[[14,.25,57],[12,.29,50],[18,.19,77],[21,.16,75]]
        work.append((key,g.Y,opts,i,st,48))
    # Distribute individual starts across workers.
    tasks=[(key,y,o,i,[seed],b) for key,y,o,i,st,b in work for seed in st]
    groups={k:[] for k,*_ in work}
    for task,value in zip(tasks,pool.map(fit,tasks)):
        grp=groups[task[0]];grp.append(value)
        for item in value[3]:item['seed_number']=len(grp);audit.append(item)
    for row,job in zip(inputs[2::2],work):
        v=min(groups[job[0]],key=lambda o:o[1]);to_row(row,v)
        print(job[0],row['train_rmse'],row['omitted_error'],row['deeper_rmse'],flush=True)
    g.csvout('fit_search.csv',audit)
    g.csvout('assumptions.csv',inputs[:18]);g.csvout('loo.csv',inputs[18:])
    rows=[]
    for row in inputs[:18]:
        p=g.predict(vec(row) if row['closure']=='multistage' else [float(row['alpha']),float(row['beta'])],**g.SCENARIOS[row['scenario']])
        for i,r in enumerate(g.DATA_ROWS):
            rows.append(dict(closure=row['closure'],scenario=row['scenario'],id=r['point_id'],depth=r['depth_m'],time=r['time_h'],obs=r['concentration_ratio'],prediction=p.ravel()[i],role='fit' if i<9 else 'spatial_holdout'))
    g.csvout('assumption_predictions.csv',rows)
    summary={}
    for k in g.KINDS:
        e=np.array([float(r['omitted_error']) for r in inputs[18:] if r['closure']==k])
        summary[k]=dict(RMSE=g.rmse(e),MAE=float(abs(e).mean()),maximum=float(abs(e).max()))
    print(summary,flush=True);g.dump('cv_summary.json',summary)
    g.check(tmp)
def bootfit(job):
    mode,i,z,mu,sig=job
    gen=np.random.default_rng(np.random.SeedSequence([g.SEED,i,int(mode=='digitization')]))
    tx=g.X+gen.uniform(-g.dx,g.dx); ey=gen.uniform(-g.dy,g.dy)
    if mode=='digitization':opts={'x':tx};obs=g.Y+ey;ref=g.predict(z,x=tx)[0]
    else:opts={};obs=g.predict(z,x=tx)[0]+ey+sig*gen.standard_normal(9);ref=mu[0]
    starts=[np.exp(z)]+[nominal(a) for a in (16,18,20,22,25)]
    zz,ss,p,h,ok=fit((mode+'_'+str(i),obs,opts,-1,starts,42))
    initial=float(np.sum((ref-obs)**2));curve=g.predict(zz)
    if mode=='bootstrap':
        next_y=g.predict(z,x=g.X+gen.uniform(-g.dx,g.dx))+gen.uniform(-g.dy,g.dy,size=(3,9))+sig*gen.standard_normal((3,9))
        pivot=mu+next_y-curve
    else:pivot=curve
    record=dict(mode=mode,replicate=i,closure='multistage',**g.reported(zz),success=ok,nfev=sum(r['nfev'] for r in h),initial_SSE=initial,refit_SSE=ss,gain=initial-ss)
    return record,curve,pivot,h
def bootstrap(pool):
    rows=list(csv.DictReader((OUT/'assumptions.csv').open()))
    base={}
    for r in rows[:2]:
        k=r['closure'];z=vec(r) if k=='multistage' else np.array([float(r['alpha']),float(r['beta'])])
        mu=g.predict(z);sse=float(np.sum((mu[0]-g.Y)**2))
        base[k]=dict(z=z,pred=mu,SSE=sse,sigma=math.sqrt(sse/(9-len(z))),**g.reported(z))
    m=base['multistage']
    jobs=[(mode,i,m['z'],m['pred'],m['sigma']) for mode,n in [('bootstrap',199),('digitization',99)] for i in range(n)]
    data=[];hist=[]
    rows=read('refit_draws.csv')
    ar=np.load(OLD/'draw_predictions.npz')
    for j,(row,curve,pivot,h) in enumerate(pool.map(bootfit,jobs)):
        hist.extend(h);data.append((row,curve,pivot));i=2*j+1;r=rows[i]
        for field in ['alpha','beta','initial_SSE','refit_SSE','gain']:r[field]=float(r[field])
        r.update(success=r['success']=='True',nfev=int(r['nfev']),replicate=int(r['replicate']))
        data.append((r,ar['model_response'][i],ar['prediction_pivot'][i]))
        if (j+1)%20==0 or j==297:
            print(j+1,'draws',sum(not r['success'] for r,a,b in data),'unfinished',flush=True)
            g.csvout('draw_search.csv',hist);g.summaries(data,base)
    g.finish(pool)
if __name__=='__main__':
    mode=sys.argv[1] if len(sys.argv)>1 else 'all'
    with tempfile.TemporaryDirectory() as t:
        lib=g.compile_kernel(t)
        with ProcessPoolExecutor(max_workers=int(os.getenv('FIT_WORKERS','6')),initializer=g.init,initargs=(lib,)) as pool:
            if mode in ('cv','all'):cv(pool,t)
            if mode in ('boot','all'):bootstrap(pool)
