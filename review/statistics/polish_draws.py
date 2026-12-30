"""Refine every new multistage replicate in independent log coordinates.
Use after multistart.py. Keep the earlier fits in unpolished_draws.csv."""
import gitis_uncertainty as g
import tempfile,os,sys,math,csv,json
from concurrent.futures import ProcessPoolExecutor
from scipy.optimize import minimize
import numpy as np
from pathlib import Path
def read(n):return list(csv.DictReader((g.OUT/n).open()))
def vector(r):return np.log([float(r[k]) for k in ['alpha','chi','B1_over_c0']])
def unmap(w):return np.array([w[0],w[1]-w[0],w[2]])
def calc(task):
    r,original=task
    z=vector(original);mu=g.predict(z);sigma=g.rmse(mu[0]-g.Y)*np.sqrt(1.5)
    sig=math.sqrt(float(np.sum((mu[0]-g.Y)**2))/6.)
    i=int(r['replicate']);mode=r['mode']
    gen=np.random.default_rng(np.random.SeedSequence([g.SEED,i,int(mode=='digitization')]))
    tx=g.X+gen.uniform(-g.dx,g.dx);ey=gen.uniform(-g.dy,g.dy)
    if mode=='digitization':opts={'x':tx};obs=g.Y+ey;ref=g.predict(z,x=tx)[0]
    else:opts={};obs=g.predict(z,x=tx)[0]+ey+sig*gen.standard_normal(9);ref=mu[0]
    lower,upper=g.bounds('multistage')
    def loss(w):
        zz=unmap(w)
        if np.any(zz<lower) or np.any(zz>upper):return 50.
        try:e=g.predict(zz,short=True,**opts)[0]-obs
        except ArithmeticError:return 50.
        return e@e
    init=vector(r);q=np.array([init[0],init[0]+init[1],init[2]])
    # One direction follows the attachment-capacity tradeoff. The other two
    # vary charging dose and the normalized threshold independently.
    s=np.vstack([q,q+[.02,0.,.016],q+[0.,.003,0.],q+[0.,0.,.006]])
    f=minimize(loss,q,method='Nelder-Mead',options={'initial_simplex':s,'maxiter':600,'xatol':1e-6,'fatol':1e-13})
    ss=float(r['refit_SSE']);guess=unmap(f.x) if f.fun<ss else init
    final=g.predict(guess,**opts)[0]-obs;cost=final@final
    assert cost<=ss+1e-12 and abs(ss-loss(q))<1e-11
    assert abs(np.sum((ref-obs)**2)-float(r['initial_SSE']))<1e-12
    rec=dict(mode=mode,replicate=i,before=ss,after=cost,relative_gain=(ss-cost)/ss,
             original_stop=r['success'],simplex_stop=bool(f.success),simplex_calls=f.nfev,**g.reported(guess))
    curve=g.predict(guess)
    if mode=='bootstrap':
        noise=g.predict(z,x=g.X+gen.uniform(-g.dx,g.dx))+gen.uniform(-g.dy,g.dy,size=(3,9))+sig*gen.standard_normal((3,9))
        pivot=mu+noise-curve
    else:pivot=curve
    return rec,curve,pivot
def run(partial=False):
    with tempfile.TemporaryDirectory() as sandbox:g.compile_kernel(sandbox)
    a=read('assumptions.csv')[:2];base={}
    for x in a:
        k=x['closure'];v=vector(x) if k=='multistage' else [float(x['alpha']),float(x['beta'])]
        p=g.predict(v);sse=float(np.sum((p[0]-g.Y)**2))
        base[k]=dict(z=v,pred=p,SSE=sse,sigma=math.sqrt(sse/(9-len(v))),**g.reported(v))
    rows=read('unpolished_draws.csv') if (g.OUT/'unpolished_draws.csv').exists() else read('refit_draws.csv')
    if not partial:assert len(rows)==596
    ar=np.load(g.OUT/'draw_predictions.npz')
    means=ar['model_response'];piv=ar['prediction_pivot']
    log=[];result=[]
    cache=os.environ.get('FIT_POLISH_CACHE')
    def load_or_compute(pool):
        tasks=[];cached={}
        for i,row in enumerate(rows[::2]):
            if cache:
                file=Path(cache)/(str(i)+'.npz')
                if file.exists():
                    f=np.load(file);old=json.loads(str(f['rec']));assert old['before']==float(row['refit_SSE'])
                    cached[i]=(old,f['curve'],f['pivot']);continue
            tasks.append((i,row))
        for (i,r),out in zip(tasks,pool.map(calc,[(r,a[0]) for i,r in tasks])):
            cached[i]=out
            if cache:np.savez(Path(cache)/(str(i)+'.npz'),rec=json.dumps(out[0]),curve=out[1],pivot=out[2])
        return cached
    with tempfile.TemporaryDirectory() as t:
        lib=g.compile_kernel(t)
        with ProcessPoolExecutor(max_workers=int(os.getenv('POLISH_WORKERS','4')),initializer=g.init,initargs=(lib,)) as pool:
            ans=load_or_compute(pool)
            if partial:return
            g.csvout('unpolished_draws.csv',rows)
            for i,r in enumerate(rows):
                r['nfev']=int(r['nfev']);r['replicate']=int(r['replicate']);r['success']=r['success']=='True'
                for v in ['alpha','beta','chi','B1_over_c0','initial_SSE','refit_SSE','gain']:
                    if r[v]!='':r[v]=float(r[v])
                if r['closure']=='linear':
                    result.append((r,means[i],piv[i]));continue
                rec,curve,pivot=ans[i//2];log.append(rec)
                r.update({k:rec[k] for k in ('alpha','beta','chi','B1_over_c0')})
                r.update(refit_SSE=rec['after'],gain=r['initial_SSE']-rec['after'],nfev=r['nfev']+rec['simplex_calls'],success=rec['simplex_stop'])
                result.append((r,curve,pivot))
            g.csvout('simplex_audit.csv',log);g.summaries(result,base);g.finish(pool)
    print('Final multistage checks',len(log),'unresolved',sum(not z['simplex_stop'] for z in log))
if __name__=='__main__':run('--partial' in sys.argv)
