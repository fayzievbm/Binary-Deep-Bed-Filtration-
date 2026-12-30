"""Reproducible conditional Gitis calibration audit for the first revision.

Run from any directory. Only the nine x=0.82 m responses enter fitting.
Column depths are not independent experiments. See README for interpretation.
"""
import os
for v in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[v]='1'
from pathlib import Path
import csv,ctypes,subprocess,sys,tempfile,json,time,math
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.optimize import differential_evolution,least_squares
HERE=Path(__file__).resolve().parent
VAL=HERE.parents[1]/'validation'
DATA=VAL/'gitis'
OUT=HERE/'results'
OUT.mkdir(exist_ok=True)
DATA_ROWS=list(csv.DictReader((DATA/'figure6_experimental_points.csv').open()))
t=np.array([float(row['time_h']) for row in DATA_ROWS]).reshape(3,9)
y=np.array([float(row['concentration_ratio']) for row in DATA_ROWS]).reshape(3,9)
dx=np.array([float(row['time_digitization_envelope_h']) for row in DATA_ROWS[:9]])
dy=np.array([float(row['ratio_digitization_envelope']) for row in DATA_ROWS[:9]])
assert np.all(t==t[:1]) and [float(row['depth_m']) for row in DATA_ROWS]==[.82]*9+[1.02]*9+[1.62]*9
X=t[0];Y=y[0]
def csvout(name,rows):
    with (OUT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def dump(name,data):
    (OUT/name).write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
def init(lib):
    global K
    K=ctypes.CDLL(str(lib)).predict
    a=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    K.argtypes=[ctypes.c_int]*2+[a]+[ctypes.c_double]*6+[ctypes.c_int,a]
    K.restype=ctypes.c_int
def compile_kernel(tmp):
    lib=Path(tmp)/'fixed_flux.so'
    subprocess.run(['g++','-O3','-std=c++17','-march=native','-mprefer-vector-width=512','-ffp-contract=off',
                    '-fopenmp-simd','-fPIC','-shared',str(HERE/'fixed_flux.cpp'),'-o',str(lib)],check=True)
    init(lib)
    return lib
def predict(z,n=160,x=X,c0=1e-6,offset=.1,eps=.5,power=1.,short=False):
    sx=np.ascontiguousarray(10./1.62*(x+offset))
    assert sx[0]>0 and np.diff(sx).min()>0
    out=np.zeros((3,len(x)))
    if len(z)==3:
        al,chi,r=np.exp(z);be=0.
    else:
        al,be=z;chi=.5;r=1.
    status=K(n,len(x),sx,c0,eps,al,be,chi,r,(2 if short else 1) if len(z)==3 else 0,out)
    if status:raise ArithmeticError(status)
    return np.maximum(out,0.)**power
def bounds(kind):
    if kind=='multistage':return (np.log([.1,.01,.01]),np.log([100.,1.,1000.]))
    return (np.array([.01,0.]),np.array([100.,10.]))
def reported(z):
    if len(z)==3:
        a,c,r=np.exp(z);return dict(alpha=float(a),beta=0.,chi=float(c),B1_over_c0=float(r))
    return dict(alpha=float(z[0]),beta=float(z[1]),chi='',B1_over_c0='')
def residual(z,sel,n,obs,opts):
    try:return predict(z,n=n,**opts)[0,sel]-obs[sel]
    except ArithmeticError:return np.full(sel.sum(),10.)
def local(start,sel,n,obs,opts,kind,limit=180):
    return least_squares(residual,start,args=(sel,n,obs,opts),bounds=bounds(kind),diff_step=.001,
                         ftol=1e-9,xtol=1e-8,gtol=1e-9,max_nfev=limit)
def fit(kind,sel,opts,obs=Y):
    if kind=='linear':
        starts=[[5.,0.],[5.,.01]]
    else:
        pre=[local(np.log(v),sel,80,obs,opts,kind) for v in
             [[8.,.45,15.],[8.,.45,40.],[12.,.3,60.],[6.,.6,10.]]]
        best=min(pre,key=lambda f:f.cost)
        def loss(z):
            r=residual(z,sel,80,obs,opts);return r@r
        glob=differential_evolution(loss,list(zip(*bounds(kind))),seed=20261125,x0=best.x,
                                    popsize=8,maxiter=45,polish=False,tol=1e-7,workers=1)
        w=glob.x if glob.fun<best.cost*2 else best.x
        starts=[local(w,sel,80,obs,opts,kind).x]
    fits=[local(v,sel,160,obs,opts,kind) for v in starts]
    return min(fits,key=lambda f:f.cost)
def rmse(err):return float(np.sqrt(np.mean(err**2)))
def one_cv(task):
    kind,i,scenario,opts=task
    sel=np.arange(9)!=i
    f=fit(kind,sel,opts)
    pred=predict(f.x,**opts)
    row=dict(closure=kind,scenario=scenario,index_omitted=i+1,**reported(f.x),train_rmse=rmse(f.fun),
             omitted_obs=float(Y[i]) if i>=0 else '',omitted_prediction=float(pred[0,i]) if i>=0 else '',
             omitted_error=float(pred[0,i]-Y[i]) if i>=0 else '',
             deeper_rmse=rmse(pred[1:]-y[1:]) if i<0 else '',success=bool(f.success))
    print('fit',kind,scenario,i+1,round(row['train_rmse'],6),row['omitted_error'],row['success'],flush=True)
    return row,pred
SCENARIOS={
 'base':{},
 'c0_1e-7':{'c0':1e-7}, 'c0_1e-5':{'c0':1e-5},
 'clock_0.08h':{'offset':.08}, 'clock_0.15h':{'offset':.15},
 'porosity_0.3':{'eps':.3},'porosity_0.7':{'eps':.7},
 'power_0.9':{'power':.9},'power_1.1':{'power':1.1}}
KINDS=('multistage','linear')
def main_cv(pool):
    jobs=[(k,i,'base',{}) for i in range(-1,9) for k in KINDS]
    results=list(pool.map(one_cv,jobs))
    loo=[r for r,p in results if r['index_omitted']>0]
    csvout('loo.csv',loo)
    info={}
    for k in KINDS:
        err=np.array([r['omitted_error'] for r in loo if r['closure']==k])
        info[k]=dict(RMSE=rmse(err),MAE=float(np.mean(abs(err))),maximum=float(abs(err).max()))
    print('LOO',info,flush=True);dump('cv_summary.json',info)
    extra=[(k,-1,s,o) for s,o in SCENARIOS.items() if s!='base' for k in KINDS]
    results=results[:2]+list(pool.map(one_cv,extra))
    csvout('assumptions.csv',[r for r,p in results])
    rows=[]
    for row,pred in results:
        for i,r in enumerate(DATA_ROWS):
            rows.append(dict(closure=row['closure'],scenario=row['scenario'],id=r['point_id'],
                depth=r['depth_m'],time=r['time_h'],obs=r['concentration_ratio'],
                prediction=pred.ravel()[i],role='fit' if i<9 else 'spatial_holdout'))
    csvout('assumption_predictions.csv',rows)
def run_stage(mode):
    with tempfile.TemporaryDirectory() as tmp:
        lib=compile_kernel(tmp)
        with ProcessPoolExecutor(max_workers=3,initializer=init,initargs=(lib,)) as pool:
            if mode in ['all','cv']:main_cv(pool)
            if mode in ['all','boot']:main_boot(pool)
            if mode in ['all','boot','finish']:finish(pool)
            if mode in ['all','check']:check(tmp)
SEED=4765101
B=199
D=99
def qtile(vals,probs):
    return np.quantile(vals,probs,axis=0,method='linear')
def one_refit(job):
    kind,idx,mode,z0,mu,sig=job
    gen=np.random.default_rng(np.random.SeedSequence([SEED,idx,int(mode=='digitization')]))
    # Pair Monte Carlo variates between closures. No deeper observations in this calculation.
    tx=X+gen.uniform(-dx,dx)
    ey=gen.uniform(-dy,dy)
    if mode=='digitization':
        ynew=Y+ey; opts={'x':tx}
        mu_actual=predict(z0,x=tx)[0]
    else:
        ynew=predict(z0,x=tx)[0]+ey+sig*gen.standard_normal(9);opts={}
        mu_actual=mu[0]
    sel=np.ones(9,dtype=bool)
    f=local(z0,sel,160,ynew,opts,kind)
    if not f.success:
        # Return a bounded derivative-free estimate from the last available iterate.
        from scipy.optimize import minimize
        def loss(z):
            v=residual(z,sel,160,ynew,opts);return v@v
        alt=minimize(loss,f.x,method='Nelder-Mead',bounds=list(zip(*bounds(kind))),
                     options={'maxiter':450,'xatol':1e-6,'fatol':1e-11})
        if alt.fun<=2*f.cost:
            f.cost=alt.fun/2;f.x=alt.x;f.success=alt.success
        f.nfev+=alt.nfev

    se0=np.sum((mu_actual-ynew)**2)
    # Maintain nested SSE in the event a local solver returns with higher cost.
    z=f.x if 2*f.cost<=se0 else z0
    ss=min(2*f.cost,se0)
    curve=predict(z)
    if mode=='bootstrap':
        next_y=predict(z0,x=X+gen.uniform(-dx,dx))+gen.uniform(-dy,dy,size=(3,9))+sig*gen.standard_normal((3,9))
        pred=mu+next_y-curve
    else:pred=curve
    result={'mode':mode,'replicate':idx,'closure':kind,**reported(z),'success':bool(f.success),
             'nfev':int(f.nfev),'initial_SSE':float(se0),'refit_SSE':float(ss),'gain':float(se0-ss)}
    return result,curve,pred
def summaries(data,base):
    rows=[];intervals=[];summary={}
    for mode in ('bootstrap','digitization'):
        for kind in KINDS:
            sets=[(r,m,p) for r,m,p in data if r['closure']==kind and r['mode']==mode]
            if not sets:continue
            rec,curves,pred=zip(*sets)
            if mode=='bootstrap':
                cutoff=float(qtile([r['gain'] for r in rec],.95))
                threshold=base[kind]['SSE']+cutoff
            else:cutoff=threshold=None
            qmean=qtile(curves,[.025,.5,.975]);qpred=qtile(pred,[.025,.975])
            for i,item in enumerate(DATA_ROWS):
                vals=[q.ravel()[i] for q in qmean]; pr=[q.ravel()[i] for q in qpred]
                rows.append(dict(closure=kind,mode=mode,id=item['point_id'],depth=item['depth_m'],
                        time=item['time_h'],obs=item['concentration_ratio'],base=base[kind]['pred'].ravel()[i],
                        mean_lo=vals[0],mean_median=vals[1],mean_hi=vals[2],prediction_lo=pr[0] if mode=='bootstrap' else '',
                        prediction_hi=pr[1] if mode=='bootstrap' else ''))
            params=['alpha','chi','B1_over_c0'] if kind=='multistage' else ['alpha','beta']
            for param in params:
                vals=qtile([r[param] for r in rec],[.025,.5,.975])
                intervals.append(dict(closure=kind,mode=mode,parameter=param,base=base[kind][param],
                       lower=vals[0],median=vals[1],upper=vals[2]))
            summary[kind+'_'+mode]=dict(draws=len(rec),successful_stops=sum(r['success'] for r in rec),
                SSE=base[kind]['SSE'],sigma=base[kind]['sigma'] if mode=='bootstrap' else None,
                gain_p95=cutoff,conditional_joint_SSE_limit=threshold,
                beta_le_1e_8=sum(r['beta']<=1e-8 for r in rec) if kind=='linear' else None)
    csvout('parameter_intervals.csv',intervals);csvout('response_bands.csv',rows)
    csvout('refit_draws.csv',[r for r,m,p in data]);dump('uncertainty_summary.json',summary)
    np.savez_compressed(OUT/'draw_predictions.npz',model_response=np.array([m for r,m,p in data]),
       prediction_pivot=np.array([p if r['mode']=='bootstrap' else np.full((3,9),np.nan) for r,m,p in data]))
def main_boot(pool):
    src=list(csv.DictReader((OUT/'assumptions.csv').open()))
    base={}
    for k in KINDS:
        row=next(r for r in src if r['closure']==k and r['scenario']=='base')
        z=np.log([float(row[q]) for q in ['alpha','chi','B1_over_c0']]) if k=='multistage' else np.array([float(row[q]) for q in ['alpha','beta']])
        mu=predict(z);sse=float(np.sum((mu[0]-Y)**2))
        base[k]=dict(z=z,pred=mu,SSE=sse,sigma=math.sqrt(sse/(9-len(z))),**reported(z))
    jobs=[(k,i,mode,base[k]['z'],base[k]['pred'],base[k]['sigma']) for mode,n in [('bootstrap',B),('digitization',D)] for i in range(n) for k in KINDS]
    data=[]
    for v in pool.map(one_refit,jobs):
        data.append(v)
        if len(data)%50==0 or len(data)==2*B:
            print(time.ctime(),len(data),'draws',flush=True)
            summaries(data,base)
    summaries(data,base)
    print('done',time.ctime(),flush=True)
def curve():
    src=list(csv.DictReader((OUT/'assumptions.csv').open()))
    old=list(csv.DictReader((DATA/'figure6_plot_curves.csv').open()))
    tx=np.array([float(r['published_time_h']) for r in old[:300]])
    row=next(r for r in src if r['closure']=='linear' and r['scenario']=='base')
    z=[float(row['alpha']),float(row['beta'])]
    corrected=predict(z,x=tx).ravel()
    m=predict(np.log([float(src[0][v]) for v in ['alpha','chi','B1_over_c0']]),x=tx).ravel()
    for r,p,q in zip(old,corrected,m): r.update(linear_ratio=float(p),multistage_ratio=float(q))
    csvout('figure8_curves.csv',old)
def check(tmp):
    """Compare against an isolated build of the supplied scalar solver."""
    import shutil,sys,hashlib,importlib.util
    import scipy
    for n in ['validation_kernel.cpp','validation_solver.py']:shutil.copy2(VAL/n,Path(tmp)/n)
    spec=importlib.util.spec_from_file_location('archived_validation',Path(tmp)/'validation_solver.py')
    module=importlib.util.module_from_spec(spec);sys.modules[spec.name]=module
    spec.loader.exec_module(module)
    hist=json.loads((DATA/'fit_gitis_results.json').read_text())
    newrows=list(csv.DictReader((OUT/'assumptions.csv').open()))
    old=hist['linear_baseline'];al=old['alpha_s'];be=old['beta_s']
    l=[float(newrows[1][q]) for q in ['alpha','beta']]
    m=np.array(hist['fitted_theta_log'])
    newm=np.log([float(newrows[0][q]) for q in ['alpha','chi','B1_over_c0']])
    cases=[('multistage_revised',newm),('multistage_archived',m),('linear_zero',[al,0.]),('linear_finite',[al,.01]),
           ('linear_archived',[al,be]),('linear_revised',l),('linear_revised_zero',[l[0],0])]
    table=[];stored={}
    for label,z in cases:
        k='multistage' if len(z)==3 else 'linear'
        p=reported(z)
        model=module.Params(m0=.44,eps=.5,alpha_s=p['alpha'],beta_s=p['beta'],
                         B1=p['B1_over_c0']*1e-6 if k=='multistage' else .001,
                         charging=p['chi'] if k=='multistage' else .5,
                         B2=.01,cap=.02,mode='rate',forcing=1.,kinetics=k)
        trace=predict(z)
        ref=module.simulate(model,sample=10./1.62*(X+.1),sample_axis='time',
                 cin=1e-6,depths=np.array([.82,1.02,1.62])/1.62,n=160)['c_normalized']
        err=float(abs(ref.T-trace).max())
        if label in ['multistage_archived','multistage_revised','linear_zero','linear_finite','linear_revised_zero']:
            assert err<1.e-9,(label,err)
        table.append(dict(case=label,**p,max_prediction_difference=err,
            original_calibration_RMSE=rmse(ref[:,0]-Y),stable_calibration_RMSE=rmse(trace[0]-Y),
            original_holdout_RMSE=rmse(ref[:,1:].T-y[1:]),stable_holdout_RMSE=rmse(trace[1:]-y[1:])))
        stored[label]=trace
    csvout('implementation_check.csv',table)
    dump('precision_check.json',dict(max_stable_effect_of_archived_tiny_beta=float(abs(stored['linear_archived']-stored['linear_zero']).max()),
         max_stable_effect_of_refit_tiny_beta=float(abs(stored['linear_revised']-stored['linear_revised_zero']).max()),
         python=sys.version.split()[0],numpy=np.__version__,scipy=scipy.__version__,
         compiler=subprocess.check_output(['g++','--version'],text=True).splitlines()[0],
         kernel_sha256=hashlib.sha256((VAL/'validation_kernel.cpp').read_bytes()).hexdigest(),
         digits_sha256=hashlib.sha256((DATA/'figure6_experimental_points.csv').read_bytes()).hexdigest()))
    mesh=[]
    for kind,z in zip(KINDS,[newm,l]):
        base=predict(z)
        for n in [80,160,320,640]:
            cur=predict(z,n=n)
            mesh.append(dict(closure=kind,n=n,calibration_RMSE=rmse(cur[0]-Y),holdout_RMSE=rmse(cur[1:]-y[1:]),
                   max_change_from_160=float(abs(cur-base).max())))
    csvout('fixed_mesh.csv',mesh)
    curve()
def finish(pool):
    """Aggregate the current draw-level estimates. The separate simplex stage finalizes all fits."""
    src=list(csv.DictReader((OUT/'assumptions.csv').open()))
    base={}
    for k in KINDS:
        r=next(r for r in src if r['closure']==k and r['scenario']=='base')
        z=np.log([float(r[q]) for q in ['alpha','chi','B1_over_c0']]) if k=='multistage' else np.array([float(r[q]) for q in ['alpha','beta']])
        mu=predict(z);sse=float(np.sum((mu[0]-Y)**2))
        base[k]=dict(z=z,pred=mu,SSE=sse,sigma=math.sqrt(sse/(9-len(z))),**reported(z))
    rows=list(csv.DictReader((OUT/'refit_draws.csv').open()))
    assert len(rows)==2*(B+D)
    dat=np.load(OUT/'draw_predictions.npz')
    data=[]
    means=dat['model_response'];piv=dat['prediction_pivot']
    for j,r in enumerate(rows):
        r['replicate']=int(r['replicate']);r['nfev']=int(r['nfev']);r['success']=r['success']=='True'
        for q in ['alpha','beta','chi','B1_over_c0','initial_SSE','refit_SSE','gain']:
            if r[q]!='':r[q]=float(r[q])
        data.append((r,means[j],piv[j]))
    summaries(data,base)
    assert all(r['refit_SSE']<=r['initial_SSE']+1e-12 for r,m,p in data)
    joint=[];sim=[];influence=[]
    for k in KINDS:
        samples=[(r,m,p) for r,m,p in data if r['mode']=='bootstrap' and r['closure']==k]
        s=base[k]['SSE'];gain95=qtile([r['gain'] for r,m,p in samples],.95)
        mean=base[k]['pred'];pred=np.stack([p for r,m,p in samples])
        maxerr=np.max(abs(pred-mean),axis=(1,2))
        delta=qtile(maxerr,.95)
        joint.append(dict(closure=k,SSE=s,gain_p95=gain95,local_joint_SSE_limit=s+gain95,
                    max_error_p95=delta,unfinished_stops=sum(not r['success'] for r,m,p in samples),
                    coverage_spatial_symbols=int((abs(y[1:]-mean[1:])<=delta).sum())))
        for i,item in enumerate(DATA_ROWS):
            v=mean.ravel()[i]
            sim.append(dict(closure=k,point=item['point_id'],base=v,lower=v-delta,upper=v+delta))
        loo=[r for r in csv.DictReader((OUT/'loo.csv').open()) if r['closure']==k]
        nums=np.array([float(r['omitted_error']) for r in loo])
        influence.extend([dict(closure=k,time=X[i],error=v,share_SSE=v*v/(nums@nums)) for i,v in enumerate(nums)])
    csvout('joint_uncertainty.csv',joint)
    csvout('simultaneous_bands.csv',sim)
    csvout('omission_influence.csv',influence)
    # Empirical spread between scenarios. These ranges carry no assigned probabilities.
    scenario_preds=list(csv.DictReader((OUT/'assumption_predictions.csv').open()))
    out=[]
    for k in KINDS:
        for item in DATA_ROWS:
            a=[r for r in scenario_preds if r['closure']==k and r['id']==item['point_id']]
            assert len(a)==len(SCENARIOS)
            lo=min(a,key=lambda r:float(r['prediction']))
            hi=max(a,key=lambda r:float(r['prediction']))
            out.append(dict(closure=k,point=item['point_id'],observed=item['concentration_ratio'],
                   smallest=lo['prediction'],low_case=lo['scenario'],largest=hi['prediction'],high_case=hi['scenario']))
    csvout('assumption_ranges.csv',out)
if __name__=='__main__':
    if len(sys.argv)>1:
        raise SystemExit('Use reproduce.py for the complete correction or multistart.py cv for the initial fits.')
    from reproduce import run
    run()
