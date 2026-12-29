"""Local doubled-grid refits for the sensitivity profiles and numerical cross-checks."""
from study import *
from accelerated import fast
from scipy.optimize import least_squares, minimize, minimize_scalar
import os

def tests():
    """Compare high-throughput evaluator with original in each branch of use."""
    checks=[]
    for ds,n,par,beta,linear in [
        ("Gitis",160,gpar,0,False),("Gitis",320,gpar,0,False),
        ("Alem",120,apar,ap.beta_s,False),("Alem",240,apar,ap.beta_s,False),
        ("Alem",120,(.27,.02),.004,False),("Alem",120,(.3351737,.01),1e-7,False),
        ("Alem",120,(.70204,.02),.03,False),("Alem",120,(.1667826,.02),0,False),
        ("Alem",120,(al.alpha_s,al.cap),al.beta_s,True)]:
        if linear:
            orig=vs.simulate(al,sample=ax,cin=ain,n=n)["c_normalized"][:,0]
        else:orig=calc(ds,n,par,beta=beta)
        quick=fast(ds,n,par,beta,linear)
        delta=max(abs(orig-quick))
        print(ds,n,par,delta,flush=True)
        assert delta < 1e-9
        checks.append(dict(dataset=ds,n=n,alpha=par[0],second=par[1],
                           third=par[2] if ds=='Gitis' else "",beta=beta,linear=linear,
                           max_abs_discrepancy=delta))
    save("speedup_benchmarks",checks)

def run(ds):
    g=(ds=="Gitis");n=320 if g else 240
    rows=[r for r in load(R/(ds+"_frozen_profiles.csv")) if int(r['n'])==n and float(r["cfl"])==.8]
    y=obs[ds]; reports=[]
    for row in rows:
        what=row["profile"];v=float(row["fixed_value"])
        seed_alpha=float(row["alpha"]); seed_beta=float(row["beta"])
        seed_sse=float(row["SSE"])
        evaluations=[]
        def trial(par,beta=0):
            pred=fast(ds,n,par,beta)
            res=pred-y
            evaluations.append((float(res@res),par,beta))
            return res
        if g:
            seed_chi=float(row["chi"])
            def loss(z):return trial([*np.exp(z),v])
            opt=least_squares(loss,np.log([seed_alpha,seed_chi]),bounds=(np.log([.1,.01]),np.log([100.,1.])),
                              ftol=1e-8,xtol=1e-7,gtol=1e-8,max_nfev=30,diff_step=1e-3)
        elif what=="capacity":
            def loss(z):
                a,b=10**z;r=trial([a,v],b);return r@r/len(y)
            opt=minimize(loss,np.log10([seed_alpha,seed_beta]),method='Nelder-Mead',
                         bounds=[(-3.,.5),(-7.,.3)],options=dict(maxiter=75,xatol=3e-4,fatol=2e-8))
        else:
            def loss(z):
                r=trial([np.exp(z),ap.cap],v)
                return r@r/len(y)
            loss(np.log(seed_alpha))
            opt=minimize_scalar(loss,method="bounded",bounds=(np.log(1e-3),np.log(10**.5)),
                                options=dict(xatol=3e-4,maxiter=32))
        assert abs(evaluations[0][0]-seed_sse)<1e-8
        best,par,beta=min(evaluations,key=lambda v:v[0])
        # Re-score every selected candidate using the original, unmodified kernel.
        original=calc(ds,n,par,beta=beta); res=original-y
        discrepancy=max(abs(original-fast(ds,n,par,beta)))
        assert discrepancy<1e-9
        sse=res@res
        assert sse <= seed_sse+1e-9
        coarse=np.sqrt(float(row["baseline_SSE"])/len(y))
        new=np.sqrt(sse/len(y))
        reports.append(dict(dataset=ds,profile=what,value=v,n=n,
                            archived_RMSE=coarse,unrefitted_fine_RMSE=np.sqrt(seed_sse/len(y)),
                            refined_RMSE=new,delta_vs_archived=new-coarse,
                            alpha=par[0],beta=beta,chi=par[1] if g else ap.charging,
                            cap=.02 if g else par[1],SSE=sse,trial_count=len(evaluations),
                            optimizer_termination=opt.message,optimizer_success=opt.success,
                            fast_vs_original_max_error=discrepancy))
        print(ds,what,round(v,6),coarse,new,len(evaluations),flush=True)
        save(ds+"_refitted_profiles",reports)

if __name__=="__main__":
    if len(sys.argv)==1 or "test" in sys.argv:tests()
    for ds in (sys.argv[1:] or ["Gitis","Alem"]):
        if ds!="test":run(ds)
