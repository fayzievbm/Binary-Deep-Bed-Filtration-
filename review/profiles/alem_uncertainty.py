"""Model-conditional Alem refits on explicit finite sets, preserving the archived observation split."""
from study import *
from accelerated import fast
import itertools
seed=476510102
B=199; D=99; n=120
y=obs["Alem"]
dx=np.array([float(row["digitization_x_bound_PV"]) for row in adata])
dy=np.array([float(row["digitization_value_bound"]) for row in adata])
assert np.all(ax[1:]-dx[1:] > ax[:-1]+dx[:-1])
assert (ax-dx).min() > 0


def sample(linear):
    p=al if linear else ap
    kind=p.kinetics
    if linear:
        aa=p.alpha_s*(1+np.arange(-24,25)*.005)
        bb=p.beta_s*(1+np.arange(-20,21)*.01)
    else:
        aa=p.alpha_s*np.exp(np.unique(np.r_[np.arange(-15,16)*.04,np.arange(-6,7)*.005]))
        bb=np.array([1e-7,1e-6,1e-5,3e-5,1e-4,2e-4,4e-4,6e-4,8e-4,.001,.0015,.002,.003,.004,.006,.008,.010,.015])
    grid=np.array(list(itertools.product(aa,bb)))
    def simulate(a,b,x):
        return fast("Alem",n,[a,p.cap],b,linear,x)
    # Candidate predictions and observation times are fixed independently of the noise draws.
    t=time.perf_counter()
    H=np.stack([simulate(a,b,ax) for a,b in grid])
    print('grid',kind,H.shape,time.perf_counter()-t,flush=True)
    a0,b0=p.alpha_s,p.beta_s
    pred=simulate(a0,b0,ax)
    assert np.isclose(np.linalg.norm(pred-y)/np.sqrt(y.size),
            np.sqrt(afit["fits"][kind]["fit_mean_squared_error_N120"]),atol=1e-10)
    # Directly compare the observations and both models at identical jittered coordinates.
    sig=np.linalg.norm(pred-y)/np.sqrt(len(y)-2)
    model=[];stats=[];bands=[]; checks=[]
    grid_sse=np.sum((H-y)**2,axis=1)
    i0=np.argmin(grid_sse)
    assert np.any((grid[:,0]==a0)&(grid[:,1]==b0))
    for phase,count in [("bootstrap",B),("digitization_only",D)]:
        draws=[];out=[]
        for i in range(count):
            rng=np.random.default_rng(np.random.SeedSequence([seed,i,int(phase=="digitization_only")]))
            xj=ax+rng.uniform(-dx,dx)
            read=rng.uniform(-dy,dy)
            at_jitter=simulate(a0,b0,xj)
            # For digitization alone, move the observed responses to nominal x by
            # subtracting the change of the saved curve. This retains model bias.
            # For the bootstrap, observations arise under the saved law at shifted x.
            target=at_jitter+read+sig*rng.standard_normal(y.size) if phase=="bootstrap" else y+read+pred-at_jitter
            ss=np.sum((H-target)**2,axis=1)
            j=np.argmin(ss)
            a,b=grid[j]
            if phase=="bootstrap":
                future=simulate(a0,b0,ax+rng.uniform(-dx,dx))+rng.uniform(-dy,dy)+sig*rng.standard_normal(y.size)
                forecast=pred+future-H[j]
            else:
                forecast=H[j]
            rmse=np.sqrt(ss[j]/len(y))
            if i<3:
                orig=vs.simulate(replace(p,alpha_s=a,beta_s=b),sample=ax,cin=ain,n=n)["c_normalized"][:,0]
                deviation=max(abs(orig-H[j]))
                checks.append(deviation)
                assert deviation<1e-9
            model.append(dict(closure=kind,phase=phase,index=i,alpha=a,beta=b,refit_rmse=rmse,
                              fixed_rmse=np.linalg.norm(pred-target)/np.sqrt(len(y)),refitted_SSE=ss[j],
                              SSE_at_saved_fit=np.sum((pred-target)**2)))
            draws.append((a,b,rmse));out.append([H[j],forecast])
        da,db,rm=np.array(draws).T
        quant=lambda w: list(np.quantile(w,[.025,.5,.975]))
        state=dict(closure=kind,phase=phase,replicates=count,alpha_Bonferroni=list(np.quantile(da,[.0125,.9875])),
                   beta_Bonferroni=list(np.quantile(db,[.0125,.9875])),
                   alpha_marginal=quant(da),beta_marginal=quant(db),rmse=quant(rm),
                   alpha_at_lower=int((da==aa[0]).sum()),alpha_at_upper=int((da==aa[-1]).sum()),
                   beta_at_lower=int((db==bb[0]).sum()),beta_at_upper=int((db==bb[-1]).sum()),
                   rmse_min=rm.min(),rmse_max=rm.max(),working_sigma=sig if phase=="bootstrap" else 0.)
        print(state,flush=True)
        stats.append(state)
        for j,x in enumerate(ax):
            curves=np.array(out)
            M=quant(curves[:,0,j]);P=quant(curves[:,1,j])
            bands.append(dict(closure=kind,phase=phase,pore_volumes=x,observed=y[j],saved_curve=pred[j],
                              mean_p025=M[0],mean_p50=M[1],mean_p975=M[2],
                              predictive_p025=P[0] if phase=="bootstrap" else '',
                              predictive_p50=P[1] if phase=="bootstrap" else '',
                              predictive_p975=P[2] if phase=="bootstrap" else ''))
    save("Alem_"+kind+"_refits",model)
    save("Alem_"+kind+"_intervals",bands)
    save("Alem_"+kind+"_candidates",[dict(alpha=r[0],beta=r[1],original_SSE=grid_sse[j],
             **{f'pred_{k+1}':v for k,v in enumerate(H[j])}) for j,r in enumerate(grid)])
    summary=dict(seed=seed,cells=n,closure=kind,alpha=aa.tolist(),beta=bb.tolist(),
                  archived_pair=[a0,b0],archived_rmse=np.linalg.norm(pred-y)/np.sqrt(len(y)),
                  minimum_grid_pair=grid[i0].tolist(),minimum_grid_rmse=np.sqrt(grid_sse[i0]/len(y)),
                  max_crosscheck_error=max(checks),summaries=stats)
    (R/f"Alem_{kind}_uncertainty.json").write_text(json.dumps(summary,indent=2)+"\n")
if __name__=="__main__":
    for typ in sys.argv[1:] or ["multistage","linear"]:
        sample(typ=="linear")
