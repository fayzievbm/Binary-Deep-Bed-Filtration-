"""Replicate finite-step screens and check mesh, parameter step and scaling effects.
Run as python review/profiles/study.py from the research archive.
"""
import sys
sys.dont_write_bytecode = True
from pathlib import Path
import json, csv, tempfile, shutil, time
import numpy as np
from dataclasses import replace
R = Path(__file__).resolve().parent
source = R.parents[1]
V = source / "validation"
I = source / "strengthening/identifiability"
sys.path.insert(0, str(V))
import validation_solver as vs
_tmp = tempfile.TemporaryDirectory()
vs.ROOT = Path(_tmp.name)
shutil.copy(V / "validation_kernel.cpp", vs.ROOT)


def load(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def save(name,rows):
    with (R / (name+".csv")).open("w", newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)


gdata = [r for r in load(V/"gitis/figure6_experimental_points.csv") if float(r["depth_m"]) == .82]
adata = [r for r in load(V/"alem/data_breakthrough.csv") if r["mode"] == "constant_flow"]
assert len(gdata) == 9 and len(adata) == 26
obs = {"Gitis":np.array([float(r["concentration_ratio"]) for r in gdata]),
       "Alem":np.array([float(r["value"]) for r in adata])}
gx = 10/1.62*(np.array([float(r["time_h"]) for r in gdata])+.1)
ax = np.array([float(r["pore_volumes"]) for r in adata])
afit = json.loads((V/"alem/results/fit_results.json").read_text())
ap = vs.Params(**afit["fits"]["multistage"]["parameters"])
al = vs.Params(**afit["fits"]["linear"]["parameters"])
gpar = np.array([19.061450128382834, 0.17936316860566193, 75.06646497685956])  # corrected base fit
# Pin the reported screening vector so optional reruns of the calibration
# on a different platform do not alter the finite-difference stencil.

apar = np.array([ap.alpha_s, ap.cap])
parameters = {"Alem": apar, "Gitis":gpar}
anames = ("alpha","capacity")
gnames = ("alpha","charging","B1_over_c0")
grids = {"Gitis": (160,320,640),"Alem": (120,240,480)}
ain = afit["concentration_volume_fraction"]


def calc(dataset,n,par,cfl=.8,beta=ap.beta_s,full=False):
    if dataset=="Alem":
        p=replace(ap,alpha_s=par[0],cap=par[1],beta_s=beta)
        res=vs.simulate(p,sample=ax,cin=ain,n=n,cfl=cfl)
    else:
        p=vs.Params(m0=.44,eps=.5,alpha_s=par[0],beta_s=0.,charging=par[1],
                    B1=par[2]*1e-6,B2=.01,cap=.02,mode='rate',forcing=1.)
        res=vs.simulate(p,sample=gx,sample_axis="time",cin=1e-6,depths=(.82/1.62,),n=n,cfl=cfl)
    pred=res["c_normalized"][:,0]
    return (pred,res) if full else pred


def diagnostic(dataset,only_profiles=False):
    g=dataset=="Gitis"
    y=obs[dataset]
    p=parameters[dataset]
    scale=np.sqrt(np.mean(y*y))
    prof=[]
    for name,fn in ([("B1_over_c0","gitis_B1_profile")] if g else
                    [("capacity","alem_capacity_profile"),("beta_s","alem_beta_profile")]):
        for row in load((R/"Gitis_B1_profile.csv") if g else I/(fn+".csv")):
            par=([float(row[k]) for k in ("alpha_s","chi","B1_over_c0")] if g else
                 [float(row["alpha_s"]), float(row.get("capacity",ap.cap))])
            prof.append((name, float(row[name]), par, float(row["beta_s"]) if not g else 0., float(row["SSE"])))
    obj=[];stencils=[];summaries=[];grads=[]
    for n,cfl in [(q,.8) for q in grids[dataset]]+[(grids[dataset][1],.4)]:
        b,res=calc(dataset,n,p,cfl,full=True)
        sse=np.sum((b-y)**2)
        start=time.perf_counter()
        for name,val,par,beta,original in prof:
            pred,run=calc(dataset,n,par,cfl,beta,full=True)
            s=np.sum((pred-y)**2)
            if n==grids[dataset][0]:
                np.testing.assert_allclose(s,original,atol=1e-9,rtol=1e-8)
            obj.append(dict(dataset=dataset,n=n,cfl=cfl,profile=name,fixed_value=val,
                            alpha=par[0],chi=par[1] if g else ap.charging,beta=beta,
                            capacity=.02 if g else par[1],baseline_SSE=original,SSE=s,
                            RMSE=np.sqrt(s/len(y)),relative_drift=(s-original)/original,
                            absolute_delta_RMSE=np.sqrt(s/len(y))-np.sqrt(original/len(y)),
                            steps=int(run['steps'][-1]),max_balance_error=max(run['max_balance_error']),
                            max_B=run['B_profile'].max(),cap_events=int(run['cap_events'][-1])))
        if only_profiles:
            save(dataset+'_frozen_profiles',obj)
            continue
        prev=None
        for h in [.02,.01,.005,.0025,.00125,.000625]:
            J=[];grad=[]
            for j,lab in enumerate(gnames if g else anames):
                pair=[]
                for sign in [-1,1]:
                    pp=p.copy(); pp[j]=np.exp(np.log(p[j])+sign*h)
                    pred=calc(dataset,n,pp,cfl)
                    s=np.sum((pred-y)**2)
                    pair.append((pred,s))
                    stencils.append(dict(dataset=dataset,n=n,cfl=cfl,step=h,component=lab,sign=sign,
                                         coordinate_value=pp[j],SSE=s,**{'prediction_'+str(i+1):v for i,v in enumerate(pred)}))
                J.append((pair[1][0]-pair[0][0])/(2*h*scale))
                grad.append((pair[1][1]-pair[0][1])/(2*h))
            J=np.column_stack(J);grad=np.array(grad)
            # The chain-rule transform d(log p)/dp=1/p is a coordinate sensitivity
            # check on the same stencil, not an independent physical derivative estimate.
            for coords,W in [("natural_log",J),("original_units",J/p)]:
                sv=np.linalg.svd(W,compute_uv=False)
                JJ=W[:,0]; k=len(sv)
                summaries.append(dict(dataset=dataset,n=n,cfl=cfl,step=h,coordinates=coords,
                     sigma1=sv[0],sigma2=sv[1],sigma3=sv[2] if k==3 else "",
                     smallest_over_largest=sv[-1]/sv[0],
                     norm_J=np.linalg.norm(W),SSE=sse,scale_RMS=scale))
            grads.append(dict(dataset=dataset,n=n,cfl=cfl,step=h,SSE=sse,RMSE=np.sqrt(sse/len(y)),
                norm_central_SSE_gradient=np.linalg.norm(grad),dSSE_dlnalpha=grad[0],
                dSSE_dlnchi=grad[1] if g else '',dSSE_dlnratio=grad[2] if g else '',
                dSSE_dlncap='' if g else grad[1],
                norm_J_change_previous_over_current='' if prev is None else np.linalg.norm(J-prev[0])/np.linalg.norm(J),
                norm_gradient_change_previous_over_current='' if prev is None else np.linalg.norm(grad-prev[1])/np.linalg.norm(grad),
                dot_gradient_cosine_with_previous='' if prev is None else grad@prev[1]/(np.linalg.norm(grad)*np.linalg.norm(prev[1])),
                nsteps=int(res["steps"][-1])))
            prev=(J,grad)
        for label,rows in [('frozen_profiles',obj),('stencils',stencils),('singular_values',summaries),('SSE_gradients',grads)]:
            save(dataset+'_'+label,rows)
        print(dataset,n,cfl,np.array([x["sigma2"] for x in summaries[-12::2]]),
              np.array([x["norm_central_SSE_gradient"] for x in grads[-6:]]),
              'seconds',round(time.perf_counter()-start,2),flush=True)

if __name__ == "__main__":
    for dataset in (sys.argv[1:] or ["Gitis","Alem"]):
        if dataset=="Gitis":
            from gitis_profile import inactive,transfer,recalc
            transfer()
            inactive()
            recalc(160)
        diagnostic(dataset)
