"""Create small, auditable summaries without rerunning the simulations."""
from pathlib import Path
import csv,json,numpy as np
R=Path(__file__).resolve().parent

def get(name):
    with (R/(name+".csv")).open() as f:return list(csv.DictReader(f))

def write(name,rows):
    with (R/(name+".csv")).open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)

def solution(ds):
    grid=get("Alem_"+ds+"_candidates")
    fit=get("Alem_"+ds+"_refits")
    boot=[r for r in fit if r['phase']=='bootstrap']
    diff=np.array([float(r['SSE_at_saved_fit'])-float(r['refitted_SSE']) for r in boot])
    assert min(diff)>-1e-12 and len(boot)==199
    q=float(np.quantile(diff,.95))
    sse=np.array([float(r['original_SSE']) for r in grid])
    # Grid-restricted, plug-in calibration by empirical SSE improvement over
    # generating parameters. Regions are conditional on this simulation law.
    mask=sse<=min(sse)+q
    aa=np.array([float(r["alpha"]) for r in grid]);bb=np.array([float(r["beta"]) for r in grid])
    region=[{key:row[key] for key in ['alpha','beta','original_SSE']} for flag,row in zip(mask,grid) if flag]
    write("Alem_"+ds+"_joint_region",region)
    d=[r for r in fit if r['phase']=='digitization_only']
    vals=np.array([float(r["refit_rmse"]) for r in d])
    z=dict(closure=ds,bootstrap_replicates=len(boot),q95_improvement=q,SSE_min=float(min(sse)),
           conditional_SSE_limit=float(min(sse)+q),accepted=len(region),grid_size=len(grid),
           alpha_lo=min(aa[mask]),alpha_hi=max(aa[mask]),beta_lo=min(bb[mask]),beta_hi=max(bb[mask]),
           alpha_hits_grid_edge=bool(min(aa[mask])==min(aa) or max(aa[mask])==max(aa)),
           beta_hits_lower_edge=bool(min(bb[mask])==min(bb)),beta_hits_upper_edge=bool(max(bb[mask])==max(bb)),
           digitization_min=min(vals),digitization_max=max(vals))
    print(z);return z

def review(ds):
    low,mid,high=(160,320,640) if ds=="Gitis" else (120,240,480)
    objs=get(ds+'_frozen_profiles')
    norms=get(ds+'_SSE_gradients')
    sv=get(ds+'_singular_values')
    opt=get(ds+'_refitted_profiles')
    assert all(r["optimizer_success"]=="True" for r in opt)
    assert len(opt)==(7 if ds=="Gitis" else 11)
    assert len(objs)==4*len(opt) and len(norms)==24 and len(sv)==48
    details=[]
    for name in sorted({r['profile'] for r in objs}):
        ref=[r for r in objs if int(r['n'])==high and r["profile"]==name]
        fine=[r for r in opt if r["profile"]==name]
        details.append(dict(data=ds,profile=name,base_n=low,refit_n=mid,finest_n=high,
                            max_frozen_RMSE_drift_to_finest=max(abs(float(r["absolute_delta_RMSE"])) for r in ref),
                            max_reevaluated_SSE_fractional_drift_to_finest=max(abs(float(r["relative_drift"])) for r in ref),
                            max_refitted_RMSE_drift_to_double=max(abs(float(r['delta_vs_archived'])) for r in fine),
                            min_refitted_RMSE=min(float(r['refined_RMSE']) for r in fine),
                            max_refitted_RMSE=max(float(r['refined_RMSE']) for r in fine),
                            max_abs_speedup_discrepancy=max(float(r['fast_vs_original_max_error']) for r in fine)))
    print(details)
    return details

if __name__=='__main__':
    write('profile_summary',review("Gitis")+review("Alem"))
    write('Alem_grid_regions',[solution(ds) for ds in ("multistage","linear")])
