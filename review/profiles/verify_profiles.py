"""Cross-check corrected Gitis profiles, grid stencils and stored scores."""
from pathlib import Path
import csv
import numpy as np
R=Path(__file__).resolve().parent
def load(key):
    with (R/key).open() as f:return list(csv.DictReader(f))
def g(key):
    return load('Gitis_'+key+'.csv')
def close(a,b):
    np.testing.assert_allclose(a,b,atol=1.e-12,rtol=1.e-9)
def fields(r,*cols):
    return np.array([float(r[k]) for k in cols])
def verify():
    fit,=[r for r in load('../statistics/results/assumptions.csv') if r['closure']=='multistage' and r['scenario']=='base']
    point=fields(fit,'alpha','chi','B1_over_c0')
    obs=np.array([float(r['concentration_ratio']) for r in load('../../validation/gitis/figure6_experimental_points.csv') if float(r['depth_m'])==.82])
    assert len(obs)==9
    scale=np.sqrt(np.mean(obs**2))
    initial=g('B1_profile')
    checks=g('frozen_profiles')
    refits=g('refitted_profiles')
    assert len(initial)==len(refits)==7 and len(checks)==28
    assert len(g('figure7_transfer'))==60
    assert max(float(r['max_absolute_prediction_change']) for r in g('inactive_thresholds'))==0
    for i,f in enumerate([.5,.7,.85,1.,1.2,1.5,2.]):
        h=point[2]*f
        row=initial[i]
        close(h,float(row['B1_over_c0']))
        close(h,float(refits[i]['value']))
        for n,final,key in [(160,row,'RMSE'),(320,refits[i],'refined_RMSE')]:
            tries=[r for r in g('start_log_'+str(n)) if float(r['factor'])==f]
            pol=[r for r in g('polish_'+str(n)) if abs(float(r['fixed'])-h)<1e-10]
            assert len(tries)==(6 if n==160 else 7) and len(pol)==2
            assert float(final['fast_vs_original_max_error'])<1e-9
            assert final['optimizer_success']=='True'
            ss=float(final['SSE'])
            close(ss,9*float(final[key])**2)
            if i>=5:
                high,=[r for r in g('high_'+str(n)) if abs(float(r['fixed'])-h)<1e-10]
                assert int(high['grid_size'])==(187 if i==5 else 418)
                assert float(high['fast_vs_original_max_error'])<1.e-9
                pol.append(high)
            close(ss,min(float(r['SSE']) for r in pol))
            assert ss <= min(float(r['SSE']) for r in tries)+1e-12
            fixed,=[r for r in checks if int(r['n'])==n and float(r['cfl'])==.8 and abs(float(r['fixed_value'])-h)<1e-10]
            assert ss <= float(fixed['SSE'])+1e-12
            close(float(row['SSE']),float(fixed['baseline_SSE']))
            if n==320:close(float(fixed['RMSE']),float(final['unrefitted_fine_RMSE']))
    st=g('stencils');sv=g('singular_values');gr=g('SSE_gradients')
    assert len(gr)==24 and len(st)==144 and len(sv)==48
    for rec in gr:
        same=lambda r:all(r[k]==rec[k] for k in ['step','n','cfl'])
        step=float(rec['step']);J=[];grad=[]
        for j,name in enumerate(('alpha','charging','B1_over_c0')):
            left,right=sorted([r for r in st if same(r) and r['component']==name],key=lambda r:int(r['sign']))
            y=[];losses=[]
            for r,sign in [(left,-1),(right,1)]:
                close(float(r['coordinate_value']),point[j]*np.exp(sign*step))
                y.append(fields(r,*['prediction_'+str(k+1) for k in range(9)]))
                losses.append(float(r['SSE']))
                close(np.sum((y[-1]-obs)**2),losses[-1])
            J.append((y[1]-y[0])/(2*step*scale))
            grad.append((losses[1]-losses[0])/(2*step))
        close(float(rec['norm_central_SSE_gradient']),np.linalg.norm(grad))
        close(float(rec['RMSE'])**2*9,float(rec['SSE']))
        if int(rec['n'])==160:close(float(rec['RMSE']),float(fit['train_rmse']))
        for coord,denom in [('natural_log',1.),('original_units',point)]:
            saved,=[r for r in sv if same(r) and r['coordinates']==coord]
            close(fields(saved,'sigma1','sigma2','sigma3'),np.linalg.svd(np.column_stack(J)/denom,compute_uv=False))
    print('Checked both grid profiles, all 91 least-squares starts and 32 local refinements, 144 Gitis stencils and 48 spectra.')
if __name__=='__main__':verify()
