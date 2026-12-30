"""Check the stored Gitis audit against original responses and draw-level outputs."""
from pathlib import Path
import csv,json,hashlib
import numpy as np
HERE=Path(__file__).resolve().parent
DATA=HERE.parents[1]/'validation'/'gitis'
OUT=HERE/'results'
def read(path):return list(csv.DictReader(path.open()))
def rows(name):return read(OUT/name)
def js(name):return json.loads((OUT/name).read_text())
def close(x,y):np.testing.assert_allclose(np.array(x,dtype=float),np.array(y,dtype=float),rtol=1e-11,atol=1e-14)
ref=read(DATA/'figure6_experimental_points.csv')
Y=np.array([float(r['concentration_ratio']) for r in ref])
assert len(Y)==27
assert hashlib.sha256((DATA/'figure6_experimental_points.csv').read_bytes()).hexdigest()==js('precision_check.json')['digits_sha256']
assert js('precision_check.json')['max_stable_effect_of_refit_tiny_beta']<1e-9
assert len(rows('figure8_curves.csv'))==900
assert len(rows('assumption_predictions.csv'))==2*9*27
assert len(rows('assumption_ranges.csv'))==2*27
data=rows('refit_draws.csv');assert len(data)==596 and all(r['success']=='True' for r in data)
arr=np.load(OUT/'draw_predictions.npz')
fit=arr['model_response'];piv=arr['prediction_pivot']
assert fit.shape==piv.shape==(596,3,9)
for k in ['multistage','linear']:
    loo=[r for r in rows('loo.csv') if r['closure']==k]
    assert [int(r['index_omitted']) for r in loo]==list(range(1,10))
    err=np.array([float(r['omitted_prediction']) for r in loo])-Y[:9]
    close(np.sqrt(np.mean(err**2)),js('cv_summary.json')[k]['RMSE'])
    for r in rows('assumptions.csv'):
        if r['closure']!=k:continue
        pred=np.array([float(a['prediction']) for a in rows('assumption_predictions.csv') if a['closure']==k and a['scenario']==r['scenario']])
        close(np.sqrt(np.mean((pred[:9]-Y[:9])**2)),r['train_rmse'])
        close(np.sqrt(np.mean((pred[9:]-Y[9:])**2)),r['deeper_rmse'])
        if r['scenario']=='base':base=pred.copy()
    for mode,count in [('bootstrap',199),('digitization',99)]:
        take=[i for i,r in enumerate(data) if (r['closure'],r['mode'])==(k,mode)]
        assert [int(data[i]['replicate']) for i in take]==list(range(count))
        for r in rows('parameter_intervals.csv'):
            if (r['closure'],r['mode'])!=(k,mode):continue
            close([r['lower'],r['median'],r['upper']],np.quantile([float(data[i][r['parameter']]) for i in take],[.025,.5,.975]))
        band=[r for r in rows('response_bands.csv') if (r['closure'],r['mode'])==(k,mode)]
        assert [r['id'] for r in band]==[r['point_id'] for r in ref]
        close([r['mean_lo'] for r in band],np.quantile(fit[take],.025,axis=0).ravel())
        close([r['mean_hi'] for r in band],np.quantile(fit[take],.975,axis=0).ravel())
        if mode=='bootstrap':
            joint=next(r for r in rows('joint_uncertainty.csv') if r['closure']==k)
            gain=[float(data[i]['initial_SSE'])-float(data[i]['refit_SSE']) for i in take]
            close(np.sum((base[:9]-Y[:9])**2)+np.quantile(gain,.95),joint['local_joint_SSE_limit'])
            close([r['prediction_lo'] for r in band],np.quantile(piv[take],.025,axis=0).ravel())
            close([r['prediction_hi'] for r in band],np.quantile(piv[take],.975,axis=0).ravel())
            close(np.quantile(abs(piv[take].reshape(count,-1)-base).max(axis=1),.95),joint['max_error_p95'])
print('Verified 18 omitted-response fits, 18 full-data scenario fits, 596 refits and all parameter and pointwise prediction quantiles.')

# Version 1.2.0 multistart, validation and simplex checks
entries = rows('fit_search.csv')
assert len({r['seed_number'] for r in entries if r['case']=='base'}) == 23
scenarios = [r for r in rows('assumptions.csv') if r['closure']=='multistage']
for r in scenarios:
    trials = [t for t in entries if t['case']==r['scenario']]
    assert len({t['seed_number'] for t in trials})==(23 if r['scenario']=='base' else 17)
    assert 9*float(r['train_rmse'])**2 <= min(float(v['end_sse']) for v in trials)+1e-12
folds = rows('fold_check.csv')
assert len(folds)==9 and all(float(r['gain'])>0 for r in folds)
omitted = [r for r in rows('loo.csv') if r['closure']=='multistage']
pred = np.array([float(t['prediction']) for t in rows('assumption_predictions.csv') if t['scenario']=='base' and t['closure']=='multistage'][:9])
for i,(r,t) in enumerate(zip(folds,omitted),1):
    assert i==int(r['fold'])==int(t['index_omitted'])
    close(r['full_parameter_SSE'],np.sum(np.delete((pred-Y[:9])**2,i-1)))
    close(r['refitted_SSE'],8*float(t['train_rmse'])**2)
    close(r['gain'],float(r['full_parameter_SSE'])-float(r['refitted_SSE']))
    starts=[h for h in entries+rows('extra_starts.csv') if h['case']=='omit_'+str(i)]
    assert float(r['refitted_SSE']) <= min(float(s['end_sse']) for s in starts)+1e-12
    # Drop seed 1 (the full fit) and every continuation of that seed.
    # Seed 2 is the previous eight-response estimate for this particular fold.
    keep=[s for s in rows('fit_search.csv') if s['case']=='omit_'+str(i) and int(s['seed_number'])!=1]
    keep.extend(s for s in rows('extra_starts.csv') if s['case']=='omit_'+str(i))
    independent=[float(s['end_sse']) for s in keep]
    if i==3:
        for j,d in enumerate(rows('omission_3_simplex.csv')):
            if j>=2 or any(np.allclose([float(s[k]) for k in ('alpha','chi','B1_over_c0')],
                                    [float(d[k]) for k in ('seed_alpha','seed_chi','seed_ratio')],
                                    rtol=1e-12,atol=1e-14) for s in keep):
                independent.append(float(d['SSE']))
    # The independent best training score matches the selected one to solver tolerance.
    assert abs(min(independent)-float(r['refitted_SSE']))<=1e-12
aud = rows('simplex_audit.csv')
assert len(aud)==298
for a,z in zip(aud,data[::2]):
    assert a['mode']==z['mode'] and a['replicate']==z['replicate']
    assert a['simplex_stop']=='True'
    close(a['after'],z['refit_SSE'])
    assert float(a['after']) <= min(float(a['before']),float(z['initial_SSE']))+1e-12
mesh = rows('independent_mesh_audit.csv')
assert len(mesh)==8 and max(float(r['max_disagreement']) for r in mesh)<1e-11
for n in ('80','160','320','640'):
    q = {r['version']:float(r['calibration']) for r in mesh if r['cells']==n}
    assert q['1.2.0']<q['1.1.0']
print('Verified 23 calibration starts, 8 alternatives, 9 training-error inequalities, 298 simplex checks and 4 original-solver comparisons.')
