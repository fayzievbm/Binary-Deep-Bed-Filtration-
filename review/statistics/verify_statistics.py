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
