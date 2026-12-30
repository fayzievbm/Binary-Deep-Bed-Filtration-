"""Verify distributed revision files and basic numerical consistency, without recompiling."""
import csv,json,hashlib
from pathlib import Path
root=Path(__file__).resolve().parent
def rows(f):return list(csv.DictReader((root/f).open()))
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
manifest=json.loads((root/'SHA256SUMS.json').read_text())
bad=[f for f,digest in manifest.items() if not (root/f).is_file() or sha(root/f)!=digest]
if bad:raise RuntimeError('Missing or altered files: '+str(bad))
for filename,count in [('plot_inputs.json',40),('controls_inputs.json',24)]:
 inputs=json.loads((root/'figures'/filename).read_text())
 assert len(inputs)==count
 for f,v in inputs.items():
  assert sha(root.parent/f)==v,f
b=[float(x['beta']) for x in rows('profiles/Alem_multistage_refits.csv') if x['phase']=='bootstrap']
assert len(b)==199 and b.count(1e-7)==93 and b.count(.006)==3 and max(b)<.015
runs=rows('convergence/runs.csv')
assert len(runs)==216 and sum(int(r['steps']) for r in runs)==31675156
assert max(float(r['mass']) for r in runs)<3.18e-12
assert min(float(r['minsat']) for r in runs)>=0
assert all((root/'convergence/runs'/(r['case']+'_n'+r['n']+'_dt'+r['cap_micro']+'.npz')).is_file() for r in runs)
for v in ('pressure','flux'):
 def block(law):
  return {(r['n'],r['cap_micro']):r for r in runs if r['case']=='control_'+v+'_'+law}
 m=block('multistage');l=block('capped_linear')
 assert len(m)==16 and set(m)==set(l)
 for k in m:
  assert float(m[k]['good95'])<float(l[k]['good95'])
  if v=='pressure':assert float(m[k]['good80'])>float(l[k]['good80'])
  assert (float(m[k]['good90'])>float(l[k]['good90']))==(v=='flux')
  assert all(float(m[k][x])>float(l[k][x]) for x in ('X80','X90','X95'))
for r in rows('profiles/Alem_grid_regions.csv'):
 law=r['closure'];a=rows('profiles/Alem_'+law+'_joint_region.csv')
 assert len(a)==int(r['accepted'])
 assert all(float(x['original_SSE'])<=float(r['conditional_SSE_limit']) for x in a)
 assert len(rows('profiles/Alem_'+law+'_refits.csv'))==298
assert len(rows('statistics/results/loo.csv'))==18
assert len(rows('statistics/results/refit_draws.csv'))==596
charge=json.loads((root/'charging/summary.json').read_text())
assert charge['n']==320
a=charge['t_003_deposits_by_chi1']
assert 0<a['0.179363']<a['0.25']<a['0.5']<a['1.0']
assert max(abs(x-y) for x,y in zip(charge['retained_final'],[.02,.004]))<1e-11
assert len(rows('statistics/results/simplex_audit.csv'))==298
print('Verified',len(manifest),'revision checksums, 40 + 24 plot inputs, 216 histories, threshold comparisons and refit counts.')
