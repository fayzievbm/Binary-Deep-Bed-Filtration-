"""Independent scalar solver replay on four meshes at both Gitis parameter vectors."""
from pathlib import Path
import gitis_uncertainty as g
import numpy as np, tempfile,importlib.util,sys,shutil,csv
def main():
 with tempfile.TemporaryDirectory() as t:
  for name in ['validation_kernel.cpp','validation_solver.py']:
   shutil.copyfile(g.VAL/name,Path(t)/name)
  spec=importlib.util.spec_from_file_location('original_gitis',Path(t)/'validation_solver.py')
  k=importlib.util.module_from_spec(spec);sys.modules[spec.name]=k;spec.loader.exec_module(k)
  g.compile_kernel(t);results=[]
  for n in (80,160,320,640):
   for label,folder in [('1.1.0',g.HERE.parent/'v110_statistics_input'),('1.2.0',g.OUT)]:
    r=next(csv.DictReader((folder/'assumptions.csv').open()))
    a,ch,b=[float(r[q]) for q in ('alpha','chi','B1_over_c0')]
    model=k.Params(m0=.44,eps=.5,alpha_s=a,beta_s=0.,B1=b*1e-6,charging=ch,B2=.01,cap=.02,mode='rate',forcing=1.,kinetics='multistage')
    ref=k.simulate(model,sample=10./1.62*(g.X+.1),sample_axis='time',cin=1e-6,depths=np.array([.82,1.02,1.62])/1.62,n=n)['c_normalized'].T
    fast=g.predict(np.log([a,ch,b]),n=n)
    err=float(abs(ref-fast).max());assert err <1e-10
    results.append(dict(version=label,cells=n,alpha=a,chi=ch,B1_over_c0=b,calibration=g.rmse(ref[0]-g.Y),spatial=g.rmse(ref[1:]-g.y[1:]),max_disagreement=err))
   assert results[-1]['calibration']<results[-2]['calibration']
  g.csvout('independent_mesh_audit.csv',results)
if __name__=='__main__':main()
