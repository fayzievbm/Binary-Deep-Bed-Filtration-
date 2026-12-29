"""Compile and run the refinement matrix. Uses one core per worker."""
from pathlib import Path
import numpy as np
import time,os,ctypes as ct, subprocess, concurrent.futures as cf, argparse
base=Path(__file__).resolve().parent
out=base/'runs'
fields='time pv cout1 cout2 flux dp B1 B2 I1 I2 work balance minsat minphi steps maxdt mindt input1 input2 output1 output2'.split()
modes=['pressure','flux'];laws=['linear','capped_linear','charging_linear','multistage'];hist=['LL','HL','LH','HH']
def jobs():
 for task in (0,1,2):
  for mode in ([0,1] if task!=2 else [0]):
   for law in [[0,3],[0,1,2,3],[3]][task]:
    for pre in (range(4) if task==2 else [0]):
     key=['baseline','control','history'][task]+'_'+(modes[mode]+'_'+laws[law] if task!=2 else hist[pre])
     for n,cap in [(160,0),(320,0),(640,0),(1280,0),(320,64),(320,32),(320,16),(320,8),(640,16),(1280,16),(160,16)]+([(640,8),(1280,8),(2560,8),(1280,4),(1280,2)] if task==1 else []):
      yield key,task,mode,law,pre,n,cap
def run(job):
 key,task,mode,law,pre,n,cap=job
 fname=out/f'{key}_n{n}_dt{cap}.npz'
 if resume and fname.is_file():return
 t0=time.monotonic()
 end=[.8,14.,10.][task]; step=[.002,.02,.025][task]
 sch=np.arange(0.,end+step/2,step)
 if task!=1:sch=np.r_[sch,[.01,.03,.08,.15,.25,.3,.8]]
 sch=np.unique(sch.round(12))
 r=np.zeros((len(sch),len(fields)));y=np.zeros((2,2,n));g=np.zeros(101)
 code=simulate(n,task,mode,law,pre,cap*1.e-6 if cap else 1.,sch,len(sch),r,y,g)
 assert code==0 and np.isfinite(r).all() and np.isfinite(y).all(),(fname,code)
 assert abs(r[-1,int(task==1)]-end)<1e-9 and r[-1,11]<1e-8,(fname,r[-1])
 np.savez_compressed(fname,history=r,columns=fields,final=y,good=g,theta=np.linspace(.5,1.,101),scenario=key,cells=n,dt_cap_micro=cap)
 print(fname.stem,round(time.monotonic()-t0,2),'seconds',int(r[-1,14]),r[-1,11],g[90],flush=True)
if __name__=='__main__':
 parser=argparse.ArgumentParser();parser.add_argument('--workers',type=int,default=4);parser.add_argument('--resume',action='store_true')
 args=parser.parse_args();resume=args.resume;out.mkdir(exist_ok=True)
 so=base/'refine.so'
 subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fPIC','-shared',str(base/'refinement.cpp'),'-o',str(so)],check=True)
 simulate=ct.CDLL(str(so)).simulate;arr=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
 simulate.argtypes=[ct.c_int]*5+[ct.c_double,arr,ct.c_int,arr,arr,arr]
 tasks=list(jobs())
 # Short archived checks first, then longest calculations.
 tasks.sort(key=lambda v:(v[-2]!=160,-v[1],-v[-2]))
 with cf.ThreadPoolExecutor(max_workers=args.workers) as pool:list(pool.map(run,tasks))
