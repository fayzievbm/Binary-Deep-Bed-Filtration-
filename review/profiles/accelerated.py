"""Constant-flux speedup for repeated conditional refits, benchmarked against validation_solver."""
import ctypes
from study import *
import subprocess
from study import _tmp
lib=Path(_tmp.name)/"fixed.so"
subprocess.run(["g++","-O3","-ffp-contract=off","-std=c++17","-fPIC","-shared",str(R/"static.cpp"),"-o",str(lib)],check=True)
f=ctypes.CDLL(str(lib)).local_predict
arr=np.ctypeslib.ndpointer(dtype=np.float64,flags="C_CONTIGUOUS")
f.argtypes=[arr,ctypes.c_int,arr,ctypes.c_int,ctypes.c_int,ctypes.c_double,arr]
f.restype=ctypes.c_int

def fast(dataset,n,par,beta=ap.beta_s,linear=False,x=None):
    g=dataset=="Gitis"
    p=np.array([.44,.5,par[0],0.,0.,0.,par[1],par[2]*1e-6,.01,.02,1.,1.,1.,.8],dtype=float) if g else np.array(
        [.37,.5,par[0],0.,beta,0.,.5,ap.B1,ap.B2,par[1],1.,1.,float(not linear),.8],dtype=float)
    if x is None:x=gx if g else ax
    x=np.ascontiguousarray(x,dtype=np.float64)
    out=np.empty_like(x)
    code=f(p,n,x,x.size,int(g),1e-6 if g else ain,out)
    if code<0:raise ValueError(f"invalid simulation status {code}")
    return out

if __name__=="__main__":
    for dataset,gs in grids.items():
        for n in gs:
            t=time.perf_counter()
            pred=fast(dataset,n,parameters[dataset])
            print(dataset,n,time.perf_counter()-t,np.sum((pred-obs[dataset])**2))
