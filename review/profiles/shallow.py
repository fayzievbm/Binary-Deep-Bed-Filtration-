"""Fast shallow Gitis evaluator used to screen candidate parameters."""
import ctypes,subprocess
from study import _tmp,R,Path,np,gx
lib=Path(_tmp.name)/'shallow.so'
subprocess.run(['g++','-O3','-ffp-contract=off','-std=c++17','-march=native',
                '-fopenmp-simd','-fPIC','-shared',str(R/'shallow.cpp'),'-o',str(lib)],check=True)
K=ctypes.CDLL(str(lib)).shallow
arr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
K.argtypes=[ctypes.c_int]*2+[arr]+[ctypes.c_double]*4+[arr]
K.restype=ctypes.c_int
def predict(n,par,cfl=.8):
    out=np.empty_like(gx)
    if K(n,len(gx),gx,*par,cfl,out):
        raise ArithmeticError('outside Gitis inactive-aging regime')
    return out
