import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'analysis/numerics'))
from solver import Params,source_advance
import numpy as np
p=Params()
T,C=np.asarray(p.B2)[:,None],np.asarray(p.cap)[:,None]
a,b=np.ones((2,1)),np.ones((2,1))
t=p.m0*np.log(2.)
B=C*np.array([.999,1.])
v,*_=source_advance(B,np.zeros_like(B),a,b,t,p)
print('C test at tau',t,'B',v,'B/C',v/C,'deviation',abs(v/C-np.array([.4995,1.])).max())
assert np.allclose(v/C,[.4995,1],rtol=0,atol=1e-14)
F=np.array([[.002],[.0005]])
B=T*np.array([.999,1.,1.001])
v,*_=source_advance(B,F+np.zeros_like(B),a,b,10.,p)
print('left trace',F-T,'right trace',F*C/T-T,'states',v)
theory=np.column_stack([F,F,np.sqrt(F*C)])
print('max diff from predicted plateaus',abs(v-theory).max())
assert np.allclose(v,theory,rtol=0,atol=1e-14)
