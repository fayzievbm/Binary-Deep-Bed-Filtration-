"""Deterministic Alem stress cases for fixed fits with common horizontal shifts."""
from study import *
dx=np.array([float(r["digitization_x_bound_PV"]) for r in adata])
dy=np.array([float(r["digitization_value_bound"]) for r in adata])
def run():
    out=[]
    for n in [240,480]:
        for eps in [.3,.5,.7]:
            for shift in [-1,0,1]:
                for base in [ap,al]:
                    model=replace(base,eps=eps)
                    result=vs.simulate(model,sample=ax+shift*dx,n=n,cin=ain)
                    err=np.abs(result["c_normalized"][:,0]-obs["Alem"])
                    lo=np.sqrt(np.mean(np.maximum(0,err-dy)**2))
                    hi=np.sqrt(np.mean((err+dy)**2))
                    out.append(dict(closure=base.kinetics,n=n,epsilon=eps,
                        common_shift_PV=shift*dx[0],vertical_bound=dy[0],
                        min_RMSE=lo,nominal_vertical_RMSE=np.sqrt(np.mean(err**2)),
                        max_RMSE=hi,max_balance_residual=max(result["max_balance_error"])))
    save("Alem_reading_bounds",out)
    for closure in ["multistage","linear"]:
        sub=[i for i in out if i["closure"]==closure]
        print(closure,min(r["min_RMSE"] for r in sub),max(r["max_RMSE"] for r in sub),flush=True)
if __name__=="__main__":run()
