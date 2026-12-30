"""Independent starts on training responses alone. Report the full-data fit only as an SSE check."""
from multistart import *
def main():
  with tempfile.TemporaryDirectory() as t:
    g.compile_kernel(t)
    # Neighboring points sampled from the same deterministic family as the base grid.
    hist=[];rows=list(csv.DictReader((g.OUT/'loo.csv').open()))
    for i in range(9):
        r=rows[2*i];est=fit(('omit_'+str(i+1),g.Y,{},i,[nominal(19.),nominal(20.),nominal(18.)],60))
        z,ss,pr,log,ok=est;hist.extend(log)
        print(i+1,ss-8*float(r['train_rmse'])**2,pr[0,i]-g.Y[i],ok,flush=True)
        if ss<=8*float(r['train_rmse'])**2+1e-13:
            r.update(g.reported(z));r.update(train_rmse=np.sqrt(ss/8),omitted_prediction=pr[0,i],omitted_error=pr[0,i]-g.Y[i],success=ok)
    g.csvout('extra_starts.csv',hist);g.csvout('loo.csv',rows)
    import finish_loo
    finish_loo.fit()
if __name__=='__main__':main()
