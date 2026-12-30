"""Denser search for the two largest Gitis threshold ratios.

This additional screen covers the faster attachment rates encountered in
the first pass. Include the refined 160-cell candidate in the 320-cell
screen, ensuring the new score cannot exceed that frozen score.
"""
from study import R,load,save,calc,obs,np
from scipy.optimize import minimize
from shallow import predict
import sys

def check(n):
    assert n in (160,320)
    rows=load(R/f'Gitis_intermediate_{n}.csv')
    assert len(rows)==7
    y=obs['Gitis']
    report=[]
    for i in (5,6):
        row=rows[i]
        h=float(row['B1_over_c0' if n==160 else 'value'])
        if i==5:
            A=np.arange(35.,75.1,2.5)
            Q=np.arange(3.25,3.751,.05)
        else:
            A=np.arange(55.,100.1,2.5)
            Q=np.arange(3.70,4.751,.05)
        calls=[]
        def objective(z):
            a,q=np.exp(z)
            if not (.1-1e-12<=a<=100+1e-10 and .01<=q/a<=1): return 10.
            p=[a,q/a,h]
            err=predict(n,p)-y
            ss=err@err
            calls.append((ss,p))
            return ss
        for a in A:
            for q in Q:objective(np.log([a,q]))
        if n==320:
            fresh=load(R/'Gitis_B1_profile.csv')[i]
            af=float(fresh['alpha_s'])
            cf=float(fresh['chi'])
            assert h==float(fresh['B1_over_c0'])
            frozen=objective(np.log([af,af*cf]))
            row['archived_RMSE']=float(fresh['RMSE'])
            row['unrefitted_fine_RMSE']=np.sqrt(frozen/len(y))
        s0,p0=min(calls,key=lambda pair:pair[0])
        x=np.log([p0[0],p0[0]*p0[1]])
        simplex=np.vstack([x,x+[.024 if p0[0]<96 else -.024,0.],x+[0.,.004]])
        fit=minimize(objective,x,method='Nelder-Mead',
                     bounds=[(np.log(.1),np.log(100.)),(np.log(.001),np.log(100.))],
                     options=dict(xatol=1e-6,fatol=1e-12,maxiter=250,initial_simplex=simplex))
        _,p=min(calls,key=lambda pair:pair[0])
        prediction,run=calc('Gitis',n,p,full=True)
        d=max(abs(prediction-predict(n,p)))
        assert d<1.e-9
        err=prediction-y
        ss=err@err
        report.append(dict(n=n,fixed=h,grid_size=len(A)*len(Q),seed_alpha=p0[0],
                       seed_q=p0[0]*p0[1],seed_SSE=s0,alpha=p[0],chi=p[1],
                       SSE=ss,ncalls=len(calls),success=fit.success,fast_vs_original_max_error=d))
        print(n,i,report[-1],flush=True)
        row['trial_count']=int(row['trial_count'])+len(calls)
        row['optimizer_starts']=int(row['optimizer_starts'])+1
        if ss<float(row['SSE']):
            row.update(SSE=ss,chi=p[1],optimizer_success=fit.success,
                       fast_vs_original_max_error=d,selected_start='extended_grid')
            if n==160:
                row.update(alpha_s=p[0],RMSE=np.sqrt(ss/len(y)),maximum_B=run['B_profile'].max(),
                           maximum_balance_error=max(run['max_balance_error']),
                           cap_events=int(run['cap_events'][-1]),hold_events=int(run['hold_events'][-1]))
            else:
                row.update(alpha=p[0],refined_RMSE=np.sqrt(ss/len(y)),optimizer_termination=fit.message)
        if n==320:
            assert float(row['SSE'])<=frozen+1.e-12
            row['delta_vs_archived']=float(row['refined_RMSE'])-float(row['archived_RMSE'])
        save(f'Gitis_high_{n}',report)
    save('Gitis_B1_profile' if n==160 else 'Gitis_refitted_profiles',rows)
if __name__=='__main__':check(int(sys.argv[1]))
