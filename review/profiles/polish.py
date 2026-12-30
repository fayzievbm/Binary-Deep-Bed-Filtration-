"""Independent grid screen and bounded derivative-free cross-check for Gitis.

The charging source depends on q = alpha * chi. Sample this product
directly, then reoptimize from the best grid pair and the current
profile minimum. Each selected profile is reevaluated with the full solver.
"""
from study import R,save,load,calc,obs,gpar,np
from shallow import predict
from scipy.optimize import minimize
import sys
y=obs['Gitis']
def polish(n,base=None):
    assert n in (160,320)
    if base is None:
        base=load(R/('Gitis_B1_profile_precheck.csv' if n==160 else 'Gitis_refitted_profiles_precheck.csv'))
        assert len(base)==7
    refined=load(R/'Gitis_intermediate_160.csv') if n==320 else None
    log=[];result=[]
    for i,row in enumerate(base):
        row=dict(row)
        h=float(row['B1_over_c0' if n==160 else 'value'])
        a0=float(row['alpha_s' if n==160 else 'alpha'])
        q0=float(row['chi'])*a0
        calls=[]
        def objective(z):
            a,q=np.exp(z)
            if not (.1-1e-12<=a<=100+1e-10 and .01<=q/a<=1):return 10.
            p=[a,q/a,h]
            err=predict(n,p)-y
            val=err@err
            calls.append((val,p))
            return val
        def search(a,q,phase):
            j=len(calls)
            x=np.log([a,q])
            # A nondegenerate simplex in (ln a, ln q), without a diagonal
            # displacement that could immediately leave a thin valley.
            simplex=np.vstack([x,x+[.024 if a<96 else -.024,0.],x+[0.,.004]])
            fit=minimize(objective,x,method='Nelder-Mead',
                      bounds=[(np.log(.1),np.log(100.)),(np.log(.001),np.log(100.))],
                      options=dict(xatol=1e-6,fatol=1e-12,maxiter=250,initial_simplex=simplex))
            v,p=min(calls[j:],key=lambda t:t[0])
            log.append(dict(n=n,fixed=h,phase=phase,seed_alpha=a,seed_q=q,
                       alpha=p[0],chi=p[1],SSE=v,ncalls=len(calls)-j,success=fit.success))
            return v,p,fit
        sets=[search(a0,q0,'profile')]
        if n==160:
            j=len(calls)
            for a in (6,8,10,12,15,18,21,25,30,36,45,55,70,80,95,100):
                for q in (2.8,3.,3.2,3.4,3.5,3.6,3.8,4.,4.2):
                    objective(np.log([a,q]))
            v,p=min(calls[j:],key=lambda t:t[0])
            sets.append(search(p[0],p[0]*p[1],'grid'))
        else:
            ar=float(refined[i]['alpha_s'])
            qr=ar*float(refined[i]['chi'])
            sets.append(search(ar,qr,'refined_160'))
        v,p,best=min(sets,key=lambda t:t[0])
        assert v<=float(row['SSE'])+1e-12
        prediction,run=calc('Gitis',n,p,full=True)
        d=max(abs(prediction-predict(n,p)))
        assert d<1e-9
        err=prediction-y;ss=err@err
        row.update(SSE=ss,chi=p[1],trial_count=int(row['trial_count'])+len(calls),
                   optimizer_success=best.success,fast_vs_original_max_error=d)
        row['selected_start']='profile' if best is sets[0][2] else ('grid' if n==160 else 'refined_160')
        row['optimizer_starts']=int(row['optimizer_starts'])+2
        if n==160:
            row.update(alpha_s=p[0],RMSE=np.sqrt(ss/len(y)),maximum_B=run['B_profile'].max(),
                       maximum_balance_error=max(run['max_balance_error']),
                       cap_events=int(run['cap_events'][-1]),hold_events=int(run['hold_events'][-1]))
        else:
            coarse=float(refined[i]['RMSE'])
            new=np.sqrt(ss/len(y))
            pred=predict(n,[ar,qr/ar,h])
            frozen=np.sqrt(np.mean((pred-y)**2))
            assert new<=frozen+1e-9
            row.update(alpha=p[0],archived_RMSE=coarse,unrefitted_fine_RMSE=frozen,refined_RMSE=new,
                       delta_vs_archived=new-coarse,optimizer_termination=best.message)
        result.append(row)
        save('Gitis_polish_'+str(n),log)
        print(n,h,p[0],p[1],np.sqrt(ss/len(y)),row['selected_start'],best.success,len(calls),flush=True)
    assert len(result)==7
    save(f'Gitis_intermediate_{n}',result)
    from high import check
    check(n)
if __name__=='__main__':
    polish(int(sys.argv[1]))
