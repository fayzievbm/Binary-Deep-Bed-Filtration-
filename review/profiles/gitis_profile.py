"""Recalculate the seven-point Gitis profile on two grids using multiple starts.

All fits use the nine calibration symbols only. The accelerated evaluator
is used for screening. Each retained fit is replayed with the original kernel.
Run from any directory using Python 3 and the dependencies in requirements.txt.
"""
from study import R,load,save,calc,obs,gpar,np,gx,vs
from shallow import predict
from scipy.optimize import least_squares
import sys
y=obs['Gitis']
factors=(.5,.7,.85,1.,1.2,1.5,2.)
def recalc(n):
    assert n in (160,320)
    seeds=load(R/'Gitis_B1_profile_precheck.csv') if n==320 else None
    rows=[];log=[]
    for i,factor in enumerate(factors):
        threshold=gpar[2]*factor
        initial=[gpar[:2],(8.,.45),(12.,3.4/12.),(16.,3.4/16.),(22.,3.4/22.),(30.,3.4/30.)]
        if n==320:
            seed=seeds[i]
            assert float(seed['B1_over_c0'])==threshold
            initial.insert(0,(float(seed['alpha_s']),float(seed['chi'])))
        trials=[]
        def loss(z):
            p=[*np.exp(z),threshold]
            res=predict(n,p)-y
            trials.append((float(res@res),p))
            return res
        markers=[]
        for j,point in enumerate(initial):
            begin=len(trials)
            fit=least_squares(loss,np.log(point),bounds=(np.log([.1,.01]),np.log([100.,1.])),
                max_nfev=80, ftol=1e-10,xtol=1e-9,gtol=1e-10)
            sse,p=min(trials[begin:],key=lambda t:t[0])
            log.append(dict(n=n,factor=factor,B1_over_c0=threshold,start=j+1,
                alpha0=point[0],chi0=point[1],alpha_s=p[0],chi=p[1],SSE=sse,
                nfev=fit.nfev,calls=len(trials)-begin,success=fit.success,status=fit.status))
            markers.append((sse,p,j+1,fit))
        sse,p,j,best=min(markers,key=lambda t:t[0])
        prediction,h=calc('Gitis',n,p,full=True)
        diff=max(abs(prediction-predict(n,p)))
        assert diff<1e-9,diff
        err=prediction-y
        row=dict(B1_over_c0_factor=factor,B1_over_c0=threshold,alpha_s=p[0],chi=p[1],
                 SSE=err@err,RMSE=np.sqrt(err@err/len(y)),maximum_B=h['B_profile'].max(),
                 maximum_balance_error=max(h['max_balance_error']),cap_events=int(h['cap_events'][-1]),
                 hold_events=int(h['hold_events'][-1]),optimizer_success=best.success,
                 optimizer_starts=len(initial),selected_start=j,trial_count=len(trials),
                 fast_vs_original_max_error=diff)
        print(n,factor,threshold,row['alpha_s'],row['chi'],row['RMSE'],j,len(trials),best.success,diff,flush=True)
        if n==320:
            base=float(seed['RMSE'])
            startSSE=trials[0][0]
            assert row['SSE']<=startSSE+1e-12
            row=dict(dataset='Gitis',profile='B1_over_c0',value=threshold,n=n,
                     archived_RMSE=base,unrefitted_fine_RMSE=np.sqrt(startSSE/len(y)),
                     refined_RMSE=row['RMSE'],delta_vs_archived=row['RMSE']-base,
                     alpha=p[0],beta=0.,chi=p[1],cap=.02,SSE=row['SSE'],trial_count=len(trials),
                     optimizer_termination=best.message,optimizer_success=best.success,
                     fast_vs_original_max_error=diff,selected_start=j,optimizer_starts=len(initial))
        rows.append(row)
        save('Gitis_start_log_'+str(n),log)
        save('Gitis_B1_profile_precheck' if n==160 else 'Gitis_refitted_profiles_precheck',rows)
    from polish import polish
    polish(n)
def inactive():
    baseline=calc('Gitis',160,gpar)
    for name,tests in [('inactive_thresholds', [('baseline',1,1,1),('B2_half',1,.5,1),
            ('B2_times_1.5',1,1.5,1),('capacity_times_0.75',1,1,.75),('capacity_double',1,1,2)]),
            ('concentration_scale',[('scale_c0',f,1,1) for f in (.1,1,10)])]:
        out=[]
        for lab,f,k,v in tests:
            cin=1e-6*f
            p=vs.Params(m0=.44,eps=.5,alpha_s=gpar[0],beta_s=0.,charging=gpar[1],
                        B1=gpar[2]*cin,B2=.01*f*k,cap=.02*f*v,mode='rate',forcing=1.)
            h=vs.simulate(p,sample=gx,sample_axis='time',cin=cin,depths=(.82/1.62,),n=160)
            val=h['c_normalized'][:,0]
            err=val-y
            out.append(dict(variation=lab,assumed_c0=cin,B1=p.B1,B2=p.B2,capacity=p.cap,
                            max_absolute_prediction_change=float(abs(val-baseline).max()),SSE=err@err,
                            RMSE=np.sqrt(err@err/len(err)),maximum_B=h['B_profile'].max(),
                            maximum_balance_error=max(h['max_balance_error']),
                            cap_events=int(h['cap_events'][-1]),hold_events=int(h['hold_events'][-1])))
        save('Gitis_'+name,out)
def transfer():
    from study import V
    rows=load(V/'gitis/figure7_experimental_points.csv')
    depths=np.array([.82,1.02,1.62])
    times,idx=np.unique([float(r['time_h']) for r in rows],return_inverse=True)
    p=vs.Params(m0=.44,eps=.5,alpha_s=gpar[0],beta_s=0.,charging=gpar[1],
                B1=gpar[2]*1e-6,B2=.01,cap=.02,mode='rate',forcing=1.)
    h=vs.simulate(p,sample=10./1.62*(times+.1),sample_axis='time',cin=1e-6,depths=depths/1.62,n=160)
    out=[]
    for i,r in enumerate(rows):
        j=int(np.argmin(abs(depths-float(r['depth_m']))))
        assert abs(depths[j]-float(r['depth_m']))<1e-5
        pred=h['c_normalized'][idx[i],j]
        out.append(dict(point=r['point_id'],depth_m=depths[j],time_h=times[idx[i]],
                        observed=r['concentration_ratio'],prediction=pred,
                        error=pred-float(r['concentration_ratio'])))
    save('Gitis_figure7_transfer',out)
    for dep in depths:
        err=[r['error'] for r in out if r['depth_m']==dep]
        print('Cross-run diagnostic',dep,len(err),np.sqrt(np.mean(np.square(err))),flush=True)
if __name__=='__main__':
    if len(sys.argv)==1 or '160' in sys.argv:
        transfer()
        inactive()
        recalc(160)
    if len(sys.argv)==1 or '320' in sys.argv:
        recalc(320)
