// Fixed-flux, constant coefficients, single-species Gitis specialization.
// Same Lie split, upwind cell averages, source-event integration and CFL as validation_kernel.cpp.
// No pressure computation is needed for a prescribed flux and zero dynamic coefficients.
// Stop if the assumed inactive aging threshold is reached, without approximating that branch.
#include <cmath>
#include <algorithm>
#include <vector>
extern "C" int predict(int n,int ns,const double* times,double c0,double eps,
     double alpha,double beta,double chi,double ratio,int staged,double *out){
 const double m=.44,dx=1./n,w=1./(1-eps),lo=ratio*c0,hi=10000.*c0;
 const bool short_run=(staged==2);
 const int limit=short_run? std::min(n,(int)(n*.82/1.62-.5)+2):n;
 const double boost=staged?2.:1.;
 if (staged && (beta!=0 || chi<=0 || ratio<=0 || ratio>=10000)) return -1;
 std::vector<double> aa(n),bb(n),ff(n+1);
 double * __restrict a=aa.data(), * __restrict B=bb.data(), * __restrict c=ff.data()+1;
 c[-1]=c0;
 double t=0.,phiMin=1.;
 for (int j=0;j<ns;j++){
   while(t<times[j]-1e-12*std::max(1.,times[j])){
    double dt=std::min(times[j]-t,std::min(.8*m*phiMin*dx,.8*m*phiMin/(alpha*boost+1.e-300)));
    if(dt<=0 || phiMin<=0.) return -2;
    double peak=0.,least=1.,maxocc=0.;
    for (int i=0;i<limit;i++) c[i]=a[i]/(1.-w*B[i]);
    const double e=std::exp(-beta*dt/m);
    const double us=beta>0 ? -std::expm1(-beta*dt/m)*alpha/beta : alpha*dt/m;
    if(staged){
      #pragma omp simd reduction(max:peak,maxocc) reduction(min:least)
      for (int i=0;i<limit;i++){
        double Y=a[i]-dt*(c[i]-c[i-1])/(m*dx),old=B[i];
        double d=alpha*(Y/(1.-w*old))*dt/m;
        // First charging dose = min(d,(lo-old)/chi), any remainder attaches at full rate.
        double charging=std::min(d,std::max(0.,lo-old)/chi);
        double next=old+chi*charging+(d-charging);
        a[i]=Y-(next-old); B[i]=next;
        peak=std::max(peak,next);least=std::min(least,a[i]);maxocc=std::max(maxocc,w*next+a[i]);
      }
    }else{
      #pragma omp simd reduction(max:peak,maxocc) reduction(min:least)
      for (int i=0;i<limit;i++){
        double Y=a[i]-dt*(c[i]-c[i-1])/(m*dx),old=B[i];
        double next=old*e+us*(Y/(1.-w*old));
        a[i]=Y-(next-old); B[i]=next;
        peak=std::max(peak,next);least=std::min(least,a[i]);maxocc=std::max(maxocc,w*next+a[i]);
      }
    }
    if(staged && peak>=hi) return -3;
    if(least<-1.e-13 || maxocc>1.+1.e-12) return -4;
    phiMin=1.-w*peak;
    t += dt;
   }
   for(int z=0;z<(short_run?1:3);z++){
    const double s=n*(z==0?.82/1.62:(z==1?1.02/1.62:1.))-.5;
    const int i=std::min(n-1,int(s)),k=std::min(n-1,i+1);
    const double left=a[i]/(1.-w*B[i]),right=a[k]/(1.-w*B[k]);
    out[z*ns+j]=(left+(s-i)*(right-left))/c0;
   }
 }
 return 0;
}
