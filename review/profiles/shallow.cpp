// Gitis constant-flux shallow observation at 0.82 m, beta = 0.
// Upwind stencil truncated after the right interpolation cell.
// The full unmodified solver independently checks each selected candidate.
#include <cmath>
#include <algorithm>
#include <vector>
extern "C" int shallow(int n,int ns,const double *times,double alpha,double chi,
                       double ratio,double cfl,double *out){
    const double c0=1e-6,m=.44,w=2.,dx=1./n,lo=ratio*c0,hi=.01;
    const double xi=.82/1.62*n-.5;
    const int i0=int(xi),length=i0+2;
    std::vector<double> aa(length),bb(length),ff(length+1);
    double *__restrict a=aa.data(), *__restrict b=bb.data(), *__restrict c=ff.data()+1;
    c[-1]=c0;
    double t=0.,phiMin=1.;
    for(int j=0;j<ns;j++){
        while(t<times[j]-1e-12*std::max(1.,times[j])){
            double dt=std::min(times[j]-t,std::min(cfl*m*phiMin*dx,cfl*m*phiMin/(alpha*2.)));
            if(dt<=0.||phiMin<=0.)return -2;
            double peak=0.,least=1.;
            #pragma omp simd
            for(int i=0;i<length;i++) c[i]=a[i]/(1.-w*b[i]);
            #pragma omp simd reduction(max:peak) reduction(min:least)
            for(int i=0;i<length;i++){
                double Y=a[i]-dt*(c[i]-c[i-1])/(m*dx),old=b[i];
                double d=alpha*(Y/(1.-w*old))*dt/m;
                double charging=std::min(d,std::max(0.,lo-old)/chi);
                double next=old+chi*charging+(d-charging);
                a[i]=Y-(next-old); b[i]=next;
                peak=std::max(peak,next);least=std::min(least,a[i]);
            }
            if(peak>=hi||least< -1e-13)return -3;
            phiMin=1.-w*peak;t+=dt;
        }
        double left=a[i0]/(1.-w*b[i0]),right=a[i0+1]/(1.-w*b[i0+1]);
        out[j]=(left+(xi-i0)*(right-left))/c0;
    }
    return 0;
}
