// Reduced-cost constant-flux evaluation of the archived scalar discretization.
// Only the 1-species, static-coefficient and u*=1 comparison is covered.
// The step schedule and source updates are unchanged. Bypass evaluation of
// permeability and pressure, which have no feedback in this special case.
#include "../../validation/validation_kernel.cpp"

extern "C" int local_predict(const double*p, int n, const double*s, int ns, int istime, double cin, double*pred){
    const double m=p[0], e=p[1], wr=1/(1-e), dx=1./n, be=p[4], rate=be/m;
    const bool linear=p[12]<.5;
    const double boost=linear?1.:std::max(1.,std::max(p[6],p[9]/p[8]));
    const double cap=p[9], al=p[2], t1=p[7],t2=p[8], chi=p[6];
    if(p[10]!=1||p[11]!=1||p[3]!=0||p[5]!=0) return -2;
    std::vector<double>a(n,0.),b(n,0.),c(n),ph(n);
    double t=0,pv=0,minphi=1.;
    for(int i=0;i<n;i++)ph[i]=1.;
    int count=0, holds=0, hits=0;
    for(int j=0;j<ns;j++){
        const double target=s[j];
        while((istime?t:pv)<target-1e-12*std::max(1.,target)){
            double dt=std::min(p[13]*m*minphi*dx,p[13]*m*minphi/(al*boost+1e-300));
            dt=std::min(dt,istime?target-t:(target-pv)*m);
            if(++count>20000000||dt<=0)return -3;
            for(int i=0;i<n;i++)c[i]=a[i]/ph[i];
            const double ef=std::exp(-rate*dt), ef2=std::exp(-2*rate*dt);
            double up=cin;
            minphi=1;
            for(int i=0;i<n;i++){
                double v=a[i]-dt*(c[i]-up)/(m*dx); up=c[i];
                double cs=v/ph[i], g=al*cs, B=b[i], y;
                double eq=be>0?g/be:0.;
                if(linear)y=be>0?eq+(B-eq)*ef:B+g*dt/m;
                else if(B>=cap)y=cap;
                else if (B>t2){
                    double q=eq*cap;
                    y=std::sqrt(std::max(0.,be>0?q+(B*B-q)*ef2:B*B+2*g*cap*dt/m));
                    if(y<=t2+1e-10||y>=cap-1e-10)y=source(B,cs,al,be,dt,p,holds,hits);
                }else if(B>t1&&B<t2){
                    y=be>0?eq+(B-eq)*ef:B+g*dt/m;
                    if(y<=t1+1e-10||y>=t2-1e-10)y=source(B,cs,al,be,dt,p,holds,hits);
                }else if(B<t1){
                    y=B+(chi*g/m)*dt;
                    if(y>=t1-1e-10)y=source(B,cs,al,be,dt,p,holds,hits);
                }else y=source(B,cs,al,be,dt,p,holds,hits);
                if(!linear&&dt<=1e-15)y=B;
                a[i]=v-(y-B); b[i]=y;
                ph[i]=1-wr*y;
                minphi=std::min(minphi,ph[i]);
                if(!std::isfinite(y)||a[i]<-1e-13||y<-1e-13||ph[i]-a[i]<-1e-12)return -4;
            }
            t+=dt; pv+=dt/m;
        }
        if(istime){
            const double z=.82/1.62, xi=z*n-.5;
            int lo=std::floor(xi);
            const double y0=a[lo]/ph[lo], y1=a[lo+1]/ph[lo+1];
            const double x0=(lo+.5)/n,x1=(lo+1.5)/n;
            pred[j]=(y0+(y1-y0)/(x1-x0)*(z-x0))/cin;
        }else pred[j]=(a[n-1]/ph[n-1])/cin;
    }
    return count;
}
