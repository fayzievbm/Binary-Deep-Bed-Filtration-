// Fixed-parameter variant of analysis/numerics/solver.py for the binary
// refinement studies. Both dimensionless static rates are one, dynamic parts
// vanish. Transport, local event integration and boundary control are retained.
#include <vector>
#include <algorithm>
#include <cmath>
#include <array>
#include <limits>
using std::array;
using std::vector;
using std::min;
using std::max;
constexpr double m=.35, chi=.5;
constexpr double lo[]={.001,.0002},T[]={.004,.001},C[]={.02,.004};
struct Cell {double a[2]{},b[2]{},c[2]{},phi=1;};
static inline double exchange(int law,int i,double b,double c,double dt,double f){
    // 0 original, 1 capped linear, 2 charging then linear, 3 multistage
    if(law!=0 && b>=C[i]) return b;
    if(law<=1){
        double bn=c+(b-c)*f;
        return law==1 ? min(bn,C[i]):bn;
    }
    const double mid=law==2?C[i]:T[i];
    if(b<lo[i]){
        double v=chi*c/m;
        if(v<=0 || (lo[i]-b)/v>dt) return b+v*dt;
        dt-=(lo[i]-b)/v;b=lo[i];f=std::exp(-dt/m);
    }
    if(b==lo[i] && c<=lo[i])return b;
    // Only one transition between reversible and aging is possible
    // for a frozen c on this interval.
    if(b<mid || (b==mid && c<=mid)){
        double r=c+(b-c)*f;
        if(r<mid || !(c>mid))return max(lo[i],r);
        if(law==2)return C[i];
        dt+=m*std::log((mid-c)/(b-c));
        b=mid;f=std::exp(-max(0.,dt)/m);
    }
    const double e=C[i]*c;
    double r2=e+(b*b-e)*(f*f);
    if(r2>=mid*mid || e>=mid*mid)return min(C[i],std::sqrt(max(0.,r2)));
    dt+=.5*m*std::log((mid*mid-e)/(b*b-e));
    return max(lo[i], c+(mid-c)*std::exp(-max(0.,dt)/m));
}
extern "C" int simulate(int n,int task,int flux,int law,int hist,double dtmax,
                       const double* schedule,int rows,double* result,double* final,double* good){
    // task 0 t*=.8, 1 PV14, 2 histories through t*=10
    vector<Cell> cells(n);
    double t=0,pv=0,work=0,err=0,minsat=0,mp=1,maxdt=0,dtmin=1,mind=1;
    double bin[101]={},in[2]={},out[2]={};
    int jr=0,steps=0;
    while(jr<rows){
        double R=0,phimin=1,tot[2]={},ret[2]={};
        for(auto& y:cells){
            const double D=y.b[0]/.5+y.b[1]/.7;
            y.phi=1-D;
            if(!(y.phi>0))return -1;
            double k=1-std::sqrt(max(0.,D));
            phimin=min(phimin,y.phi);
            for(int i=0;i<2;i++){
                y.c[i]=y.a[i]/y.phi;
                tot[i]+=y.a[i]+y.b[i];ret[i]+=y.b[i];
                minsat=min(minsat,min(y.a[i],y.b[i]));
            }
            minsat=min(minsat,y.phi-y.a[0]-y.a[1]);
            R+=(1+2.5*(y.c[0]+y.c[1]))/(k*k*k);
        }
        if(!std::isfinite(R)||minsat < -1e-12)return -2;
        mp=min(mp,phimin);
        for(int i=0;i<2;i++)err=max(err,std::abs(tot[i]/n-in[i]+out[i]));
        R/=n;
        double u=flux?10.:10./R,dp=flux?10*R:10.;
        double dist=schedule[jr]-(task==1?pv:t);
        if(dist<=1e-12){
            double row[]={t,pv,cells.back().c[0],cells.back().c[1],u,dp,ret[0]/n,ret[1]/n,tot[0]/n,tot[1]/n,
                          work,err,minsat,mp,double(steps),maxdt,dtmin,in[0],in[1],out[0],out[1]};
            std::copy(row,row+21,result+21*jr);
            jr++;continue;
        }
        double dt=min({.8*m*phimin/(n*u),.8*m*phimin/(law==3?5.:1.),dtmax,task==1?dist*m/u:dist});
        if(!(dt>0)||++steps>4000000)return -3;
        maxdt=max(dt,maxdt);dtmin=min(dt,dtmin);
        double feed[]={.05,.01};
        if(task==2){
            feed[0]=(t<2.-1e-12 && (hist&1))?.006:.002;
            feed[1]=(t<2.-1e-12 && (hist&2))?.0015:.0005;
        }
        const double dv=dt*u/m;
        if(task==1){
            const double ratio=max(cells.back().c[0]/feed[0],cells.back().c[1]/feed[1]);
            const int j=max(0,int(std::ceil((ratio-.5-1e-14)*200)));
            if(j<=100)bin[j]+=max(0.,pv+dv-max(pv,1.));
        }
        for(int i=0;i<2;i++){in[i]+=dv*feed[i];out[i]+=dv*cells.back().c[i];}
        const double f=std::exp(-dt/m);
        for(auto &y:cells){
            for(int i=0;i<2;i++){
                const double atr=y.a[i]-dt*(u*y.c[i]-u*feed[i])/(m*(1./n));
                feed[i]=y.c[i];
                const double nb=exchange(law,i,y.b[i],atr/y.phi,dt,f);
                y.a[i]=atr-(nb-y.b[i]);y.b[i]=nb;
            }
        }
        t+=dt;pv+=dv;work+=dt*dp*u;
    }
    for(int j=0;j<n;j++)for(int i=0;i<2;i++){
        final[i*n+j]=cells[j].a[i]; final[(2+i)*n+j]=cells[j].b[i];
    }
    double acc=0;for(int j=0;j<=100;j++){acc+=bin[j];good[j]=acc;}
    return 0;
}
