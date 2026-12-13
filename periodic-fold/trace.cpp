// Exploratory RK4 and pseudo-arclength continuation. No interval claims.
// Coordinates and scaling follow Taprooted, PR 453. q=(H,y,6400*gamma).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
using namespace std;
using Vec=array<double,3>;
using State=array<double,13>; // x,H,y, three columns and log determinant
double dot(Vec a,Vec b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
Vec cross(Vec a,Vec b){return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
template<size_t N> array<double,N> add(array<double,N> a,double k,const array<double,N>&b){
    for(size_t i=0;i<N;i++) a[i]+=k*b[i];
    return a;
}
double norm(Vec a){return sqrt(dot(a,a));}
State field(const State&u,double g){
    double x=u[0],H=u[1],y=u[2],m=1./128, E=exp(x),K=32768*exp(y),
           W=exp(g*(x-y)),d=1+m*K,fx=(H-m*E-K)/d;
    State f{fx,1-m*H-(1-m*m)*E,128*expm1(g*(x-y))};
    for(int j=3;j<12;j+=3){
        f[j]=(-m*E*u[j]+u[j+1]-K*(1+m*fx)*u[j+2])/d;
        f[j+1]=-(1-m*m)*E*u[j]-m*u[j+1];
        f[j+2]=128*W*(g*(u[j]-u[j+2])+(j==9?(x-y)/6400:0));
    }
    f[12]=-m*E/d-m-128*g*W;
    return f;
}
State rk(const State& u,double dt,double g){
    State a=field(u,g),b=field(add(u,dt/2,a),g),c=field(add(u,dt/2,b),g),d=field(add(u,dt,c),g);
    return add(u,dt/6,add(add(add(a,2,b),2,c),1,d));
}
struct Data{
    Vec F{},r{},s{};
    double T=0,lo=100,hi=-100,tr=0,det=0,disc=0,drift=0,maxabs=0,eta=0;
};
Data evaluate(Vec q,double step){
    double g=q[2]/6400;
    if(q[0]>=0||g<=0||g>.01||abs(q[1])>80)throw runtime_error("out of range");
    State u{-1,q[0],q[1],0,1,0,0,0,1};
    Data a;
    for(int n=0;n*step<50;n++){
        a.lo=min(a.lo,u[2]);a.hi=max(a.hi,u[2]);
        State v=rk(u,step,g);
        if(!isfinite(v[0]))throw runtime_error("nonfinite integration");
        if(u[0]>-1 && v[0]<=-1 && v[1]<0){
            double l=0,h=step;
            for(int k=0;k<46;k++){
                double t=(l+h)/2;
                if(rk(u,t,g)[0]>-1)l=t;else h=t;
            }
            v=rk(u,h,g);
            State f=field(v,g);
            if(!(f[0]<0))throw runtime_error("tangent section");
            a.T=(n*step+h)*128;
            a.F={v[1]-q[0],v[2]-q[1],0};
            for(int k=0;k<3;k++){
                int j=3*k+3;
                a.r[k]=v[j+1]-f[1]*v[j]/f[0];
                a.s[k]=v[j+2]-f[2]*v[j]/f[0];
            }
            a.tr=a.r[0]+a.s[1];
            a.det=a.r[0]*a.s[1]-a.s[0]*a.r[1];
            a.drift=a.det-exp(v[12]);
            a.disc=a.tr*a.tr-4*a.det;
            a.maxabs=a.disc>=0?(abs(a.tr)+sqrt(a.disc))/2:sqrt(abs(a.det));
            a.r[0]-=1;a.s[1]-=1;
            a.eta=cross(a.r,a.s)[2];
            return a;
        }
        u=v;
    }
    throw runtime_error("section not reached");
}
Data solve(Vec& q,Vec normal,double step,double tol=2e-11){
    Vec start=q;
    for(int it=0;it<13;it++){
        auto a=evaluate(q,step);
        a.F[2]=dot(normal,add(q,-1,start));
        if(norm(a.F)<tol)return a;
        double den=dot(a.r,cross(a.s,normal));
        if(abs(den)<1e-13)throw runtime_error("singular");
        Vec dx=add(add(add(Vec{},a.F[0],cross(a.s,normal)),a.F[1],cross(normal,a.r)),a.F[2],cross(a.r,a.s));
        if(norm(dx)/abs(den)>2)throw runtime_error("large correction");
        q=add(q,-1/den,dx);
    }
    throw runtime_error("Newton failed");
}
void report(int i,Vec q,Data a){
    double p=sqrt(max(0.,a.disc))/2;
    // Rows r,s restricted to the first two columns give P-I.
    double n=max(abs(a.r[0])+abs(a.r[1]),abs(a.s[0])+abs(a.s[1]));
    double k=max(abs(a.s[1])+abs(a.r[1]),abs(a.s[0])+abs(a.r[0]))/abs(a.eta);
    printf("%d,%.15g,%.14g,%.14g,%.14g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.3g,%.3g,%.12g,%.12g,%.12g\n",
        i,q[2]/6400,q[0],q[1],a.T,a.tr/2+p,a.tr/2-p,sqrt(max(0.,-a.disc))/2,
        a.eta,a.maxabs,exp(a.lo)/2,exp(a.hi)/2,norm(a.F),a.drift,(exp(a.hi)-exp(a.lo))/2,k,n*k);
}
int main(int argc,char**argv){
    double step=argc>1?atof(argv[1])/128:0.25/128;
    bool arc=argc>2;
    double ds=arc?atof(argv[2]):0;
    int count=argc>3?atoi(argv[3]):20;
    if(!(step>0 && step<.02 && count>0 && count<=10000 && ds>=0))return 2;
    printf("i,gamma,H,y,T,m1_real,m2_real,abs_imag,det_I_DP,spectral_radius,Qmin_sample,Qmax_sample,residual,det_error,Q_range_sample,inverse_norm,condition_inf\n");
    Vec q{-5.93,-10.1,10},normal{0,0,1},tangent{0,0,-1};
    Data a=solve(q,normal,step);report(0,q,a);
    for(int i=1;i<=count;i++){
        auto d=cross(a.r,a.s);
        tangent=add(Vec{},(dot(d,tangent)<0?-1:1)/norm(d),d);
        if(arc)normal=tangent;
        int div=1;
        bool success=false;
        for(;div<=256;div*=2){
            try{
                Vec cand=add(q,(arc?ds:-.1/tangent[2])/div,tangent);
                Data b=solve(cand,normal,step);
                if(norm(add(cand,-1,q))>1)throw runtime_error("jump");
                a=b;q=cand;success=true;break;
            }catch(exception& e){fprintf(stderr,"retry %d /%d %s\n",i,div,e.what());}
        }
        if(!success){fprintf(stderr,"stopped at %d\n",i);return 1;}
        report(i,q,a);
        if(!arc && tangent[2]>0)break;
        if(arc && (q[2]<2 || q[2]>12))break;
    }
    return 0;
}
