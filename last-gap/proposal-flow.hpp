#pragma once
#include "proposal-grid.hpp"
// Velocity series through degree 11, with a bound for degree 12 anywhere in the tube.
constexpr int N=13; // use remainder of order N
struct Rem{double x,H,y;};
struct Tube {double width,cap,increment;};
double forceNorm,invLower;
Tube select_tube(double x,double E,double g){
    double width=.5,cap=1.65*E;
    if(x<=-166) {width=84;cap=1e-35;}
    else if(x<=-94) {width=38;cap=1e-24;}
    else if(x<=-50) {width=17;cap=5e-15;}
    else if(x<=-27) {width=9;cap=2e-8;}
    else if(x<=-15) {width=5;cap=5e-5;}
    else if(x<=-7) {width=3;cap=.019;}
    return {width,cap,(129+forceNorm)*expm1(g*(width+.5))*1.02};
}
Rem majorant(double h,double K,double g,double H,double D,Tube u0,double gamma){
    auto [width,cap,increment]=u0;
    double R=h*1.06*(1+m*H+cap)+tiny;
    double a[N]{},b[N]{},c[N]{},e[N]{},k[N]{},u[N]{};
    double dK=K*1.4*h*(g+increment)+tiny;k[0]=K+dK+tiny;e[0]=cap+tiny;u[0]=g+increment;
    a[0]=invLower*h*(D+dK+R+m*cap);
    b[0]=h*(1+m*(H+R)+e[0]);
    c[0]=h*u[0];
    a[0]+=tiny;b[0]+=tiny;c[0]+=tiny;
    ck(a[0]<.99*width && b[0]<.99*R && c[0]<.49);
    for(int n=1;n<N;n++){
        for(int j=0;j<n;j++){
            e[n]+=e[n-1-j]*a[j];
            k[n]+=k[n-1-j]*c[j];
            u[n]+=(a[j]+c[j])*(u[n-1-j]+(n-1==j?128:0));
        }
        e[n]/=n;k[n]/=n;u[n]*=gamma/n;
        e[n]+=tiny;k[n]+=tiny;u[n]+=tiny;
        double t=tiny;
        for(int j=0;j<n;j++)t+=a[j]*k[n-j];
        a[n]=invLower*(h*(k[n]+b[n-1]/n+m*e[n])+m*t);
        b[n]=h*(m*b[n-1]/n+e[n]);
        c[n]=h*u[n];a[n]+=tiny;b[n]+=tiny;c[n]+=tiny;
        ck(e[n]+k[n]+u[n]+a[n]+b[n]+c[n]<1e32);
    }
    return {a[N-1]*1.01/N+1e-150,b[N-1]*1.01/N+1e-150,c[N-1]*1.01/N+1e-150};
}
// Bounds on the signed elapsed time. The clock increases in reverse.
double timebound,timelower;
bool precise;
void reset_clock(){timebound=timelower=0;}
double step(Box &w,double pace,int orientation=1,T* custom=nullptr){
    T a[N],b[N],c[N],E[N],K[N],G[N];
    E[0]=ex(w.x);K[0]=ex(w.y)*32768.;G[0]=force(w.x-w.y);
    T D=K[0]-w.H+E[0]*m;
    T invD=inv(T(1)+K[0]*m);
    double k=K[0].norm(),e=E[0].norm(),g=G[0].norm(),d=D.norm(),H=w.H.norm();
    ck(k<1e9&&e<1e9&&g<1e9&&d<1e9&&H<1e9);
    double gamma=exponent().hi();
    ck(.00249<gamma&&gamma<.050001); forceNorm=g;invLower=1.0001/(1+.60*m*max(0.,K[0].lo()));
    auto tube=select_tube(w.x.hi(),e,gamma);
    auto [width,cap,increment]=tube;
    double B=g+increment;
    double V=invLower*(d+m*cap);
    double A=invLower*(1.06*(1+m*H+cap)+1.4*k*B);
    double limit=1.85*width/(V+sqrt(V*V+3.7*A*width));
    double ht=min({.84*limit,.37/B,3.25});
    if(width==.5)ht=min(ht,pace/max(1.,sqrt(1+m*H+cap+invLower*k*B)));
    ck(ht>0&&ht<4);
    T h(ht);
    double P=D.c[0]*invD.c[0], Q=-G[0].c[0], S=w.H.c[0]*m-1+l*E[0].c[0];
    double den=P*P+Q*Q+.01*S*S+1;
    for(int i : {1,2,10})
       h.c[i]=-.4*(P*w.x.c[i]+Q*w.y.c[i]+.01*S*w.H.c[i])/den;
    double z=h.rad()/(.32*ht);
    if(z>1){h.c[1]/=z;h.c[2]/=z;h.c[10]/=z;}
    h.c[0]-=.85*h.rad();
    ck(h.lo()>0&&h.hi()<4);
    // Only the proposed duration is changed. Recheck the entire signed step below.
    if(orientation<0)h.c[0]=-h.c[0];
    if(custom)h=*custom;
    double hs=h.norm();
    if(hs<1e-10)throw Bad{};

    ck(hs>1e-10&&hs<4);
    Rem r=majorant(hs,k,g,H,d,tube,gamma);
    while(!custom && (precise ? (r.x>5e-12 || r.H>5e-11 || r.y>5e-14)
                              : (r.x>2e-7 || r.H>2e-6 || r.y>1e-9))){
        for(int i:{0,1,2,10}) h.c[i]*=.5;
        hs=h.norm();
        ck(hs>1e-10 && hs<4);
        r=majorant(hs,k,g,H,d,tube,gamma);
    }
    timebound=nextafter(timebound+hs,1e100);
    timelower=nextafter(timelower+h.lo(),-1e100);
    a[0]=(D*h)*invD;b[0]=(w.H*m-T(1)+E[0]*l)*h;c[0]=G[0]*(-h);
    T x=a[0],v=b[0],y=c[0];
    for(int n=1;n<N-1;n++){
        T t;
        for(int j=0;j<n;j++){
            E[n]=E[n]+E[n-1-j]*a[j];
            K[n]=K[n]+K[n-1-j]*c[j];
            G[n]=G[n]+G[n-1-j]*(a[j]-c[j]);
        }
        E[n]=E[n].div(n);K[n]=K[n].div(n);
        G[n]=(G[n]+(a[n-1]-c[n-1])*128).div(n)*exponent();
        for(int j=0;j<n;j++)t=t+a[j]*K[n-j];
        T hn=b[n-1].div(n);
        a[n]=((K[n]-hn+E[n]*m)*h-t*m)*invD;
        b[n]=(hn*m+E[n]*l)*h;
        c[n]=G[n]*(-h);
        ck(E[n].norm()+K[n].norm()+G[n].norm()+a[n].norm()+b[n].norm()+c[n].norm()<1e34);
        x=x+a[n].div(n+1);v=v+b[n].div(n+1);y=y+c[n].div(n+1);
    }
    hints::record(h);w={w.x+x,w.H+v,w.y+y};
    w.x.inflate(r.x);w.H.inflate(r.H);w.y.inflate(r.y);
    w.x.check();w.H.check();w.y.check();return h.c[0];
}
