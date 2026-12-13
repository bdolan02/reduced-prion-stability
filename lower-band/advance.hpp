#pragma once
#include "peak.hpp"
constexpr int N=13; // use remainder of order N
struct Rem{double x,H,y;};
Rem majorant(double h,double K,double E,double g,double H,double D,bool far){
    // D >= |K_init-H_init+m E_init|. Test increments (.5 or 3), R, .5
    double factor=far?21.:1.65;
    double increment=far?.48:.14;
    double R=h*1.04*(1+m*H+factor*E)+tiny;
    double a[N]{},b[N]{},c[N]{},e[N]{},k[N]{},u[N]{};
    double dK=K*1.4*h*(g+increment)+tiny;k[0]=K+dK+tiny;e[0]=factor*E+tiny;u[0]=g+increment;
    a[0]=h*(D+dK+R+(far?20.:.65)*m*E);
    b[0]=h*(1+m*(H+R)+e[0]);
    c[0]=h*u[0];
    a[0]+=tiny;b[0]+=tiny;c[0]+=tiny;
    ck(a[0]<(far?2.99:.49)&&b[0]<.99*R&&c[0]<.49);
    for(int n=1;n<N;n++){
        for(int j=0;j<n;j++){
            e[n]+=e[n-1-j]*a[j];
            k[n]+=k[n-1-j]*c[j];
            u[n]+=(a[j]+c[j])*(u[n-1-j]+(n-1==j?128:0));
        }
        e[n]/=n;k[n]/=n;u[n]/=1250*n;
        e[n]+=tiny;k[n]+=tiny;u[n]+=tiny;
        double t=tiny;
        for(int j=0;j<n;j++)t+=a[j]*k[n-j];
        a[n]=h*(k[n]+b[n-1]/n+m*e[n])+m*t;
        b[n]=h*(m*b[n-1]/n+e[n]);
        c[n]=h*u[n];a[n]+=tiny;b[n]+=tiny;c[n]+=tiny;
    }
    return {a[N-1]*1.01/N+1e-150,b[N-1]*1.01/N+1e-150,c[N-1]*1.01/N+1e-150};
}
double step(Box &w,double pace){
    T a[N],b[N],c[N],E[N],K[N],G[N];
    E[0]=ex(w.x);K[0]=ex(w.y)*32768.;G[0]=force(w.x-w.y);
    T D=K[0]-w.H+E[0]*m;
    T invD=inv(T(1)+K[0]*m);
    double k=K[0].norm(),e=E[0].norm(),g=G[0].norm(),d=D.norm(),H=w.H.norm();
    ck(safe(k)&&safe(e)&&safe(g)&&safe(d)&&safe(H));
    bool far=w.x.hi()<-7&&e<.01;
    double scale=far?max({1.,d*.25,sqrt(1+m*H+21*e+k*.25*(g+.48)),g+.48})
                    :max({1.,d+.65*m*e,sqrt(1+m*H+1.65*e+k*(g+.14)),g+.14});
    double ht=pace/scale;
    T h(ht);
    double P=D.c[0]*invD.c[0], Q=-G[0].c[0], S=w.H.c[0]*m-1+l*E[0].c[0];
    double den=P*P+Q*Q+.01*S*S+1;
    for(int i : {1,2,10})
       h.c[i]=-.4*(P*w.x.c[i]+Q*w.y.c[i]+.01*S*w.H.c[i])/den;
    double z=h.rad()/(.32*ht);
    if(z>1){h.c[1]/=z;h.c[2]/=z;h.c[10]/=z;}
    h.c[0]-=.85*h.rad();
    ck(h.lo()>0&&h.hi()<.5);
    double hs=h.norm();

    ck(hs>1e-10&&hs<.5&&k<1e9&&e<1e9&&g<1e9&&H<1e9&&d<1e9);
    Rem r=majorant(hs,k,e,g,H,d,far);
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
        x=x+a[n].div(n+1);v=v+b[n].div(n+1);y=y+c[n].div(n+1);
    }
    w={w.x+x,w.H+v,w.y+y};
    w.x.inflate(r.x);w.H.inflate(r.H);w.y.inflate(r.y);
    w.x.check();w.H.check();w.y.check();return h.c[0];
}

