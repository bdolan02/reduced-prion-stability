#pragma once
#include "cubic.hpp"
// In the new time, the reverse vector field is multiplied by (1+m K).
// Thus the derivative jets require no inversion and no implicit product.
constexpr double m=1./128.,ell=1-m*m;
constexpr int degree=13;
struct Point{Model x,y,H;};
using Row=array<double,degree+1>;
struct Error{double x,y,H;};

struct Tube{double span,cap,change;};
Tube size_at(double x,double e0,double gamma){
    double s=.5,c=1.66*e0;
    if(x<=-151){s=72;c=1e-34;}
    else if(x<=-91){s=36;c=2e-24;}
    else if(x<=-47){s=16;c=4e-14;}
    else if(x<=-25){s=8;c=5e-8;}
    else if(x<=-14){s=4;c=5e-5;}
    else if(x<=-7){s=2.75;c=.015;}
    return {s,c,179*(s+.5)*gamma};
}

// Bound the velocity coefficients at every intermediate point of the step.
Error envelope(double r,double k0,double g0,double a0,double H0,Tube tube){
    Row E{},K{},G{},A{},B{},C{},v{};
    auto [span,cap,change]=tube;
    double MaxD=1+m*1.66*k0;
    const double R=1.1*r*MaxD*(1.+m*H0+cap)+pad;
    E[0]=cap+pad;
    G[0]=g0+change;
    C[0]=r*G[0]*MaxD+pad;
    const double gain=1.41*k0*C[0]+pad;
    K[0]=k0+gain+pad;
    v[0]=1+m*(H0+R)+E[0];
    A[0]=r*(a0+gain+R+m*cap)+pad;
    B[0]=r*MaxD*v[0]+pad;
    need(A[0]<.98*span&&B[0]<.98*R&&C[0]<.485);
    for(int i=1;i<=degree;++i){
        for(int j=0;j<i;++j){
            const int u=i-1-j;
            E[i]+=E[j]*A[u];
            K[i]+=K[j]*C[u];
            G[i]+=(G[j]+(j==0?128.:0.))*(A[u]+C[u]);
        }
        E[i]=E[i]/i+pad;
        K[i]=K[i]/i+pad;
        G[i]=G[i]/(1200*i)+pad;
        v[i]=m*B[i-1]/i+E[i]+pad;
        A[i]=r*(K[i]+B[i-1]/i+m*E[i])+pad;
        double p=0,q=0;
        for(int j=0;j<=i;++j){
            p+=K[j]*v[i-j];
            q+=K[j]*G[i-j];
        }
        B[i]=r*(v[i]+m*p)+pad;
        C[i]=r*(G[i]+m*q)+pad;
        need(A[i]+B[i]+C[i]+G[i]+K[i]+E[i]<1.e30);
    }
    return {1.02*A[degree]/(degree+1)+1e-130,1.02*C[degree]/(degree+1)+1e-130,1.02*B[degree]/(degree+1)+1e-130};
}

bool detail;
inline void transport(Point& p,const Model& gamma,Model& elapsed,
                      int direction=1,const Model* duration=nullptr){
    constexpr int n=degree;
    array<Model,n> e,k,g,a,b,c,v;
    e[0]=exp_jet(p.x);
    k[0]=exp_jet(p.y)*32768.;
    g[0]=G_jet((p.x-p.y)*gamma);
    Model U=k[0]-p.H+e[0]*m;
    v[0]=p.H*m-Model(1)+e[0]*ell;
    double X=U.sup(),E=e[0].sup(),K=k[0].sup(),G=g[0].sup(),H=p.H.sup();
    need(X+E+K+G+H<1e8);
    need(gamma.lo()>.00079&&gamma.hi()<.000829);
    Tube tube=size_at(p.x.hi(),E,gamma.hi());
    double D=1+m*k[0].v[0],DM=1+m*1.66*K;
    double vbound=X+m*tube.cap,t=DM*(G+tube.change);
    double acc=1.10*DM*(1+m*H+tube.cap)+1.41*K*t;
    double s=1.60*tube.span/(vbound+sqrt(vbound*vbound+3.2*acc*tube.span));
    s=min({s,.38/t,2.95});
    if(tube.span==.5)s=min(s,.345/sqrt(acc));
    need(s>0 && s<3);
    const double x=U.v[0],y=-D*g[0].v[0],z=D*v[0].v[0];
    const double denom=1.+D*D+x*x+y*y+.01*z*z;
    Model h(s);
    for(int j=1;j<=3;++j)
        h.v[j]=-.42*(x*p.x.v[j]+y*p.y.v[j]+.01*z*p.H.v[j])/denom;
    double scale=h.mag(1,4)/(.30*h.v[0]);
    if(scale>1)for(int j=1;j<=3;++j)h.v[j]/=scale;
    h.v[0]-=.92*h.mag(1,4);
    if(direction<0)h.v[0]*=-1;
    if(duration)h=*duration;
    Error rem{};
    for(;;){
        double r=h.sup();
        if(duration && r<1e-12)return;
        need(r>1e-12 && r<3.5);
        bool small=false;
        try{
            rem=envelope(r,K,G,X,H,tube);
            small=detail ? (rem.x<5e-12&&rem.y<1e-13&&rem.H<5e-11)
                         : (rem.x<1e-7&&rem.y<1e-9&&rem.H<1e-6);
        }catch(const Refine&){}
        if(small)break;
        for(double& u:h.v)u*=.5;
    }
    // ds/dxi = 1+mK. Over the step K is at most exp(.5)*K_start.
    elapsed+=h;
    elapsed.grow(1.67*m*K*h.sup()+pad);
    elapsed.check();
    Model deltaX,deltaY,deltaH;
    for(int i=0;i<n;++i){
        if(i){
            for(int j=0;j<i;++j){
                int u=i-1-j;
                e[i]+=a[u]*e[j];
                k[i]+=c[u]*k[j];
                g[i]+=(a[u]-c[u])*g[j];
            }
            Model dH=b[i-1]/i;
            e[i]=e[i]/i;
            k[i]=k[i]/i;
            g[i]=(g[i]+(a[i-1]-c[i-1])*128.)*gamma/i;
            U=k[i]+e[i]*m-dH;
            v[i]=dH*m+e[i]*ell;
        }
        Model kg,kv;
        for(int j=0;j<=i;++j){
            kg+=k[j]*g[i-j]; kv+=k[j]*v[i-j];
        }
        a[i]=h*U;
        b[i]=h*(v[i]+kv*m);
        c[i]=(-h)*(g[i]+kg*m);
        need(a[i].mass()+b[i].mass()+c[i].mass()+e[i].mass()+k[i].mass()+g[i].mass()<1e35);
        deltaX+=a[i]/(i+1);
        deltaY+=c[i]/(i+1);
        deltaH+=b[i]/(i+1);
    }
    p.x+=deltaX.grow(rem.x);
    p.H+=deltaH.grow(rem.H);
    p.y+=deltaY.grow(rem.y);
    p.x.check();p.H.check();p.y.check();
}
