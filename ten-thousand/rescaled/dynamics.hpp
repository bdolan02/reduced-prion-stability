#pragma once
#include "cubic.hpp"
// In the new time, the reverse vector field is multiplied by (1+m K).
// Thus the derivative jets require no inversion and no implicit product.
constexpr double m=1./128.,ell=1-m*m;
constexpr int degree=13;
struct Point{Model x,y,H;};
using Row=array<double,degree+1>;
struct Error{double x,y,H;};

// Bound the normalized coefficients of the velocity at every intermediate point.
// A,B,C are upper bounds for |x'|, |H'|, |y'| and v is the source term before D.
Error envelope(double r,double k0,double e0,double g0,double a0,double H0,bool deep){
    Row E{},K{},G{},A{},B{},C{},v{};
    const double f=deep?21.5:1.66;
    const double change=deep?.145:.041;
    double MaxD=1+m*1.66*k0;
    const double R=1.1*r*MaxD*(1.+m*H0+f*e0)+pad;
    E[0]=f*e0+pad;
    G[0]=g0+change;
    C[0]=r*G[0]*MaxD+pad;
    const double gain=1.41*k0*C[0]+pad;
    K[0]=k0+gain+pad;
    v[0]=1+m*(H0+R)+E[0];
    A[0]=r*(a0+gain+R+m*(f-1)*e0)+pad;
    B[0]=r*MaxD*v[0]+pad;
    need(A[0]<(deep?2.98:.485)&&B[0]<.98*R&&C[0]<.485);
    for(int i=1;i<=degree;++i){
        for(int j=0;j<i;++j){
            const int u=i-1-j;
            E[i]+=E[j]*A[u];
            K[i]+=K[j]*C[u];
            G[i]+=(G[j]+(j==0?128.:0.))*(A[u]+C[u]);
        }
        E[i]=E[i]/i+pad;
        K[i]=K[i]/i+pad;
        G[i]=G[i]/(4400*i)+pad;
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

inline void transport(Point& p,const Model& gamma){
    constexpr int n=degree;
    array<Model,n> e,k,g,a,b,c,v;
    e[0]=exp_jet(p.x);
    k[0]=exp_jet(p.y)*32768.;
    g[0]=G_jet((p.x-p.y)*gamma);
    Model U=k[0]-p.H+e[0]*m;
    v[0]=p.H*m-Model(1)+e[0]*ell;
    double X=U.sup(),E=e[0].sup(),K=k[0].sup(),G=g[0].sup(),H=p.H.sup();
    need(X+E+K+G+H<1e8);
    bool deep=p.x.hi()< -7&&E<.01;
    double D=1+m*k[0].v[0],DM=1+m*1.66*K;
    double I=deep?.145:.041;
    double s=max({1.,DM*(G+I),X*(deep?.28:1.)+m*E*(deep?20.5:.66),
                 sqrt(DM*(1.+m*H+E*(deep?21.5:1.66)+1.41*K*(G+I)))});
    const double x=U.v[0],y=-D*g[0].v[0],z=D*v[0].v[0];
    const double denom=D*D+x*x+y*y+.01*z*z;
    Model h(.265/s);
    for(int j=1;j<=3;++j)
        h.v[j]=-.42*(x*p.x.v[j]+y*p.y.v[j]+.01*z*p.H.v[j])/denom;
    double scale=h.mag(1,4)/(.30*h.v[0]);
    if(scale>1)for(int j=1;j<=3;++j)h.v[j]/=scale;
    h.v[0]-=.92*h.mag(1,4);
    const double r=h.sup();
    need(h.lo()>0 && r>1e-12 && r<.45);
    const Error rem=envelope(r,K,E,G,X,H,deep);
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

