#pragma once
#include "flow.hpp"
namespace estimates {
using namespace flow;
struct Band{
    int left,right,w1000,p100,j10,o1000,l10,top8,rate;
    Z top()const{return top8*(one/8);}
};
constexpr Band bands[]={
    {100,200,655,28,57,1015,149,-32,141},
    {200,400,700,37,53,1027,126,-27,156},
    {400,800,760,47,48,1050,101,-19,191},
    {800,2000,855,59,40,1108,65,-1,372}
};
// The following divisions return grid units. The second accepts signed numerators.
Z ratio_up(Z a,Z b){
    ensure(a>=0&&a<(Z(1)<<82)&&b>0&&b<lim,"ratio input");
    Z c=((a<<44)+b-1)/b;
    ensure(c>=0&&c<(lim>>28),"ratio output");
    return c*(one>>44);
}
Z divide(Z a,Z b,bool upper_bound){
    ensure(mag(a)<lim && b>0 && b<lim,"signed ratio");
    Z n=mag(a)<<28;
    if((a>0)==upper_bound)n+=b-1;
    Z q=n/b;
    ensure(q<(lim>>44),"signed ratio size");
    return (a<0?-q:q)*(one>>28);
}
bool enters(const State& s,Band row){
    Z j=(s.x-s.y).norm();
    if(j>lower(row.j10,10))return false;
    Poly X=s.H-exponential(s.x).scaled(m);
    Z u=min(one,floor_div(((Poly(1)+X.scaled(m))*257).lo(),513));
    if(u<upper(row.w1000,1000))return false;
    Poly K=exponential(s.y)*32768;
    Z Q=((K-X).scaled(m)*reciprocal(Poly(1)+K.scaled(m))).norm();
    if(Q>lower(row.p100,100))return false;
    Z R=u-upper(501,1000),r=R-up(upper(501,1000),Q);
    if(r<=0)return false;
    Z th=ratio_up(up(upper(62,1000000),one-u),R)+upper(1,4000000);
    Z q2=up(u,up(Q,Q));
    Z H0=ceil_div(ratio_up(q2,R)+2*ratio_up(q2,mul(one+Q,r)),6);
    Z v=H0+up(th,j)+upper(1,10000)+ratio_up(2*up(th,th),lower(61,1000000));
    Z cross=ceil_div(ratio_up(up(j,Q),R)+ratio_up(up(j,Q),r),8);
    Z bound=ratio_up(v,lower(row.left,40000))+up(upper(row.o1000,2000),up(j,j))+cross;
    return bound<lower(row.l10,10);
}
Z phi_lower(Z v){
    ensure(v>=0&&v<=76*one,"negative branch");
    Z t=v/128,p=t,sum=0;
    for(int i=2;i<=64;++i){
        p=mul(p,t);
        sum+=p/i;
    }
    return 16384*sum;
}
bool lag_bound(Z U,Z lag,const Poly& gamma,Z W){
    if(!(U>m&&U<140*one&&0<lag&&lag<340*one))return false;
    if(mul(U-m,U-m)<2*W)return false;
    Z a=mul(gamma.lo(),lag);
    return a<one&&atom(a).lo()>one+ceil_div(U,128);
}
bool lag_peak(Z U,Z lag,Z peak){
    return peak>=-20*one&&peak<=10*one&&32768*atom(peak-lag).lo()>U;
}
bool low_energy(Z U,Z lag,Z peak,const Poly& gamma,Z W){
    if(W<=79*one/8)return true;
    return lag_bound(U,lag,gamma,W)&&lag_peak(U,lag,peak)
        &&mul(128*L,one-atom(peak).hi())>U;
}
struct Bounds{Z W,M,lag,u,z,level,b,Y;Band row;};
Bounds limits(Band row,Z M,Z U,Z lag,Z z,Z level,Z b,Z Y,const Poly& gamma,Z W){
    ensure(lag_bound(U,lag,gamma,W),"lag bound");
    ensure(2*one<=M&&M<=273*one/32,"peak bound");
    ensure(M==273*one/32||atom(M).lo()-one-M>W||lag_peak(U,lag,M),"peak witness");
    Z k=min(W,min(5028*one,atom(M).hi()-one-M));
    ensure(z>0&&z<one&&(128*z>=76*one||phi_lower(128*z)>k),"negative height");
    Z u=min(one,ceil_div(U,128));
    ensure(level>=-22*one&&level<0&&256*atom(level).lo()>u,"height level");
    return {W,M,lag,u,z,level,b,Y,row};
}
// log(1+256 exp(y)), with directed comparisons by exponentiating.
Z logD(Z y,bool above){
    ensure(y<=0,"log D range");
    Poly e=atom(y);
    Z goal=one+256*(above?e.hi():e.lo());
    Z a=0,b=6*one;
    for(int i=0;i<30;++i){
        Z mid=(a+b)/2;
        Poly em=atom(mid);
        if(above?em.lo()>goal:em.hi()>=goal)b=mid;else a=mid;
    }
    if(above){
        ensure(atom(b).lo()>goal,"log D upper");
        return b;
    }
    ensure(a==0||atom(a).hi()<goal,"log D lower");
    return a;
}
Z cost_B(Z g,Z s,bool above){
    Z v=above?up(-g,s):mul(-g,s);
    ensure(v<11*one,"cost exponent");
    Poly t=atom(v);
    return s+divide((above?t.hi():t.lo())-one,g,above);
}
bool comparison(const State& p,const Bounds& a,const Poly& gamma){
    Z y=p.y.lo(),d=y-p.x.hi();
    if(y<=-32*one||y>=0||!(d>0||y>=a.level))return false;
    Z s=d>0?-d:max(Z(0),p.x.lo()-p.y.hi());
    Z b=a.level;
    Z ylog=logD(y,false),blog=logD(b,true);
    // log(1+exp(-y)/256)=log D(y)-y-log 256.
    constexpr Z log256=5545177444LL*(one/1000000000);
    static_assert(log256>5*one&&log256<6*one);
    Z rhs=cost_B(gamma.hi(),a.M-b,true)+blog-ylog
        +up(a.u,blog-b-log256)+up(a.z,logD(y,true)-y-log256);
    return cost_B(gamma.lo(),s,false)>rhs;
}
bool arrived(const State& p,Z Y,const Bounds& a,const Poly& gamma){
    Z x=p.x.hi(),y=p.y.lo(),z=a.z;
    if(Y>a.row.top())return false;
    if(y>=Y)return true;
    if(x>=y)return false;
    Z d=y-x,v=mul(d,gamma.lo());
    Z gain=mul(mul(d,v),one/2+v/6);
    return gain>up(z,Y-y)+up(one-z,logD(Y,true));
}
bool speed(const State& s,Z b,Z Y,const Bounds& a,const Poly& gamma){
    Z H=s.H.hi();
    if(!(b>=-28*one&&b<Y&&Y<a.row.top()&&H<=126*one))return false;
    if(s.y.lo()<Y && Y>-9*one/2)return false;
    Poly k=atom(b)*32768,E=atom(a.M).scaled(2*L);
    Z r=k.lo()-H,D=one+ceil_div(k.hi(),128);
    if(r<=0 || mul(r,r)<=up(D,E.hi()))return false;
    Z d=a.M-b;
    Z rate=a.row.rate*gamma.hi(),P2=ceil_div(up(d,d),2),rise2=mul(Y-b,Y-b);
    Z cost=up(rate,P2+ceil_div(139*d,100));
    if(mul(rise2,E.lo())>up(up(cost,cost),D))return true;
    Z fast=up(up(rate,P2),D);
    return mul(rise2,mul(r,r)-up(D,E.hi()))>up(fast,fast);
}
bool barrier(const State& s,const Bounds& a,const Poly& gamma){
    Z H=s.H.hi();
    if(s.H.lo()>128*one||H<=-128*a.z||s.x.lo()>a.M||s.y.lo()>=a.row.top())return true;
    if((s.x-s.y).lo()>a.lag)return true;
    if(H<0){
        Z v=-H,extra=0,x=s.x.hi();
        if(x<0){
            Z E=atom(x).lo();
            Z term=E-x+mul(m,mul(H,x))+mul(m/128,one-E);
            v+=mul(m,term);
        }
        if(v>=76*one)return true;
        x=s.x.lo();
        if(x>=0)extra=atom(x).lo()-one-x;
        if(phi_lower(v)+extra>min(a.W,atom(a.M).hi()-one-a.M))return true;
    }
    if(comparison(s,a,gamma)||arrived(s,a.row.top(),a,gamma))return true;
    auto ok=[&](Z b,Z Y){return speed(s,b,Y,a,gamma)&&arrived(s,Y,a,gamma);};
    if(ok(a.b,a.Y))return true;
    for(Z t=one>>24;t<=one/64;t*=2){
        if(ok(a.b+t,a.Y)||ok(a.b+t,a.Y+2*t))return true;
    }
    return false;
}
}
