#pragma once
#include "grid.hpp"
namespace flow{
// The cap on |G| is conditional on the candidate entire trajectory lying in the set.
Poly extended_force(Poly argument){
    ensure(argument.norm()<8*one,"force range");
    int reductions=0;
    while(argument.norm()>=one/4){
        argument=argument.scaled(one/2);
        ++reductions;
        ensure(reductions<=6,"reduction");
    }
    Poly g=force(argument);
    for(int j=0;j<reductions;++j)g=g*(Poly(2)+g.scaled(one/128));
    return g;
}
constexpr int n=13;
constexpr Z m=one/128,L=one-one/16384;
struct State{Poly x,H,y;};
struct Error{Z x,H,y;};
inline Z positive(Z v){ensure(v>=0&&v<lim,"majorant size");return v;}
// Absolute coefficient bounds at every time in the step, in 2^-72 units.
Error tube(Z h,Z xu,Z E,Z K,Z Klo,Z G,Z H,Z D,Z g){
    ensure(0<g&&g<upper(50001,1000000),"gamma cap");
    Z span=one/2,cap=ceil_div(E*165,100);
    if(xu<=-166*one){span=84*one;cap=1;}
    else if(xu<=-94*one){span=38*one;cap=1;}
    else if(xu<=-50*one){span=17*one;cap=23611833;}
    else if(xu<=-27*one){span=9*one;cap=upper(2,100000000);}
    else if(xu<=-15*one){span=5*one;cap=upper(5,100000);}
    else if(xu<=-7*one){span=3*one;cap=upper(19,1000);}
    Z a[n]{},b[n]{},c[n]{},e[n]{},k[n]{},u[n]{};
    const Z R=positive(ceil_div(up(h,one+ceil_div(H,128)+cap)*106,100));
    Z delta=up(g,span+one/2);
    Z bound=min(G,128*one);
    Z growth=up(128*one+bound,atom(delta).hi()-one);
    e[0]=positive(cap);
    u[0]=positive(min(128*one,bound+growth));
    // exp(-1/2)>3/5. Round up an inverse denominator with 48 fractional bits.
    Z lo=one+mul(lower(3,5),max(Z(0),Klo))/128;
    Z iv=(((Z(1)<<120)+lo-1)/lo)<<24;
    ensure(iv>0&&iv<=one,"denominator");
    c[0]=positive(up(h,u[0]));
    ensure(c[0]<one/2,"y exit");
    Z dk=positive(ceil_div(up(K,c[0])*7,5));
    k[0]=positive(K+dk);
    a[0]=positive(up(iv,up(h,D+dk+R+ceil_div(cap,128))));
    b[0]=positive(up(h,one+ceil_div(H+R,128)+cap));
    ensure(a[0]<span && b[0]<R,"x or H exit");
    for(int i=1;i<n;++i){
        Z pe=0,pk=0,pu=0,dd=0;
        for(int j=0;j<i;++j){
            int z=i-1-j;
            pe+=up(e[z],a[j]);pk+=up(k[z],c[j]);
            pu+=up(a[j]+c[j],u[z]+(z==0?128*one:0));
        }
        e[i]=positive(ceil_div(pe,i));k[i]=positive(ceil_div(pk,i));
        u[i]=positive(ceil_div(up(g,pu),i));
        for(int j=0;j<i;++j)dd+=up(a[j],k[i-j]);
        Z dh=ceil_div(b[i-1],i);
        a[i]=positive(up(iv,up(h,k[i]+dh+ceil_div(e[i],128))+ceil_div(dd,128)));
        b[i]=positive(up(h,ceil_div(dh,128)+e[i]));
        c[i]=positive(up(h,u[i]));
    }
    return {ceil_div(a[n-1],n),ceil_div(b[n-1],n),ceil_div(c[n-1],n)};
}
inline Poly velocity(const State& p){
    Poly K=exponential(p.y)*32768;
    return (K-p.H+exponential(p.x).scaled(m))*reciprocal(Poly(1)+K.scaled(m));
}
void single(State& p,const Poly& gamma,const Poly& h){
    Poly a[n],b[n],c[n],e[n],k[n],u[n];
    e[0]=exponential(p.x);k[0]=exponential(p.y)*32768;u[0]=extended_force((p.x-p.y)*gamma);
    Poly D=k[0]-p.H+e[0].scaled(m);
    Poly inv=reciprocal(Poly(1)+k[0].scaled(m));
    auto rem=tube(h.norm(),p.x.hi(),e[0].norm(),k[0].norm(),k[0].lo(),u[0].norm(),
                  p.H.norm(),D.norm(),gamma.hi());
    a[0]=(D*h)*inv;b[0]=(p.H.scaled(m)-Poly(1)+e[0].scaled(L))*h;c[0]=-(u[0]*h);
    Poly dx=a[0],dH=b[0],dy=c[0];
    for(int i=1;i<n-1;++i){
        Poly part;
        for(int j=0;j<i;++j){
            int z=i-1-j;
            e[i]+=e[z]*a[j];k[i]+=k[z]*c[j];u[i]+=u[z]*(a[j]-c[j]);
        }
        e[i]=e[i]/i;k[i]=k[i]/i;
        u[i]=((u[i]+(a[i-1]-c[i-1])*128)/i)*gamma;
        for(int j=0;j<i;++j)part+=a[j]*k[i-j];
        Poly hi=b[i-1]/i;
        a[i]=((k[i]-hi+e[i].scaled(m))*h-part.scaled(m))*inv;
        b[i]=(hi.scaled(m)+e[i].scaled(L))*h;
        c[i]=-(u[i]*h);
        dx+=a[i]/(i+1);dH+=b[i]/(i+1);dy+=c[i]/(i+1);
    }
    p.x+=dx;p.H+=dH;p.y+=dy;
    p.x.grow(rem.x);p.H.grow(rem.H);p.y.grow(rem.y);
}
// A supplier can request a duration that crosses a width threshold.
// Only fully certified steps are retained. Failed full steps leave the state untouched.
U retries=0;
void run(State& p,const Poly& gamma,const Poly& h,int budget=4){
    State q=p;
    try {
        single(q,gamma,h);
        p=q;
        return;
    }catch(const runtime_error&){
        if(budget==0)throw;
    }
    ++retries;
    Poly d;
    for(int j:{0,1,2,10}){
        ensure(h.c[j]%2==0,"step split");
        d.c[j]=h.c[j]/2;
    }
    run(p,gamma,d,budget-1);
    run(p,gamma,d,budget-1);
}
}
