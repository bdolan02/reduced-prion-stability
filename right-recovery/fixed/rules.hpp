#pragma once
#include "flow.hpp"
namespace rules{
using namespace flow;
constexpr Z cap=27*one/8,limit=-5*one,ceiling=-9*one/2;
struct Bounds{Z M,Lx,b,Y;};
Poly initial(const Poly& A,const Poly& B){
    Poly e=exponential(A),u=B-e.scaled(m),p=u.scaled(m);
    return u*u*(Poly::at(one/2)-p/3+(p*p).scaled(one/2))-A-Poly(1)+e-u/500;
}
bool gain(const Poly&A,const Poly&B,const Poly&H){
    if(H.hi()>=0)return false;
    Poly e=exponential(A),u=B-e.scaled(m),r=(H-u)*reciprocal(Poly(1)+u.scaled(m));
    Poly z=r.scaled(-m);
    Poly z0=Poly::at(one/2)+z*(Poly(1)/3+z*(Poly::at(one/4)+z/5));
    return (r*u+r*r*z0+A+Poly(1)-e+u/500).lo()>0;
}
void height(const Bounds& j,bool contact,Z M,const Poly& energy){
    ensure(j.M>=2*one && j.M<=273*one/32,"peak range");
    if(contact){
        ensure(j.M==273*one/32||atom(j.M).lo()-j.M-one>energy.hi(),"energy to peak");
    }else ensure(j.M>=min(M,273*one/32),"peak cap");
    ensure(j.Lx>=one && j.Lx<=76*one && j.Lx%one==0,"height row");
    Z r=j.Lx/128,p=r,total=0;
    for(int n=2;n<=64;++n){p=mul(p,r);total+=p/n;}
    ensure(16384*total>min(5028*one,max(4*one,atom(j.M).hi()-j.M-one)),"height inequality");
}
Z log_upper(Z Y){
    Z target=one+256*atom(Y).hi();
    Z lo=0,hi=11*one/8;
    for(int n=0;n<30;++n){
        Z mid=(lo+hi)/2;
        if(atom(mid).lo()>target)hi=mid;else lo=mid;
    }
    ensure(atom(hi).lo()>target,"log");
    return hi;
}
bool reached(const State& s,Z Y,const Bounds& j,const Poly& gamma){
    Z x=s.x.hi(),y=s.y.lo(),z=j.Lx/128;
    // A sharper enclosure may already be above the suggested target.
    if(Y>ceiling)return false;
    if(y>=Y)return true;
    if(x>=y)return false;
    Z d=y-x,v=mul(d,gamma.lo());
    Z gain=mul(mul(d,v),one/2+v/6);
    Z cost=up(z,Y-y)+up(one-z,log_upper(Y));
    if(gain>cost)return true;
    // Keep the lower endpoint in the primitive when needed.
    // log(1+256 exp(y)) >= 85 exp(y) if 256 exp(y) <= 2.
    Poly e=atom(y);
    return 256*e.hi()<=2*one && gain+mul(one-z,85*max(Z(0),e.lo()))>cost;
}
bool speed(const State& s,const Bounds& j,const Poly& gamma){
    Z b=j.b,Y=j.Y,H=s.H.hi();
    if(!(b>=-28*one&&b<Y&&Y<ceiling&&H<=126*one))return false;
    Poly k=atom(b)*32768,E=atom(j.M).scaled(2*L);
    Z r=k.lo()-H,D=one+ceil_div(k.hi(),128);
    if(r<=0 || mul(r,r)<=up(D,E.hi()))return false;
    Z d=j.M-b;
    Z rate=140*gamma.hi(),P2=ceil_div(up(d,d),2),rise2=mul(Y-b,Y-b);
    Z cost=up(rate,P2+ceil_div(139*d,100));
    if(mul(rise2,E.lo())>up(up(cost,cost),D))return true;
    Z fast=up(up(rate,P2),D);
    return mul(rise2,mul(r,r)-up(D,E.hi()))>up(fast,fast);
}
bool rising(const State& s,const Poly& ceiling_x){
    if(s.x.lo()<=2*one || s.y.hi()>=-10*one)return false;
    Poly v=velocity(s);
    return v.lo()>0 && (s.x-ceiling_x+v*v/88).lo()>0;
}
Poly line(const Poly& H){
    return (H+Poly(6015575)/1000000)*(Poly(746365)/1000000)-Poly(9278201)/1000000;
}
Poly actual(Poly t,bool pair){
    if(pair)t=t+Poly(8)/10000;
    t.grow(upper(pair?8005:5,10000000));
    return t;
}
struct Line {Z slope,offset;};
array<Line,4> lines(bool pair){
    return {{{one/2,one/128},{3*one/4,0},{pair?11*one/8:5*one/4,0},{7*one/4,one/64}}};
}
bool high(const Poly& H,const Poly& t,bool pair){
    Poly v=actual(t,pair);
    for(auto a:lines(pair))
        if((H-v.scaled(a.slope)+Poly::at(a.offset)).lo()<=limit)return false;
    return true;
}
bool downhill(const Poly& H,const Poly& t,const Poly& a,const Poly& b,bool pair){
    Poly v=actual(t,pair),dh=a-H,dv=b-t;
    dv.grow(ceil_div(dh.norm()*(pair?4600018:18),100000000));
    for(auto old:lines(pair)){
        bool proved=false;
        for(auto out:lines(pair)){
            Poly shift=v.scaled(old.slope-out.slope)+Poly::at(out.offset-old.offset);
            if(shift.hi()<0 || (dh-dv.scaled(out.slope)+shift).hi()<0){proved=true;break;}
        }
        if(!proved)return false;
    }
    return true;
}
bool mark(int code,bool pair,bool section,State p,const Poly& A,const Poly& B,Z low,Z hi){
    Z d=(p.x+Poly(1)).norm();
    if(!(d<lower(7,100) && p.H.lo()>-8*one && p.H.hi()< -4*one &&
          p.y.lo()>upper(-1289,100)&&p.y.hi()<lower(-711,100)))return false;
    p.H.grow(d);p.y.grow(d);
    Poly a=p.H,b=p.y-line(a);
    if(!(a.lo()>-7*one && a.hi()<-9*one/2 && b.lo()>-2*one && b.hi()<one/2))return false;
    if(!section){
        if(A.hi()>cap || code!=11 || pair)return false;
        Poly v=actual(b,false);
        for(auto t:lines(false))
            if((a-v.scaled(t.slope)+Poly::at(t.offset)).hi()<=limit)return true;
        return false;
    }
    if(code==11)return low-d>0 && hi+d<33*one/2 &&
         a.lo()>=upper(-60755,10000) && a.hi()<=lower(-59556,10000) && b.norm()<=lower(1599,100000);
    return code==12 && downhill(A,B,a,b,pair);
}
bool terminal(int code,bool pair,bool section,bool contact,const Poly&A,const Poly&B,
        const Poly&gamma,const State& s,const Bounds&j,Z lo,Z hi){
    if(code==1){
        if(section)return high(A,B,pair);
        if(contact)return false;
        Poly e=exponential(A),k=exponential(B)*32768;
        return A.lo()>=273*one/32 || (k+e.scaled(m)).lo()>128*one ||
            (k+e*128).hi()<128*one || (k*(force((A-B)*gamma)+Poly::at(m))+e).hi()<one;
    }
    if(code==2){
        if(contact)return gain(A,B,s.H);
        return section?s.x.lo()>cap:(s.x-A).lo()>0;
    }
    if(code==4)return s.y.lo()>=ceiling;
    if(code==9)return contact && s.x.lo()>0 && (exponential(s.x)-s.x-Poly(1)-initial(A,B)).lo()>0;
    if(code==10)return !contact && (section||A.hi()<=cap) && s.y.hi()<-28*one;
    if(code==11||code==12){
        if(contact)return false;
        if(code==12&&!section)return A.hi()<=cap && rising(s,A);
        return mark(code,pair,section,s,A,B,lo,hi);
    }
    if(code==13)return section && rising(s,Poly::at(cap));
    if(code==14){
        if(section||contact||s.y.hi()>=-28*one||A.hi()<=cap)return false;
        Poly e=exponential(s.x),X=s.H-e.scaled(m),z=X.scaled(m);
        Poly phi=X*X*(Poly::at(one/2)-z/3+(z*z).scaled(one/4)-z*z*(z/5));
        return (e-s.x+phi-Poly(26)/100+A-exponential(A)).lo()>0;
    }
    if(code==3||code==5||code==6||code==8){
        height(j,contact,section?cap:A.hi(),contact?initial(A,B):Poly());
        if(code==3)return s.H.lo()>128*one || s.H.hi()<=-j.Lx;
        if(code==8)return reached(s,ceiling,j,gamma);
        auto certify=[&](const Bounds& test){
            return speed(s,test,gamma) &&
                (code==5?s.y.lo()>=test.Y:reached(s,test.Y,test,gamma));
        };
        if(certify(j))return true;
        for(Z t=one>>24;t<=one/64;t*=2){
            Bounds alt=j;
            alt.b+=t;
            if(certify(alt))return true;
            alt.Y+=2*t;
            if(certify(alt))return true;
        }
        return false;
    }
    return false;
}
}
