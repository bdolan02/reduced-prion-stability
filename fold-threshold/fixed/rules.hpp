#pragma once
#include "flow.hpp"
namespace rules{
using namespace flow;
constexpr Z cap=95*one/32,limit=-31*one/8,ceiling=-79*one/16;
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
    Z lo=0,hi=17*one/16;
    for(int n=0;n<26;++n){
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
    if(!(b>=-20*one&&b<Y&&Y<ceiling&&H<=126*one))return false;
    Poly k=atom(b)*32768,E=atom(j.M).scaled(2*L);
    Z r=k.lo()-H,D=one+ceil_div(k.hi(),128);
    if(r<=0 || mul(r,r)<=up(D,E.hi()))return false;
    Z d=j.M-b;
    Z cost=up(132*gamma.hi(),ceil_div(up(d,d),2)+ceil_div(139*d,100));
    return mul(mul(Y-b,Y-b),E.lo())>up(up(cost,cost),D);
}
bool rising(const State& s,const Poly& ceiling_x){
    if(s.x.lo()<=2*one || s.y.hi()>=-19*one/2)return false;
    Poly v=velocity(s);
    return v.lo()>0 && (s.x-ceiling_x+v*v/52).lo()>0;
}
Poly line(const Poly& H){return (H*52-Poly(7396495)/10000)/100;}
Poly offset(Poly t){t.grow(upper(8,100000));return t;}
Poly cost(Poly v){
    v=v-Poly::at(one/64);
    if(v.hi()<=0)return Poly();
    if(v.lo()>=0)return v*v*128;
    Z z=up(v.hi(),v.hi())*64;
    Poly p=Poly::at(z);p.grow(z);return p;
}
bool high(const Poly& H,const Poly& t){
    Poly v=offset(t),z=H-v*v*6-cost(v);
    return (z-v*13/4).lo()>limit && (z-v*5).lo()>limit;
}
bool downhill(const Poly& H,const Poly& t,const Poly& a,const Poly& b){
    Poly v=offset(t),w=offset(b),dh=a-H,dv=b-t;
    if(!(max(H.hi(),a.hi())<=lower(-408,100)||min(H.lo(),a.lo())>=upper(-402,100)))
        dv.grow(min(upper(16,100000),ceil_div(11*dh.norm(),1000)));
    Poly term=dh-(v+w)*dv*6+cost(v)-cost(w);
    auto branch=[&](int s){
        for(int t1:{13,20})if((term+(v*(s-t1)-dv*t1)/4).hi()<0)return true;
        return false;
    };
    return (v.lo()>0||branch(13)) && (v.hi()<0||branch(20));
}
bool mark(int code,bool section,State p,const Poly& A,const Poly& B,const Poly& Q,Z low,Z hi){
    Z d=(p.x+Poly(1)).norm();
    if(!(d<lower(7,100) && p.H.lo()>-6*one && p.H.hi()< -2*one &&
          p.y.lo()>upper(-129,10)&&p.y.hi()<lower(-71,10)))return false;
    p.H.grow(d);p.y.grow(d);
    Poly a=p.H,b=p.y-line(a);
    if(!(a.lo()>-21*one/4 && a.hi()<-5*one/2 && b.lo()>-3*one/4 && b.hi()<one/4))return false;
    if(!section){
        Poly v=offset(b);
        return A.hi()<=cap && min((a-v*13/4).hi(),(a-v*5).hi())<limit;
    }
    if(code==11)return low-d>0 && hi+d<55*one/4 && Q.lo()>=525*one/16 &&
         a.lo()>=upper(-408,100) && a.hi()<=lower(-402,100) && offset(b).norm()<=lower(8,1000);
    return code==12 && downhill(A,B,a,b);
}
bool terminal(int code,int phase,bool section,bool contact,const Poly&A,const Poly&B,
        const Poly&Q,const Poly&gamma,const State& s,const Bounds&j,Z lo,Z hi){
    if(code==1){
        if(section)return high(A,B);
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
    if(code==10)return !contact && (section||A.hi()<=3*one) && s.y.hi()<-18*one;
    if(code==11||code==12){
        if(!phase||contact)return false;
        if(code==12&&!section)return A.hi()<=3*one && rising(s,A);
        return mark(code,section,s,A,B,Q,lo,hi);
    }
    if(code==13)return section && rising(s,Poly::at(cap));
    if(code==14)return section && Q.lo()>upper(3315065,100000);
    if(code==3||code==5||code==6||code==8){
        height(j,contact,section?cap:A.hi(),contact?initial(A,B):Poly());
        if(code==3)return s.H.lo()>128*one || s.H.hi()<=-j.Lx;
        if(code==8)return reached(s,ceiling,j,gamma);
        auto certify=[&](const Bounds& test){
            return speed(s,test,gamma) &&
                (code==5?s.y.lo()>=test.Y:reached(s,test.Y,test,gamma));
        };
        if(certify(j))return true;
        // Integer and floating enclosures can prefer different witnessing levels.
        // Retest every inequality with the new pair. M and Lx are unchanged.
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
