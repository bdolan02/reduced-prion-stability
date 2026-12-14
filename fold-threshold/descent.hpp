#pragma once
#include "mark.hpp"
// H and t=y-ell(H) on x=-1. Use only the error bound and the secants of Y.
T penalty(const T& v){
    T w=v-T(1./64);
    if(w.hi()<=0)return T();
    if(w.lo()>=0)return w*w*128.;
    double b=up(up(w.hi()*w.hi())*64.);
    T p(b);p.inflate(b);return p;
}
T actual(const T&t){T v=t;v.inflate(.000081);return v;}
bool too_high(const T&H,const T&t){
    T v=actual(t),b=H-(v*v)*6.-penalty(v);
    return (b-v*3.25).lo()>LIMIT && (b-v*5.).lo()>LIMIT;
}
int decrease(const T&H,const T&t,const Box&p){
    T a=p.H,b=relative(a,p.y);
    if(!inside(a,b))return 0;
    if(timelower>0 && timebound<13.75 && parameter.lo()>32.8125 &&
          a.lo()>-4.07999 && a.hi()<-4.02001 && b.norm()<.00791)return 11;
    T dh=a-H,dv=b-t;
    if(!((H.hi()<-4.08001&&a.hi()<-4.08001)||(H.lo()>-4.01999&&a.lo()>-4.01999)))
        dv.inflate(min(.000161,.0111*dh.norm()+tiny));
    T v=actual(t),w=actual(b);
    // Compare both piecewise-linear branches, contracting the change of slope.
    T other=dh-(w+v)*dv*6.+penalty(v)-penalty(w);
    auto better=[&](double s){
        double u=(s==5.?3.25:5.);
        return (other-dv*s).hi()<0 || (other-dv*u+v*(s-u)).hi()<0;
    };
    if((v.lo()>0||better(3.25))&&(v.hi()<0||better(5.)))return 12;
    return 0;
}
T initial_y(const T&H,const T&t){
    return t-T(9502495).div(1000000)+((H+T(81).div(20))*13.).div(25);
}
