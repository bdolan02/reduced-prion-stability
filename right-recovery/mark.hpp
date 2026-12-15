#pragma once
#include "dynamic.hpp"
#include <iostream>
constexpr double CAP=3.375, LIMIT=-5.;
constexpr double HLEFT=-7, HRIGHT=-4.5;
constexpr double TLOW=-2., THIGH=.5;
T velocity(const Box&w){
    T k=ex(w.y)*32768.;
    return (k-w.H+ex(w.x)*m)*inv(T(1)+k*m);
}
bool nearpeak(const Box&w,const T&A){
    if(w.x.lo()<=2 || w.y.hi()>=-10)return false;
    T v=velocity(w);
    return v.lo()>0 && (w.x-A+(v*v).div(88)).lo()>0;
}
T relative(const T&H,const T&Y){
    return Y+T(9278201).div(1000000)-((H+T(6015575).div(1000000))*746365.).div(1000000);
}
bool inside(const T&H,const T&t){
    return H.lo()>HLEFT && H.hi()<HRIGHT && t.lo()>TLOW && t.hi()<THIGH;
}
bool to_mark(Box &a){
    if((a.x+T(1)).norm()>.31)return false;
    for(int i=0;i<3;i++){
        T p=velocity(a);
        if(p.lo()<2)return false;
        T t=-(a.x+T(1))*inv(p);
        // Select a polynomial time, with no claim that this is the root.
        // The state keeps all its remainders. A residual test follows.
        t.r=0;
        if(t.norm()>.1)return false;
        step(a,.25,1,&t);
        if((a.x+T(1)).norm()<1e-7)break;
    }
    double d=(a.x+T(1)).norm();
    if(!(d<.0699&&a.H.lo()>-8&&a.H.hi()<-4&&a.y.lo()>-12.89&&a.y.hi()<-7.11))return false;
    // Projection to x=-1 by a short segment with x'>3.9, |H'|<1, |y'|<3.5.
    a.H.inflate(d);a.y.inflate(d);a.x=T(-1);
    timebound=up(timebound+d);
    timelower=nextafter(timelower-d,-1e100);
    return true;
}
bool transfer(Box a){
    if(!to_mark(a))return false;
    T t=relative(a.H,a.y);
    // Use v>=t-.000002 in all four affine branches.
    return inside(a.H,t) && ((a.H-t*.75).hi()<LIMIT-.000004||(a.H-t*1.25).hi()<LIMIT-.000004
            ||(a.H-t*.5+T(1./128)).hi()<LIMIT-.000004||(a.H-t*1.75+T(1./64)).hi()<LIMIT-.000004);
}
bool trigger(Box a,uint64_t& steps){
    reset_clock();
    for(int i=0;i<150;i++){
        if(++steps>100000000)throw runtime_error("root effort limit");
        step(a,.33,-1);
        if(a.x.c[0]<-.802)return transfer(a);
    }
    return false;
}
