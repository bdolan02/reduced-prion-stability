#pragma once
#include "dynamic.hpp"
#include <iostream>
constexpr double CAP=2.96875, LIMIT=-3.875;
constexpr double HLEFT=-5.25, HRIGHT=-2.5;
constexpr double TLOW=-.75, THIGH=.25;
T velocity(const Box&w){
    T k=ex(w.y)*32768.;
    return (k-w.H+ex(w.x)*m)*inv(T(1)+k*m);
}
bool nearpeak(const Box&w,const T&A){
    if(w.x.lo()<=2 || w.y.hi()>=-9.5)return false;
    T v=velocity(w);
    return v.lo()>0 && (w.x-A+(v*v).div(52)).lo()>0;
}
T relative(const T&H,const T&Y){
    return Y+T(9502495).div(1000000)-((H+T(81).div(20))*13.).div(25);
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
    if(!(d<.0699&&a.H.lo()>-6&&a.H.hi()<-2&&a.y.lo()>-12.89&&a.y.hi()<-7.11))return false;
    // Projection to x=-1 by a short segment with x'>1.8, |H'|<.8, |y'|<1.4.
    a.H.inflate(d);a.y.inflate(d);a.x=T(-1);
    timebound=up(timebound+d);
    timelower=nextafter(timelower-d,-1e100);
    return true;
}
bool trigger(Box a,uint64_t& steps){
    reset_clock();
    for(int i=0;i<150;i++){
        if(++steps>100000000)throw runtime_error("root effort limit");
        step(a,.33,-1);
        if(a.x.c[0]<-.802){
            if(!to_mark(a))return false;
            T t=relative(a.H,a.y);
            // For all v>=t-.00008, min(H-3.25v,H-5v) is at most either bound.
            return inside(a.H,t) && ((a.H-t*3.25).hi()<LIMIT-.00027||(a.H-t*5.).hi()<LIMIT-.00041);
        }
    }
    return false;
}
