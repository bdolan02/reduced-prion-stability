#pragma once
#include "advance.hpp"
inline int barrier(const Box&w,double M,int band){
    double yl=w.y.lo();
    if(yl>-4.75)return 4;
    double x=w.x.hi();
    if(x>yl)return 0;
    double H=w.H.hi(),L=w.H.lo();
    if(!(abs(yl)<10000&&abs(x)<10000&&abs(L)<10000))return 0;
    constexpr int C[]={25,27,29,31,34,38,42};
    constexpr double J[]={1.13,1.22,1.32,1.44,1.58,1.75,2.};
    auto beyond=[&](double b,double B){
        if(yl>=b)return true;
        double gap=min(240.,yl-x);
        double a=b-yl;
        return gap>20.1&&gap*gap>401+C[band]*(B+a*max(0.,J[band]*a-L+.01));
    };
    if(M<=4.5&&H<=8 &&beyond(-6.25,52))return 5;
    if(M<=5.5&&H<=18&&beyond(-5.75,77))return 6;
    if(M<=6.5&&H<=40&&beyond(-5.25,110))return 7;
    if(beyond(-4.75,150))return 8;
    return 0;
}
