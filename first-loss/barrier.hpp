#pragma once
#include "step.hpp"
inline int barrier(const Box&w,double M){
    double yl=w.y.lo();
    if(yl>-4.75)return 4;
    double x=w.x.hi();
    if(x>yl)return 0;
    double H=w.H.hi(),L=w.H.lo();
    auto beyond=[&](double b,double B){
        if(yl>=b)return true;
        double gap=min(160.,yl-x);
        double a=b-yl;
        return gap>20.1&&gap*gap>401+23*(B+a*max(0.,1.06*a-L+.01));
    };
    if(M<=4.5&&H<=8 &&beyond(-6.25,52))return 5;
    if(M<=5.5&&H<=18&&beyond(-5.75,77))return 6;
    if(M<=6.5&&H<=40&&beyond(-5.25,110))return 7;
    if(beyond(-4.75,150))return 8;
    return 0;
}
