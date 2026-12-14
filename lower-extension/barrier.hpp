#pragma once
#include "advance.hpp"
#include "levels.hpp"

inline int barrier(const Box&w,double M,int band){
    double yl=w.y.lo();
    if(yl>-4.75)return 4;
    double x=w.x.hi(),H=w.H.hi(),L=w.H.lo();
    if(!(abs(yl)<10000&&abs(x)<10000&&abs(L)<10000))return 0;
    constexpr int C[]={48,56,66,74};
    constexpr double J[]={2.25,2.625,3.1875,3.5625};
    auto beyond=[&](double b,double B){
        if(x>yl)return false;
        double gap=min(360.,yl-x);
        double a=b-yl;
        double P=max(0.,.01-L)+max(0.,J[band]*a-L+.01);
        return a>0&&gap>20.1&&gap*gap>401+C[band]*(B+.5*a*P);
    };
    int i=0,j=0;
    while(i<17&&M>2+.5*i)++i;
    while(j<19&&H>heights[j])++j;
    if(i<17&&j<19){
        int n=levels[i][j];
        if(-320<=n&&n<-76){
            double target=n/16.;
            if(yl>=target)return 5;
            if(beyond(target,costs[n+320]))return 6;
        }
    }
    if(beyond(-4.75,150))return 8;
    return 0;
}
