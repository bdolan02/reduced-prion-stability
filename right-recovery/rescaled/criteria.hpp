#pragma once
#include "dynamics.hpp"

// Choose a dyadic upper bound by testing f on a nested sequence of points.
inline double bound_from_energy(double energy){
    if(!(energy>0&&energy<5028))return 8.53125;
    double low=2.,high=8.53125;
    for(int i=0;i<10;++i){
        double b=.5*(low+high);
        if((exp_point(b)-Model(b)-Model(1)).lo()>energy)high=b;
        else low=b;
    }
    return high;
}

struct Tests{
    static constexpr double ceiling=-4.5;
    double top,gl,gu,Z;
    Model coefficient;
    Tests(double peak,const Model& gamma){
        top=max(2.,peak);
        gl=gamma.lo(); gu=gamma.hi();
        need(top<=8.53125 && gl>.00213 && gl<=gu && gu<.0025);
        Model E=exp_point(top);
        coefficient=E*(2*ell);
        double energy=max(4.,(E-Model(top)-Model(1)).hi());
        Z=76;
        int candidate=int(ceil(sqrt(2*energy)));
        if(candidate>=1 && candidate<76 && candidate*candidate*.5>energy)Z=candidate;
    }
    // For u=256 exp(Y), log(1+u) <= u(2+u)/(2+2u).
    // Multiply this comparison by 2+2u before evaluating its sign.
    bool enough(double x,double y,double Y) const {
        if(!(x<y && y<Y))return false;
        Model d=Model(y)-Model(x),q=d*gl,u=exp_point(Y)*256.;
        Model gain=q*d*(Model(.5)+q/6);
        Model part=gain-(Model(Y)-Model(y))*(Z*m);
        if(part.hi()<=0)return false;
        if((part-Model(1-Z*m)*(11./8)).lo()>0)return true;
        return (part*(Model(2)+u*2)-u*(Model(2)+u)*(1-Z*m)).lo()>0;
    }
    // Heuristic choice of floor and target. A positive certificate is needed
    // separately for both speed comparisons.
    double fast(double H,double k0) const {
        double b=ceil(log((k0+12.)/32768.)*256)/256;
        if(!(b>=-28 && b<ceiling))return 1;
        Model k=exp_point(b)*32768.,D=Model(1)+k*m;
        if(k.lo()<=H)return 1;
        Model r=k-Model(H),v=r*r-D*coefficient;
        if(v.lo()<=0)return 1;
        Model d=Model(top)-Model(b);
        Model cost=D*Model(gu)*70.*d*d;
        double Y=ceil(4096.*(b+cost.hi()/sqrt(v.lo())+.000001))/4096.;
        if(!(Y>b && Y<ceiling))return 1;
        Model rise=Model(Y)-Model(b);
        if((rise*rise*v-cost*cost).lo()>0)return Y;
        return 1;
    }
    double target(double H) const {
        if(!(H>-76 && H<=126))return 1;
        double r=coefficient.hi()/256;
        double k0=H+r+sqrt(r*r+(1+m*H)*coefficient.hi());
        const double quick=fast(H,k0);
        double b=max(-28.,ceil(1024.*log(max(1e-6,k0+.0001)/32768.))/1024.);
        if(!(b>=-28 && b<ceiling))return quick;
        Model k=exp_point(b)*32768.,D=Model(1)+k*m;
        if(k.lo()<=H)return quick;
        Model diff=k-Model(H);
        if((diff*diff-D*coefficient).lo()<=0)return quick;
        Model d=Model(top)-Model(b);
        Model cost=(d*d*.5+d*(89./64))*Model(gu)*140.;
        double Y=b+cost.hi()*sqrt(D.hi()/coefficient.lo())+.00001;
        if(!(b<Y && Y<ceiling))return quick;
        Model rise=Model(Y)-Model(b);
        if((rise*rise*coefficient-cost*cost*D).lo()<=0)return quick;
        return min(Y,quick);
    }
    int rule(const Point& p) const {
        const double x=p.x.hi(),y=p.y.lo(),h=p.H.hi();
        if(p.H.lo()>128||h<=-Z)return 3;
        if(y>=ceiling)return 4;
        need(abs(x)<10000 && abs(y)<10000 && abs(h)<10000);
        if(x>=y && y < -28)return 0;
        const double Y=target(h);
        if(Y<0){
            if(y>=Y)return 5;
            if(enough(x,y,Y))return 6;
        }
        if(enough(x,y,ceiling))return 8;
        return 0;
    }
};
