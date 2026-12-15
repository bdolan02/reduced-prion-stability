#pragma once
#include "proposal-flow.hpp"
// Scalar endpoint calculations for nonnegative quantities.
inline double dn(double u){return nextafter(u,0.);}
inline double up(double u){return nextafter(u,numeric_limits<double>::infinity());}
struct Band{double g,a,w,q,j,o,lvl,top,rate;};
constexpr Band listB[]={
    {.0025,.005,.655,.28,5.7,1.015,14.9,-4.,141},
    {.005,.01,.70,.37,5.3,1.027,12.6,-3.375,156},
    {.01,.02,.76,.47,4.8,1.050,10.1,-2.375,191},
    {.02,.05,.855,.59,4.,1.108,6.5,-.125,372}
};
int band;
Band row;
struct Criteria{
    double M,g,ceiling,z,speed,EMlow,EMhigh;
    double floorY,limitY,mU,capW,lag;
    Criteria(double M0,double W){
        mU=min(1.,m*(sqrt(2*W)+m))+.000001;

        M=max(2.,M0);
        g=exponent().lo();lag=log1p(mU)/g+.0001;
        double a=exponent().hi();
        ck(.00249<g&&g<=a&&a<.050001&&M>=2&&M<=8.53125);
        ceiling=row.top;
        constexpr int cutoff[]={3,5,6,8,10,13,17,21,27,33,42,52,63,76,76};
        int i=0;while(M>2+i*.5)i++;
        ck(i<=14);
        z=cutoff[i]/128.;
        speed=up(row.rate*a);
        capW=W;double r=W;
        double aa=0,bb=z;
        for(int i=0;i<20;i++){
            double v=(aa+bb)*.5;
            if(-v-log1p(-v)>m*m*r)bb=v;else aa=v;
        }
        z=bb+.00001;
        double b=log(mU/256.)+.0001;
        double t=min(-.1,b+6.);
        for(int i=0;i<16;i++){
            double v=(b+t)*.5;
            if(256*exp(v)>expm1(a*(M-v))*(1+mU)+mU)t=v;else b=v;
        }
        floorY=t;
        limitY=M-t+expm1(-a*(M-t))/a+log1p(256*exp(t))+mU*log1p(exp(-t)/256)+.0001;
        T E=ex0(M);
        EMlow=dn((2*l)*E.lo());EMhigh=up((2*l)*E.hi());
    }
    bool sufficient(double b,double Y,double h){
        if(!(-28<=b&&b<Y&&Y<ceiling&&h<=126)) return false;
        T k=ex0(b)*32768.;
        double D=up(1+up(k.hi()*m));
        if(!(k.lo()>h))return false;
        double r=dn(k.lo()-h);
        if(!(dn(r*r)>up(D*EMhigh)))return false;
        double d=up(M-b),rise=dn(Y-b);
        double need=up(speed*up(up(d*d)*.5+up(1.3901*d)));
        return dn(dn(rise*rise)*EMlow)>up(up(need*need)*D);
    }
    // A faster passage test with a positive speed floor.
    double quick(double h,double k0){
        const double b=log((k0+13.)/32768.);
        if(!(b>=-28&&b<ceiling))return 1;
        T k=ex0(b)*32768.;
        double D=up(1+up(k.hi()*m));
        if(!(k.lo()>h))return 1;
        double v=dn(k.lo()-h);
        if(!(dn(v*v)>up(D*EMhigh)))return 1;
        double w=dn(dn(v*v)-up(D*EMhigh));
        double d=up(M-b);
        double cost=up(up(speed*up(d*d))*D)*.5;
        double Y=b+cost/sqrt(w)+1e-5;
        if(!(Y<ceiling && Y>b))return 1;
        double rise=dn(Y-b);
        hints::floor_level=b;return dn(dn(rise*rise)*w)>up(cost*cost)?Y:1;
    }
    // The proposals made with sqrt and log have no force until sufficient() succeeds.
    double goal(double h){
        if(!(h> -76&&h<=126))return 1;
        double slope=EMhigh/256;
        double k=h+slope+sqrt(slope*slope+EMhigh*(1+m*h));
        double fast=quick(h,k);
        double b=max(-28.,log(max(k+1e-6,1e-10)/32768.));
        if(!(b>=-28&&b<ceiling))return fast;
        double d=M-b;
        double Y=b+speed*d*(d/2+1.3902)*sqrt((1+m*32768*ex0(b).hi())/EMlow)+1e-6;
        if(Y<fast&&sufficient(b,Y,h)){hints::floor_level=b;return Y;}return fast;
    }
    int barrier(const Box&w){
        // Reaching the local height bound or the speed criterion rules out the box.
        double yl=w.y.lo(),H=w.H.hi();
        if(w.H.lo()>128||H<=-128*z)return 3;
        if(H<0){
            double xup=w.x.hi(),xlo=w.x.lo();
            double v=-H;
            if(xup<0){
                double f=exp(xup)-1-xup;
                v+=m*(1+f+m*H*xup-m*m*(exp(xup)-1));
            }
            if(v>=76)return 3;
            double need=xlo>=0?exp(xlo)-1-xlo:0;
            if(-128*v-16384*log1p(-m*v)+need>capW+.0001)return 3;
            double d=H*H,p=d*.5;
            for(int n=3;n<=12;n++){d*=(-m*H); p+=d/n;}
            if(p>exp(M)-M-1+.001)return 3;
        }
        if(yl>=ceiling ||(w.x-w.y).lo()>lag)return 4;
        if(yl>-32.){
            double d=yl-w.x.hi(),s=w.x.lo()-w.y.hi();
            if(d>0 || yl>=floorY){
                double d0=d>0?-d:max(s,0.);
                if(d0+expm1(-d0*g)/g>limitY-log1p(256*exp(yl))+z*log1p(exp(-yl)/256))return 9;
            }
        }
        double x=w.x.hi();
        ck(abs(x)<10000&&abs(yl)<10000&&abs(H)<10000);
        auto beyond=[&](double b){
            if(!(x<yl&&yl<b))return false;
            double d=dn(yl-x),v=dn(d*g);
            double gain=dn(dn(v*d)*dn(.5+dn(v/6)));
            if(!(gain>z*(b-yl))) return false;
            double D=up(1+256*ex0(b).hi());
            double cost=log(D)+1e-7;
            if(!(cost>0&&cost<1&&ex0(cost).lo()>D))cost=6.;
            return gain>up(up(z*up(b-yl))+up((1-z)*cost));
        };
        if(x>=yl&&yl< -28)return 0;
        double b=goal(H);hints::target=b;
        if(b<0){
            if(yl>=b)return 5;
            if(b<-4.5&&beyond(b))return 6;
        }
        if(beyond(ceiling))return 8;
        return 0;
    }
};
