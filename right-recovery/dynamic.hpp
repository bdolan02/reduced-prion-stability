#pragma once
#include "advance.hpp"
// Scalar endpoint calculations for nonnegative quantities.
inline double dn(double u){return nextafter(u,0.);}
inline double up(double u){return nextafter(u,numeric_limits<double>::infinity());}
inline double peak_upper(double energy){
    if(!(0<energy&&energy<5028))return 8.53125;
    double z=8.53125;
    for(int j=0;j<4;j++){
        double v=energy+1+z;
        if(!(v>0&&v<5100))break;
        double b=max(2.,log(v)+1e-6);
        if(!(b<z&&ex0(b).lo()>up(up(energy+1)+z)))break;
        z=b;
    }
    return z;
}
struct Criteria{
    double M,g,ceiling,z,speed,EMlow,EMhigh;
    Criteria(double M0){
        M=max(2.,M0);
        g=exponent().lo();
        double a=exponent().hi();
        ck(.00213<g&&g<=a&&a<.00214&&M>=2&&M<=8.53125);
        ceiling=-4.5;
        constexpr int cutoff[]={3,5,6,8,10,13,17,21,27,33,42,52,63,76,76};
        int i=0;while(M>2+i*.5)i++;
        ck(i<=14);
        z=cutoff[i]/128.;
        speed=up(140*a);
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
        return dn(dn(rise*rise)*w)>up(cost*cost)?Y:1;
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
        return Y<fast&&sufficient(b,Y,h)?Y:fast;
    }
    int barrier(const Box&w){
        // Reaching the local height bound or the speed criterion rules out the box.
        double yl=w.y.lo(),H=w.H.hi();
        if(w.H.lo()>128||H<=-128*z)return 3;
        if(yl>=ceiling)return 4;
        double x=w.x.hi();
        ck(abs(x)<10000&&abs(yl)<10000&&abs(H)<10000);
        auto beyond=[&](double b){
            if(!(x<yl&&yl<b))return false;
            double d=dn(yl-x),v=dn(d*g);
            double gain=dn(dn(v*d)*dn(.5+dn(v/6)));
            if(!(gain>z*(b-yl))) return false;
            double D=up(1+256*ex0(b).hi());
            double cost=log(D)+1e-7;
            if(!(cost>0&&cost<1&&ex0(cost).lo()>D))cost=11./8;
            return gain>up(up(z*up(b-yl))+up((1-z)*cost));
        };
        if(x>=yl&&yl< -28)return 0;
        double b=goal(H);
        if(b<0){
            if(yl>=b)return 5;
            if(beyond(b))return 6;
        }
        if(beyond(ceiling))return 8;
        return 0;
    }
};
