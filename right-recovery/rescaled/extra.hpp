#pragma once
#include "criteria.hpp"
constexpr double Mlimit=3.375;
constexpr double Slimit=-5.;
inline Model line(const Model& h){
    return ((h+Model(6015575)/1000000)*746365.-Model(9278201))/1000000;
}
inline bool near_peak(const Point& p,const Model& bound){
    if(!(p.x.lo()>2. && p.y.hi()<-10.))return false;
    Model K=exp_jet(p.y)*32768.;
    Model V=K-p.H+exp_jet(p.x)*m;
    Model D=Model(1)+K*m;
    return V.lo()>0 && ((p.x-bound)*88.*D*D+V*V).lo()>0;
}
bool project(Point& p,const Model& gamma,Model& elapsed){
    for(int i=0;i<5;++i){
        Model residual=p.x+Model(1);
        if(residual.sup()<1e-8)break;
        if(residual.sup()>.38)return false;
        double estimate=32768*exp_jet(p.y).v[0]+m*exp_jet(p.x).v[0]-p.H.v[0];
        if(!(estimate>2.))return false;
        // An arbitrary signed polynomial time. Only the new x residual is used.
        Model h=residual*(-1/estimate);
        h.err=0;
        if(h.sup()>.12)return false;
        transport(p,gamma,elapsed,0,&h);
    }
    double width=(p.x+Model(1)).sup();
    if(width>=.0625 || p.y.lo()<=-12.875 || p.y.hi()>=-7.125 ||
       p.H.lo()<=-8. || p.H.hi()>=-4.)return false;
    p.x=Model(-1);p.H.grow(width);p.y.grow(width);elapsed.grow(width);
    return true;
}
bool interior(const Point& p){
    Model t=p.y-line(p.H);
    return p.H.lo()>-7 && p.H.hi()<-4.5 && t.lo()>-2 && t.hi()<.5;
}
#ifdef PAIR_TEST
// PAIR.md uses v-psi(h) with the clipped graph in [-.0016,0].
Model offset(Model t){return (t+Model(.0008)).grow(.000801);}
const double slopes[]={.5,.75,1.375,1.75};
#else
Model offset(Model t){return t.grow(.000000501);}
const double slopes[]={.5,.75,1.25,1.75};
#endif
const double bias[]={1./128,0.,0.,1./64};
bool transfer(Point p,const Model& gamma,Model elapsed){
    if(!project(p,gamma,elapsed)||!interior(p))return false;
    Model v=offset(p.y-line(p.H));
    for(int i=0;i<4;++i)
        if((p.H+Model(bias[i])-v*slopes[i]).hi()<Slimit)return true;
    return false;
}
bool launch(Point p,const Model& gamma,uint64_t& calls){
    Model elapsed;
    for(int i=0;i<125;++i){
        if(++calls>100000000)throw runtime_error("effort limit");
        transport(p,gamma,elapsed,-1);
        if(p.x.v[0]<-.816)return transfer(p,gamma,elapsed);
    }
    return false;
}
bool above(const Model& H,const Model& t){
    Model v=offset(t);
    for(int i=0;i<4;++i)
        if((H+Model(bias[i])-v*slopes[i]).lo()<=Slimit)return false;
    return true;
}
int smaller(const Point& p,const Model& elapsed,const Model& H,const Model& t){
    if(!interior(p))return 0;
    Model u=p.y-line(p.H);
    if(elapsed.lo()>0 && elapsed.hi()<16.5 &&
       (p.H+Model(6015575)/1000000).sup()<.05999 && u.sup()<.01599)return 11;
    Model v=offset(t),w=offset(u),delta=p.H-H;
    for(int i=0;i<4;++i){
        bool done=false;
        for(int j=0;j<4;++j){
            Model shift=Model(bias[j]-bias[i])+v*(slopes[i]-slopes[j]);
            if(shift.hi()<0 || (delta+shift-(w-v)*slopes[j]).hi()<0){done=true;break;}
            // Use both endpoints of the change of slope, including the clipped graph in PAIR_TEST.
            Model start=delta+shift-(u-t)*slopes[j];
#ifdef PAIR_TEST
            Model corr=delta*slopes[j]*.04601;
            if((start+corr).hi()<0 && (start-corr).hi()<0){done=true;break;}
#else
            if((start+delta*slopes[j]*.00000018).hi()<0 && start.hi()<0){done=true;break;}
#endif
        }
        if(!done)return 0;
    }
    return 12;
}
