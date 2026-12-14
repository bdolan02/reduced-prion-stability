#pragma once
#include "criteria.hpp"
constexpr double Mlimit=2.96875;
constexpr double Slimit=-3.875;
inline Model line(const Model& h){
    return (h*52.-Model(7396495)/10000)/100;
}
inline bool near_peak(const Point& p,const Model& bound){
    if(!(p.x.lo()>2. && p.y.hi()<-9.5))return false;
    Model K=exp_jet(p.y)*32768.;
    Model V=K-p.H+exp_jet(p.x)*m;
    Model D=Model(1)+K*m;
    return V.lo()>0 && ((p.x-bound)*52.*D*D+V*V).lo()>0;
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
       p.H.lo()<=-6. || p.H.hi()>=-2.)return false;
    p.x=Model(-1);p.H.grow(width);p.y.grow(width);elapsed.grow(width);
    return true;
}
bool interior(const Point& p){
    Model t=p.y-line(p.H);
    return p.H.lo()>-5.25 && p.H.hi()<-2.5 && t.lo()>-.75 && t.hi()<.25;
}
Model tailcost(const Model& v){
    Model a=v-Model(.015625);
    if(a.hi()<0)return Model();
    if(a.lo()>=0)return a*a*128.;
    return Model().grow((a*a*128.).sup());
}
Model offset(Model t){return t.grow(.0000801);}
bool launch(Point p,const Model& gamma,uint64_t& calls){
    Model elapsed;
    for(int i=0;i<125;++i){
        if(++calls>100000000)throw runtime_error("effort limit");
        transport(p,gamma,elapsed,-1);
        if(p.x.v[0]<-.816){
            if(!project(p,gamma,elapsed)||!interior(p))return false;
            Model v=offset(p.y-line(p.H));
            return min((p.H-v*5.).hi(),(p.H-v*3.25).hi())<Slimit;
        }
    }
    return false;
}
bool above(const Model& H,const Model& t){
    Model v=offset(t);
    Model a=H-v*v*6.-tailcost(v);
    return min((a-v*5.).lo(),(a-v*3.25).lo())>Slimit;
}
int smaller(const Point& p,const Model& elapsed,const Model& gamma,const Model& H,const Model& t){
    if(!interior(p))return 0;
    Model u=p.y-line(p.H);
    if(elapsed.lo()>0 && elapsed.hi()<13.75 && (gamma*6400.).lo()>5.25 &&
       (p.H+Model(81)/20).sup()<.029999 && u.sup()<.007915)return 11;
    Model v=offset(t),w=offset(u),diff=p.H-H;
    Model basic=diff+tailcost(v)-tailcost(w);
    // For the unknown secant factor consider both ends of its interval.
    // The change in the quadratic term is (v+w) times the change in v.
    auto branch=[&](double s){
        for(double r:{3.25,5.}){
            Model gain=basic+v*(s-r);
            Model slope=Model(r)+(v+w)*6.;
            if((gain-slope*(w-v)).hi()<0)return true;
            Model central=gain-slope*(u-t);
            if((max(H.hi(),p.H.hi())< -4.0801 || min(H.lo(),p.H.lo())> -4.0199)
                   && central.hi()<0)return true;
            Model shift=slope*diff*.01105;
            if((central+shift).hi()<0 && (central-shift).hi()<0)return true;
        }
        return false;
    };
    if((v.hi()<0 || branch(5.)) && (v.lo()>0 || branch(3.25)))return 12;
    return 0;
}
