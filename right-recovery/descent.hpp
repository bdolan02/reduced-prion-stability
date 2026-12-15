#pragma once
#include "mark.hpp"
#ifdef PAIR_TEST
// PAIR.md uses v-psi(h) with the clipped graph in [-.0016,0].
T actual(const T&t){T v=t+T(.0008);v.inflate(.000803);return v;}
#else
T actual(const T&t){T v=t;v.inflate(.000002);return v;}
#endif
struct Line{ double slope,offset; };
#ifdef PAIR_TEST
constexpr Line terms[]={{.5,1./128},{.75,0},{1.375,0},{1.75,1./64}};
#else
constexpr Line terms[]={{.5,1./128},{.75,0},{1.25,0},{1.75,1./64}};
#endif
bool too_high(const T&H,const T&t){
    T v=actual(t);
    for(auto a:terms)if((H-v*a.slope+T(a.offset)).lo()<=LIMIT)return false;
    return true;
}
int decrease(const T&H,const T&t,const Box&p){
    T a=p.H,b=relative(a,p.y);
    if(!inside(a,b))return 0;
    if(timelower>0 && timebound<16.5 &&
          a.lo()>-6.0755 && a.hi()<-5.9556 && b.norm()<.01599)return 11;
    T dh=a-H,dv=b-t;
#ifdef PAIR_TEST
    dv.inflate(.0461*dh.norm()+tiny);
#else
    dv.inflate(.0000002*dh.norm()+tiny);
#endif
    T v=actual(t);
    for(auto old:terms){
        bool proved=false;
        for(auto out:terms){
            T shift=v*(old.slope-out.slope)+T(out.offset-old.offset);
            if(shift.hi()<0 || (dh-dv*out.slope+shift).hi()<0){
                proved=true;break;
            }
        }
        if(!proved)return 0;
    }
    return 12;
}
T initial_y(const T&H,const T&t){
    return t-T(9278201).div(1000000)+((H+T(6015575).div(1000000))*746365.).div(1000000);
}
