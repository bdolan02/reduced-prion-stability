#pragma once
#include "core.hpp"
namespace interior {
struct Direction{
    B center{},rad{};
    vector<Row> rows;
    // Start with z, or propagate center and old generators by j.
    void put(B z,const A&j){
        A c;
        for(int i=0;i<3;i++)for(int k=0;k<3;k++)c[i][k]=midpoint(j[i][k]);
        B loss=mul(err(j,c),rad);Row r{};
        for(int i=0;i<3;i++){
            center[i]=midpoint(z[i]);
            r[i]=loss[i].u+z[i].u-center[i].l+static_cast<unsigned long>(rows.size());
            rad[i]=I(r[i],r[i]);
        }
        for(auto&g:rows){
            Row a{};
            for(int i=0;i<3;i++){
                for(int k=0;k<3;k++)a[i]+=c[i][k].l*g[k];
                a[i]>>=I::P;mpz_class u=abs(a[i]);rad[i]+=I(u,u);
            }
            g=std::move(a);
        }
        for(int i=0;i<3;i++){Row g{};g[i]=r[i];rows.push_back(g);}
    }
    B full()const{return center+box(rad);}
    void transport(const A&j){put(mul(j,center),j);}
};
struct Check{
    I shift,charge;
};
template<class Track>struct Angular{
    const Track&b;
    Direction vel;
    I arg,scale;
    Z<4> jet;
    B data()const{
        return {b.evalAt(0,arg),b.evalAt(1,arg),b.evalAt(2,arg)};
    }
    Angular(const Track&r,const I&x,I rate,const B&initial):b(r),arg(x),scale(rate){
        vel.put(initial,eye());
        jet=init<4>(data());
    }
    void panel(){
        jet=step(jet,h,11);
        auto dep=data();
        for(int j=0;j<3;j++)jet[j][0]=intersect(jet[j][0],dep[j]);
    }
    void close(){
        vel.transport(jac(jet));jet=init<4>(data());
    }
    Check projectAt(const Mark&m)const{
        I t=eval(m.time,arg);
        auto a=init<4>(data());
        auto end=step(a,symtube(a,dec(".026")),t,18);
        B f=rhs(val(end)),w=mul(jac(end),vel.full());
        check(f[0].u<0,"transverse projection");
        I xi=-w[0]/f[0];
        B g=w+xi*f;
        I norm=maxup(mag(g[1]),I(4)*mag(g[2]-ak*g[1]));
        return {xi-scale,norm*dec("1.23")/dec(".36")};
    }
};
inline B initialVector(const B&x,int sign,const I&gap,const I&scale){
        I v=V0(x),eps=I(sign)*gap*v/128;auto f=rhs(x);
        I vp=I(64)*f[1]-scalar_exp(x[0])*f[0]/2;
        B delta{-I(1)/D0(x),I(1)/128+vp/v,I(0)};
        return (eps*scale)*delta;
}
}
