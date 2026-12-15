// Surface of marked solutions with (r,H0) free, using both normalized
// parameters. Coefficients of H0 are in units of 10^-8.
#pragma once
#include "bivar.hpp"
#include "../enclose.hpp"
namespace surface {
using namespace arc;
using Poly=Model<8>;
using Coefs=array<array<long,Poly::count>,3>;
constexpr long unit=100000000000000000L;
struct Patch {
    int a=0,b=0;
    long c=0,d=0,e=0;
    Coefs w{};
    void read(std::istream& in){
        check(bool(in>>a>>b>>c>>d>>e),"missing chart");
        check(53000<=a && a<b && b<=137000 && c>=-700000000 && c<=-300000000 &&
              d>=-5000000 && d<0 && e>0 && e<=10000000,"chart range");
        for(auto& row:w)for(long& v:row){
            check(bool(in>>v),"missing predictor");
            check(-(1L<<62)<v && v<(1L<<62),"coefficient range");
        }
    }
    template<int K> Input<Model<K>> predictor()const{
        static_assert(K>=8);
        Input<Model<K>> q;
        auto put=[&](int i,int j,I x){
            P t(x);q[i].c[j]=t.c[0];q[i].e+=t.e;
        };
        put(0,0,I(c)/100000000);put(0,1,I(d)/100000000);put(0,2,I(e)/100000000);
        put(4,0,I(a+b)/20000);put(4,1,I(b-a)/20000);
        for(int i=0;i<3;++i)for(int j=0;j<Poly::count;++j)
            put(i+1,j,I(w[i][j])/I(unit));
        for(auto& p:q)p.guard();
        return q;
    }
};
template<int K> Poly truncate(const Model<K>& a){
    static_assert(K>=8);
    Poly out;
    for(int i=0;i<Poly::count;++i)out.c[i]=a.c[i];
    out.e=a.e;
    for(int i=Poly::count;i<a.count;++i)out.e+=abs128(a.c[i]);
    out.guard();return out;
}
inline Input<Poly> enlarge(Input<Poly> q,I radius){
    for(int j=1;j<4;++j)q[j]+=Poly(I(-radius.u,radius.u));
    return q;
}
template<int K> I correction3(const Map<Poly>& full,const Map<Model<K>>& center,I radius){
    State<Poly> b,c,s,f;
    for(int i=0;i<3;++i){
        b[i]=full.col[1][i];c[i]=full.col[2][i];s[i]=full.col[3][i];
        f[i]=truncate(center.F[i]);
    }
    I bs=full.Bs.range();
    check(bs.l>0,"Bs "+fmt(bs,7));
    I ratio;
    for(auto n:{det(f,c,s),det(b,f,s),det(b,c,f)}){
        I v=magnitude(n.range()/bs)/radius;
        if(v.u>ratio.u)ratio=v;
    }
    return ratio;
}
} // namespace surface
