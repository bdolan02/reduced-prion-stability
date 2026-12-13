// Polynomial with uniform absolute error on [-1,1]. Compile as C++20.
#pragma once
#include "validate.hpp"
using Z128=__int128;
constexpr Z128 halfBase=Z128(1)<<40,base=halfBase*halfBase;
static_assert((-Z128(1)>>40)==-1);
static_assert(sizeof(unsigned long)==8&&I::P>=80);
Z128 abs128(Z128 x){return x<0?-x:x;}
mpz_class wide(Z128 a){
    if(a<0)return -wide(-a);
    mpz_class x=static_cast<unsigned long>(a>>64);
    x<<=64;x+=static_cast<unsigned long>(a);return x;
}
Z128 narrow(mpz_class x){
    if(x<0)return -narrow(-x);
    check(mpz_sizeinbase(x.get_mpz_t(),2)<=99,"narrow");
    Z128 a=x.get_ui();x>>=64;
    return a+(Z128(x.get_ui())<<64);
}
// floor(a*b/2^80) with inputs of absolute value below 2^99.
inline Z128 product(Z128 a,Z128 b){
    Z128 A=a>>40,B=b>>40,al=a&(halfBase-1),bl=b&(halfBase-1);
    return A*B+((al*B+bl*A+((al*bl)>>40))>>40);
}
struct P{
    static constexpr int K=6;
    Z128 c[K+1]{},e=0;
    P()=default;
    P(int n){c[0]=base*n;guard();}
    explicit P(I x){
        Z128 a=narrow(x.l>>(I::P-80)),b=narrow(-((-x.u)>>(I::P-80)));
        c[0]=(a+b)/2;e=std::max(b-c[0],c[0]-a);guard();
    }
    Z128 norm()const{Z128 s=0;for(auto v:c)s+=abs128(v);return s;}
    void guard()const{
        if(e<0||norm()+e>=(Z128(1)<<99))throw runtime_error("model size");
    }
    I range()const{
        guard();
        Z128 r=norm()+e-abs128(c[0]);
        return {wide(c[0]-r)<<(I::P-80),wide(c[0]+r)<<(I::P-80)};
    }
    P& operator+=(const P&x){
        for(int i=0;i<=K;i++)c[i]+=x.c[i];
        e+=x.e;guard();return *this;
    }
    friend P operator+(P a,const P&b){return a+=b;}
    friend P operator-(P a){for(auto&v:a.c)v=-v;return a;}
    friend P operator-(P a,const P&b){return a+=(-b);}
    P& operator-=(const P&x){return *this+=(-x);}
    friend P operator*(const P&a,const P&b){
        P r;
        for(int i=0;i<=K;i++)for(int j=0;j<=K;j++){
            Z128 v=product(a.c[i],b.c[j]);
            if(i+j<=K)r.c[i+j]+=v;else r.e+=abs128(v);
        }
        r.e+=(K+1)*(K+1)+2+product(a.e,b.norm()+b.e)+product(a.norm(),b.e);
        r.guard();return r;
    }
    P& operator*=(const P&x){return *this=*this*x;}
    friend P operator/(P a,int n){
        if(n<=0)throw runtime_error("divisor");
        for(auto&v:a.c)v/=n;
        a.e=a.e/n+(K+2);a.guard();return a;
    }
    P constant()const{P a;a.c[0]=c[0];return a;}
    friend P operator/(const P&a,const P&b){
        P b0=b.constant(),t(b0.range().inv());
        P d=P(1)-b*t;
        check(d.norm()+d.e<=base/16,"inverse series");
        P v(1);
        for(int i=0;i<20;i++)v=P(1)+v*d;
        // Tail at most (1/16)^21 * 16/15.
        v.e++;v.guard();
        return a*(t*v);
    }
};
P scalar_exp(const P&x){
    P t=x.constant(),u=x-t,v(1);
    check(u.norm()+u.e<=base/2,"exp variation");
    for(int i=21;i>0;i--)v=P(1)+(v*u)/i;
    // 2*(1/2)^22 / 22! < 2^-80.
    v.e++;v.guard();
    return P(scalar_exp(t.range()))*v;
}
template<int D> Z<D> bounds(const V<J<P,D>>&z){
    Z<D> u;
    for(int i=0;i<3;i++)for(int k=0;k<D;k++)u[i][k]=z[i][k].range();
    return u;
}
template<int D> Result<I> family(const array<P,4>&q,int steps,int order,Result<P>*obj=nullptr){
    array<I,4> qbox;
    for(int k=0;k<4;k++)qbox[k]=q[k].range();
    auto u=initial<P,D>(q);
    auto g=parameter<P,D>(q);
    P h=q[2]/steps;
    auto gh=parameter<I,D>(qbox);
    I hh=qbox[2]/steps;
    check(hh.l>0&&gh[0].l>0,"time or parameter");
    bool early=true,late=false;
    for(int i=0;i<steps;i++){
        try{
            auto box=tube(bounds(u),gh,hh);
            const I &x=box[0][0],&H=box[1][0],&y=box[2][0];
            check(x.l> -32*I::scale&&x.u<4*I::scale&&H.l> -12*I::scale&&H.u<12*I::scale&&
                  y.l> -30*I::scale&&y.u<0,"state bounds");
            if(!i)check(H.u<0,"initial orientation");
            if(H.u>=0)early=false;
            if(!early&&x.l<=-I::scale&&x.u>=-I::scale&&H.l<=0)late=true;
            if(late)check(H.u<0,"possible intermediate marked crossing");
            auto tail=series(box,gh,hh,order,true);
            u=series(u,g,h,order-1,false);
            for(int j=0;j<3;j++)for(int k=0;k<D;k++)u[j][k]+=P(tail[j][k]);
        }catch(const std::exception&e){throw runtime_error("panel "+std::to_string(i)+": "+e.what());}
    }
    check(late&&!early,"missing final crossing");
    Result<I> result; if constexpr(D>=3)result=shooting(bounds(u),qbox);
    if constexpr(D>=3)if(obj)*obj=shooting(u,q);
    auto init=initial<P,D>(q);
    for(int j=0;j<3;j++)result.v[j]=(u[j][0]-init[j][0]).range();
    return result;
}
