// Single real parameter on [-1,1]. Based on the public periodic-fold/models.hpp,
// with a finer unit, adjusted product guards, tails and degree.
#pragma once
#include "phase.hpp"
namespace interior {
using namespace phase;
constexpr int bits=106;
static_assert(bits%2==0&&I::P>=bits&&(-Z128(1)>>(bits/2))==-1);
constexpr Z128 radix=Z128(1)<<bits,lim=Z128(1)<<124,half=Z128(1)<<(bits/2);
I units(Z128 x){mpz_class a=wide(x)<<(I::P-bits);return I(a,a);}
Z128 exactNarrow(mpz_class a){
    if(a<0)return -exactNarrow(-a);
    check(mpz_sizeinbase(a.get_mpz_t(),2)<=124,"constant too large");
    Z128 b=a.get_ui();a>>=64;return b+(Z128(a.get_ui())<<64);
}
// Floor of a*b/2^106. Caller requires sizes either both <= 2^115,
// or one <= 2^106 and the other < 2^124.
inline Z128 lower_product(Z128 a,Z128 b){
    constexpr int k=bits/2;
    Z128 A=a>>k,B=b>>k,u=a&(half-1),v=b&(half-1);
    return A*B+((A*v+B*u+((u*v)>>k))>>k);
}
struct P{
    static constexpr int K=8;
    Z128 c[K+1]{},e=0;
    P()=default;
    P(int n){
        if(n< -65536||n>65536)throw runtime_error("integer size");
        c[0]=radix*n;
    }
    explicit P(I v){
        const int m=I::P-bits;
        Z128 l=exactNarrow(v.l>>m),r=exactNarrow(-((-v.u)>>m));
        c[0]=(l+r)/2;e=std::max(r-c[0],c[0]-l);guard();
    }
    Z128 norm()const{
        Z128 s=0;
        for(auto a:c){
            s+=abs128(a);
            if(s>=lim)throw runtime_error("norm");
        }
        return s;
    }
    void guard()const{
        if(e<0||e>=lim||norm()+e>=lim)throw runtime_error("model size");
    }
    I range()const{
        guard();Z128 r=norm()-abs128(c[0])+e;
        return I(units(c[0]-r).l,units(c[0]+r).u);
    }
    P constant()const{P a;a.c[0]=c[0];return a;}
    P& operator+=(const P&b){
        for(int i=0;i<=K;i++)c[i]+=b.c[i];
        e+=b.e;guard();return *this;
    }
    P& operator-=(const P&b){return *this+=(-b);}
    friend P operator+(P a,const P&b){return a+=b;}
    friend P operator-(P a){for(auto&x:a.c)x=-x;return a;}
    friend P operator-(P a,const P&b){return a+=(-b);}
    friend P operator*(const P&a,const P&b){
        const Z128 an=a.norm(),bn=b.norm(),x=an+a.e,y=bn+b.e;
        const Z128 med=Z128(1)<<115;
        if(x>=lim||y>=lim||((x>med||y>med)&&x>radix&&y>radix))
            throw runtime_error("factor sizes");
        P r;
        for(int i=0;i<=K;i++)if(a.c[i])for(int j=0;j<=K;j++)if(b.c[j]){
            Z128 q=lower_product(a.c[i],b.c[j]);
            if(i+j<=K)r.c[i+j]+=q;else r.e+=abs128(q);
        }
        r.e+=(K+1)*(K+1)+2+lower_product(a.e,y)+lower_product(an,b.e);
        r.guard();return r;
    }
    P& operator*=(const P&b){return *this=*this*b;}
    friend P operator/(P a,int n){
        if(n<=0)throw runtime_error("integer divisor");
        for(auto &x:a.c)x/=n;
        a.e=a.e/n+K+2;a.guard();return a;
    }
    friend P operator/(const P&a,const P&b){
        P t(b.constant().range().inv()),u=P(1)-b*t;
        check(u.norm()+u.e<=radix/16,"inverse series");
        P v(1);
        for(int i=0;i<27;i++)v=P(1)+u*v;
        ++v.e;v.guard();return a*(t*v);
    }
};
P scalar_exp(const P&x){
    P t=x.constant(),u=x-t,v(1);
    check(u.norm()+u.e<=radix/2,"exp variation");
    for(int i=28;i>=1;i--)v=P(1)+(u*v)/i;
    ++v.e;v.guard();return P(::scalar_exp(t.range()))*v;
}
using ::scalar_exp;
template<int D>Z<D> bounds(const V<J<P,D>>&z){
    Z<D> u;
    for(int i=0;i<3;i++)for(int k=0;k<D;k++)u[i][k]=z[i][k].range();
    return u;
}
}
