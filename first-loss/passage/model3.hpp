#pragma once
// Extend the degree-six one-variable arithmetic in periodic-fold/models.hpp
// to three variables. Same 2^-80 units, same product() and guard.
#include "models.hpp"
namespace passage {
constexpr int K=4;
constexpr int count(int k){return (k+1)*(k+2)*(k+3)/6;}
constexpr int N=count(K);
struct Monomial {int d,i,j;};  // u^i v^j w^(d-i-j)
constexpr auto powers=[]{
    array<Monomial,N> p{};
    int n=0;
    for(int d=0;d<=K;++d)for(int i=0;i<=d;++i)for(int j=0;j<=d-i;++j)
        p[n++]={d,i,j};
    return p;
}();
constexpr int index(int d,int i,int j){
    return count(d-1)+i*(d+1)-i*(i-1)/2+j;
}
constexpr auto dest=[]{
    array<array<int,N>,N> t{};
    for(int a=0;a<N;++a)for(int b=0;b<N;++b){
        auto [d,i,j]=powers[a];auto [e,k,l]=powers[b];
        t[a][b]=d+e>K?-1:index(d+e,i+k,j+l);
    }
    return t;
}();
struct M {
    array<Z128,N> c{};
    Z128 e=0;
    M()=default;
    M(int n){c[0]=base*n;guard();}
    explicit M(const I& x){P a(x);c[0]=a.c[0];e=a.e;}
    static M variable(int i,const I&x){
        check(i>=0&&i<3,"variable");
        M v(x);
        std::swap(v.c[0],v.c[index(1,i==0,i==1)]);
        return v;
    }
    Z128 norm()const{Z128 r=0;for(auto a:c)r+=abs128(a);return r;}
    void guard()const{check(e>=0&&norm()+e<(Z128(1)<<99),"multivariate model size");}
    I range()const{
        guard();
        Z128 r=norm()-abs128(c[0])+e;
        return {wide(c[0]-r)<<(I::P-80),wide(c[0]+r)<<(I::P-80)};
    }
    M constant()const{M a;a.c[0]=c[0];return a;}
    M& operator+=(const M& b){
        for(int i=0;i<N;++i)c[i]+=b.c[i];
        e+=b.e;guard();return *this;
    }
    friend M operator+(M a,const M& b){return a+=b;}
    friend M operator-(M a){for(auto& v:a.c)v=-v;return a;}
    M& operator-=(const M& b){return *this+=(-b);}
    friend M operator-(M a,const M& b){return a-=b;}
    friend M operator*(const M& a,const M& b){
        M y;
        Z128 bn=0,an=0,tail=0;
        for(int d=0;d<=K;++d){
            Z128 n=0;
            for(int i=count(d-1);i<count(d);++i){
                n+=abs128(a.c[i]);
                for(int j=0;j<count(K-d);++j)
                    y.c[dest[i][j]]+=product(a.c[i],b.c[j]);
            }
            an+=n;
            y.e+=product(n,tail)+1;
            for(int j=count(K-d-1);j<count(K-d);++j)tail+=abs128(b.c[j]);
        }
        bn=tail;
        y.e+=N*N+2+product(a.e,bn+b.e)+product(an,b.e);
        y.guard();return y;
    }
    M& operator*=(const M& b){return *this=*this*b;}
    friend M operator/(M a,int n){
        check(n>0,"integer division");
        for(auto& v:a.c)v/=n;
        a.e=a.e/n+N+1;a.guard();return a;
    }
    friend M operator/(const M& a,const M& b){
        M t(b.constant().range().inv()), d=M(1)-b*t;
        check(d.norm()+d.e<=base/16,"inverse variation");
        M v(1);
        for(int i=0;i<20;i++)v=M(1)+v*d;
        ++v.e;v.guard();
        return a*(t*v);
    }
};
M scalar_exp(const M&x){
    M t=x.constant(),u=x-t,v(1);
    check(u.norm()+u.e<=base/2,"exp variation");
    for(int i=21;i>0;i--)v=M(1)+(v*u)/i;
    ++v.e;v.guard();
    return M(::scalar_exp(t.range()))*v;
}
}
