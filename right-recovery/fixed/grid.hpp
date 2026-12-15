#pragma once
#include <array>
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <iostream>
using namespace std;
using Z=__int128;
using U=uint64_t;
constexpr Z one=Z(1)<<72,half=Z(1)<<36,lim=Z(1)<<97;
static_assert((-Z(1)>>36)==-1);
inline void ensure(bool ok,const char* why){if(!ok)throw runtime_error(why);}
inline Z mag(Z x){return x<0?-x:x;}
// Signed floor in 2^-72 units, valid for factors of magnitude under 2^97.
inline Z prod(Z x,Z y){
    const int64_t a=x>>36,b=y>>36,c=x&(half-1),d=y&(half-1);
    return Z(a)*b+((Z(a)*d+Z(c)*b+((Z(c)*d)>>36))>>36);
}
inline Z mul(Z x,Z y){
    ensure(mag(x)<lim && mag(y)<lim,"product inputs");
    return prod(x,y);
}
inline Z up(Z x,Z y){return -mul(-x,y);}
inline Z floor_div(Z x,int d){return x<0?-((-x+d-1)/d):x/d;}
inline Z ceil_div(Z x,int d){return -floor_div(-x,d);}
inline Z lower(int n,int d){return floor_div(Z(n)*one,d);}
inline Z upper(int n,int d){return ceil_div(Z(n)*one,d);}
constexpr int ncoef=20;
// The first three nonconstant directions are indices 1, 2 and 10.
constexpr array<array<int,3>,ncoef> powers{{
 {0,0,0},{1,0,0},{0,1,0},{2,0,0},{1,1,0},{0,2,0},{3,0,0},{2,1,0},{1,2,0},{0,3,0},
 {0,0,1},{1,0,1},{0,1,1},{0,0,2},{2,0,1},{1,1,1},{0,2,1},{1,0,2},{0,1,2},{0,0,3}
}};
constexpr bool whole_basis(){
    for(int i=0;i<ncoef;++i){
        int d=powers[i][0]+powers[i][1]+powers[i][2];
        int e=i==0?0:i<3||i==10?1:i<6||(i>=11&&i<=13)?2:3;
        if(d!=e)return false;
        for(int j=0;j<i;++j)if(powers[i]==powers[j])return false;
    }
    return true;
}
static_assert(whole_basis());
struct Term{int a,b,c;};
constexpr auto retained(){
    array<Term,84> list{};int n=0;
    for(int a=0;a<ncoef;++a)for(int b=0;b<ncoef;++b)for(int c=0;c<ncoef;++c){
        bool keep=true;
        for(int i=0;i<3;++i)if(powers[a][i]+powers[b][i]!=powers[c][i])keep=false;
        if(keep)list[n++]={a,b,c};
    }
    if(n!=84)throw 0;
    return list;
}
constexpr auto terms=retained();
struct Poly{
    array<Z,ncoef> c{};
    Z e=0;
    Poly()=default;
    explicit Poly(int k){c[0]=one*k;check();}
    static Poly at(Z x){Poly v;v.c[0]=x;v.check();return v;}
    Z r1()const{return mag(c[1])+mag(c[2])+mag(c[10]);}
    Z r2()const{return mag(c[3])+mag(c[4])+mag(c[5])+mag(c[11])+mag(c[12])+mag(c[13]);}
    Z r3()const{return mag(c[6])+mag(c[7])+mag(c[8])+mag(c[9])+mag(c[14])+mag(c[15])+mag(c[16])+mag(c[17])+mag(c[18])+mag(c[19]);}
    Z rad()const{return r1()+r2()+r3()+e;}
    Z norm()const{return mag(c[0])+rad();}
    Z lo()const{return c[0]-rad();}
    Z hi()const{return c[0]+rad();}
    void check()const{ensure(e>=0&&norm()<lim,"polynomial size");}
    void grow(Z a){ensure(a>=0&&a<lim,"error size");e+=a;check();}
    Poly& operator+=(const Poly& b){
        for(int i=0;i<ncoef;++i)c[i]+=b.c[i];
        e+=b.e;check();return *this;
    }
    friend Poly operator+(Poly a,const Poly& b){a+=b;return a;}
    friend Poly operator-(Poly a){for(Z& x:a.c)x=-x;return a;}
    friend Poly operator-(Poly a,const Poly& b){
        for(int i=0;i<ncoef;++i)a.c[i]-=b.c[i];
        a.e+=b.e;a.check();return a;
    }
    friend Poly operator/(Poly a,int n){
        ensure(n>0,"divisor");
        for(Z& x:a.c)x/=n;
        a.e=a.e/n+21;a.check();return a;
    }
    friend Poly operator*(Poly a,int n){
        ensure(n>=-32768&&n<=32768,"integer multiplier");
        for(Z& x:a.c)x*=n;
        a.e*=mag(n);a.check();return a;
    }
    Poly scaled(Z y)const{
        ensure(mag(y)<lim,"multiplier");
        Poly p;
        for(int i=0;i<ncoef;++i)p.c[i]=prod(c[i],y);
        p.e=prod(e,mag(y))+21;p.check();return p;
    }
    friend Poly operator*(const Poly&a,const Poly&b){
        Poly f;
        for(const auto& t:terms)f.c[t.c]+=prod(a.c[t.a],b.c[t.b]);
        Z A=a.r1(),B=a.r2(),C=a.r3(),u=b.r1(),v=b.r2(),w=b.r3();
        const Z p=A+B+C,q=u+v+w;
        f.e=prod(a.e,mag(b.c[0])+q+b.e)+prod(mag(a.c[0])+p,b.e)
            +prod(A,w)+prod(B,v+w)+prod(C,q)+89;
        f.check();return f;
    }
};
Poly reciprocal(const Poly& a){
    ensure(a.c[0]>one/2,"inverse center");
    Z b=((Z(1)<<120)/a.c[0])<<24;
    Poly t=Poly(1)-a.scaled(b);
    Z d=t.norm();ensure(d<one/2,"inverse");
    Poly p(1);
    for(int i=0;i<3;i++)p=Poly(1)+p*t;
    Z sq=up(d,d);
    p.grow(2*up(sq,sq));
    return p.scaled(b);
}
Poly atom(Z x){
    if(x< -50*one){Poly p;p.grow(1);return p;}
    ensure(x<12*one,"exp center");
    Z a=one,b=one;
    for(int n=25;n>=1;--n){
        Z s=x<0?b:a,t=x<0?a:b;
        a=one+floor_div(mul(x,s),64*n);
        b=one+ceil_div(up(x,t),64*n);
    }
    --a;++b;ensure(a>0,"exp reduction");
    for(int n=0;n<6;++n){a=mul(a,a);b=up(b,b);}
    Poly p=Poly::at((a+b)/2);p.grow(b-p.c[0]);return p;
}
Poly exponential(Poly x){
    if(x.hi()<-10*one && (x.rad()>upper(55,100)||x.hi()<-46*one)){
        Poly p;p.grow(atom(x.hi()).hi());return p;
    }
    Poly a=atom(x.c[0]);x.c[0]=0;
    Z r=x.norm();ensure(r<one,"exp variation");
    Poly p(1);
    for(int n=3;n>0;--n)p=Poly(1)+(p*x)/n;
    Z d=up(r,r);
    p.grow(ceil_div(up(d,d),8));
    return a*p;
}
Poly force(const Poly& q){
    ensure(q.norm()<one/4,"force argument");
    Poly v(1);
    for(int n=12;n>=2;--n)v=Poly(1)+(v*q)/n;
    v=(q*v)*128;
    v.grow(2000000);
    return v;
}
