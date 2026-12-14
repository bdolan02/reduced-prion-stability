// Additional numerical audit. Cubic enclosures in three variables on [-1,1]^3.
// Different basis order and a generated convolution. See README.md.
#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cfenv>
#include <cfloat>
#include <cstdint>
#include <limits>
#include <utility>
#include <stdexcept>
#ifdef __FAST_MATH__
#error "No fast math in this test"
#endif
using namespace std;
static_assert(numeric_limits<double>::is_iec559 && FLT_EVAL_METHOD == 0 && DBL_MANT_DIG == 53);
constexpr double pad=1e-235, mulpad=0x1p-44, addpad=0x1p-47;
struct Refine {};
inline void need(bool ok){if(!ok)throw Refine{};}
using Triple = array<int,3>;
constexpr auto basis(){
    array<Triple,20> a{};
    int i=0;
    for(int n=0;n<=3;++n)
        for(int x=n;x>=0;--x)
            for(int y=n-x;y>=0;--y)
                a[i++]={x,y,n-x-y};
    return a;
}
constexpr auto power=basis();
static_assert(power[1]==Triple{1,0,0} && power[2]==Triple{0,1,0} && power[3]==Triple{0,0,1});
template<int target> constexpr auto pairs(){
    array<array<int,2>,8> p{};
    int j=0;
    for(int u=0;u<20;++u)
        for(int v=0;v<20;++v){
            bool yes=true;
            for(int i=0;i<3;++i) if(power[u][i]+power[v][i]!=power[target][i])yes=false;
            if(yes)p[j++]={u,v};
        }
    return make_pair(j,p);
}
struct Model{
    array<double,20> v{};
    double err=0;
    Model(double a=0){v[0]=a;}
    Model(double a,int axis,double b){v[0]=a;v[axis]=b;}
    inline double mag(int start,int end)const{
        double s=0;
        for(int i=start;i<end;++i)s+=abs(v[i]);
        return s;
    }
    double mass()const{return mag(0,20)+err;}
    double radius()const{return (mag(1,20)+err)*(1+mulpad)+abs(v[0])*addpad+pad;}
    double hi()const{return v[0]+radius();}
    double lo()const{return v[0]-radius();}
    double sup()const{return mass()*(1+mulpad)+pad;}
    void check()const{need(err>=0 && mass()<1e42);}
    Model& grow(double e){
        need(e>=0);
        err=(err+e)*(1+mulpad)+pad;
        return *this;
    }
    void charge(){
        err+=mass()*addpad+pad;
    }
    Model operator-()const{
        Model a=*this;
        for(double& y:a.v)y=-y;
        return a;
    }
    Model& operator+=(const Model& y){
        for(int i=0;i<20;++i)v[i]+=y.v[i];
        err+=y.err;
        charge(); return *this;
    }
    friend Model operator+(Model x,const Model& y){ x+=y;return x; }
    friend Model operator-(Model x,const Model& y){
        for(int i=0;i<20;++i)x.v[i]-=y.v[i];
        x.err+=y.err;
        x.charge(); return x;
    }
    friend Model operator*(Model x,double a){
        for(double& y:x.v)y*=a;
        x.err*=abs(a);
        x.charge();return x;
    }
    friend Model operator/(Model x,int n){
        assert(n>0);
        for(double& y:x.v)y/=n;
        x.err/=n;
        x.charge();return x;
    }
    template<int i,size_t... j> static inline double entry(const Model&a,const Model&b,index_sequence<j...>){
        constexpr auto q=pairs<i>().second;
        return ((a.v[q[j][0]]*b.v[q[j][1]])+...);
    }
    template<size_t...i> static inline void times(Model& result,const Model&a,const Model&b,index_sequence<i...>){
        ((result.v[i]=entry<i>(a,b,make_index_sequence<pairs<i>().first>{})),...);
    }
    friend Model operator*(const Model& a,const Model& b){
        Model o;
        times(o,a,b,make_index_sequence<20>{});
        const double a1=a.mag(1,4),a2=a.mag(4,10),a3=a.mag(10,20);
        const double b1=b.mag(1,4),b2=b.mag(4,10),b3=b.mag(10,20);
        const double A=abs(a.v[0])+a1+a2+a3+a.err,B=abs(b.v[0])+b1+b2+b3+b.err;
        o.err=(a.err*B+b.err*A) + a3*(b1+b2+b3) + a2*(b2+b3) + a1*b3 + (mulpad*A)*B + pad;
        return o;
    }
};

// Scalar argument in [-48,12], divide by 128, degree 18, seven squarings.
inline Model exp_point(double x){
    need(x<=12);
    if(x< -48)return Model().grow(2e-21);
    double z=x/128,p=1.;
    for(int n=18;n>=1;--n)p=1.+z*p/n;
    for(int n=0;n<7;++n)p*=p;
    return Model(p).grow(2e-12*p);
}
inline Model exp_jet(Model x){
    x.check();
    const double hi=x.hi();
    if(hi< -11 && (hi< -44 || x.radius()>.68))
        return Model().grow(exp_point(hi).hi());
    Model c=exp_point(x.v[0]);x.v[0]=0;
    double r=x.sup();
    need(r<.95);
    auto q=x*x;
    Model e=Model(1)+x+q*.5+(q*x)/6;
    return c*e.grow(.12*r*r*r*r);
}
inline Model G_jet(Model t){
    need(t.sup()<.25);
    Model a(1.);
    for(int n=14;n>=2;--n)a=Model(1)+(t*a)/n;
    return (t*a*128.).grow(1.e-18);
}

