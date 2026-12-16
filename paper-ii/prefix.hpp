// Early segment for smaller full gaps. Carry a single, unscaled phase
// parameter over [-1,1]. Only six coefficients beyond the constant are
// needed here. GMP accumulates the whole product before rounding.
#pragma once
#include "interior.hpp"
namespace prefix {
using namespace phase;
using N=mpz_class;
struct MP {
    static constexpr int K=6;
    array<N,K+1> c{};
    N e=0;
    MP()=default;
    MP(int n){c[0]=I::scale*n;}
    explicit MP(const I&x){c[0]=(x.l+x.u)>>1;e=x.u-c[0];}
    N norm()const{N r;for(auto&u:c)r+=abs(u);return r;}
    I range()const{
        N r=norm()+e-abs(c[0]);return {c[0]-r,c[0]+r};
    }
    MP constant()const{MP r;r.c[0]=c[0];return r;}
    MP& operator+=(const MP&b){
        for(int i=0;i<=K;i++)c[i]+=b.c[i];
        e+=b.e;return *this;
    }
    MP& operator-=(const MP&b){
        for(int i=0;i<=K;i++)c[i]-=b.c[i];
        e+=b.e;return *this;
    }
    friend MP operator+(MP a,const MP&b){return a+=b;}
    friend MP operator-(MP a,const MP&b){return a-=b;}
    friend MP operator-(MP a){for(auto&n:a.c)n=-n;return a;}
    friend MP operator*(const MP&a,const MP&b){
        MP r;array<N,K> tail{};
        for(int i=0;i<=K;i++){
            if(!a.c[i])continue;
            for(int j=0;j<=K;j++){
                if(!b.c[j])continue;
                N&x=i+j<=K?r.c[i+j]:tail[i+j-K-1];
                mpz_addmul(x.get_mpz_t(),a.c[i].get_mpz_t(),b.c[j].get_mpz_t());
            }
        }
        for(auto&x:r.c)x>>=I::P;
        N t=a.e*(b.norm()+b.e)+a.norm()*b.e;
        for(auto&x:tail)t+=abs(x);
        r.e=(t>>I::P)+(K+2);return r;
    }
    MP& operator*=(const MP&b){return *this=*this*b;}
    friend MP operator/(MP a,int n){
        if(n<=0)throw runtime_error("integer divisor");
        for(auto&x:a.c)x/=n;
        a.e=a.e/n+(K+2);return a;
    }
    friend MP operator/(const MP&a,const MP&b){
        MP t(b.constant().range().inv()),u=MP(1)-b*t;
        check(u.norm()+u.e<=(I::scale>>16),"prefix inverse");
        MP v(1);
        // 15 factors in the first omitted power.
        for(int i=0;i<14;i++)v=MP(1)+u*v;
        ++v.e;return a*(t*v);
    }
};
MP scalar_exp(const MP&x){
    MP t=x.constant(),u=x-t,v(1);
    check(u.norm()+u.e<=(I::scale>>14),"prefix exponential");
    for(int i=16;i>=1;i--)v=MP(1)+(v*u)/i;
    ++v.e;return MP(::scalar_exp(t.range()))*v;
}
using ::scalar_exp;
using Y0=V<J<MP,1>>;
Z<1> ranges(const Y0&y){
    Z<1> z;
    for(int i=0;i<3;i++)z[i][0]=y[i][0].range();
    return z;
}
Y0 advance(const Y0&z,const Z<1>&reg,const MP&h,int ord){
    Y0 r=series(z,J<MP,1>(MP(1)/640),h,ord-1,false);
    auto rem=series(reg,gammaj<1>(),h.range(),ord,true);
    for(int i=0;i<3;i++)r[i][0]+=MP(rem[i][0]);
    return r;
}
Y0 launch(const Orbit&o,int k,I d){
    auto z=init<1>(o.s);
    int n=k==1?212:484;
    I t=rootTime(k)/128;
    for(int i=0;i<n;i++)z=step(z,t/n,40);
    Y0 y;for(int i=0;i<3;i++)y[i][0]=MP(z[i][0]);
    MP w(I(k==1?3008:178)*d/128);swap(w.c[0],w.c[1]);
    return advance(y,symtube(ranges(y),w.range()),w,16);
}
Y0 kick(Y0 y,int j,I d){
    MP v=MP(8192)+MP(64)*y[1][0]-scalar_exp(y[0][0])/2;
    y[1][0]+=MP(I(j)*d)*v/128;return y;
}
I eval(const MP&p,I arg){
    check(mag(arg).u<=I::scale,"input");
    I a;for(int i=MP::K;i>=0;i--)a=a*arg+I(p.c[i],p.c[i]);
    return a+I(-p.e,p.e);
}
// Same centered family and variational reset as in interior.hpp.
using Row=V<N>;
struct Trajectory{
    Y0 z;
    B rad{},lift{};
    Z<4> jet;
    vector<Row> rows;
    explicit Trajectory(const Y0&start):z(start){
        jet=init<4>(val(ranges(z)));close();
    }
    B full()const{return val(ranges(z))+box(lift);}
    I evalAt(int i,const I&where)const{return eval(z[i][0],where)+ball(lift[i]);}
    void close(){
        A a=jac(jet),c;
        for(int i=0;i<3;i++)for(int j=0;j<3;j++)c[i][j]=midpoint(a[i][j]);
        B cost=mul(err(a,c),rad);Row r{};
        for(int i=0;i<3;i++){
            r[i]=cost[i].u+z[i][0].e+static_cast<unsigned long>(rows.size());
            z[i][0].e=0;rad[i]=I(r[i],r[i]);
        }
        for(auto&g:rows){
            Row q{};
            for(int i=0;i<3;i++){
                for(int j=0;j<3;j++)q[i]+=c[i][j].l*g[j];
                q[i]>>=I::P;N m=abs(q[i]);rad[i]+=I(m,m);
            }
            g=std::move(q);
        }
        for(int i=0;i<3;i++){Row g{};g[i]=r[i];rows.push_back(g);}
        lift=rad;jet=init<4>(full());
    }
    B panel(){
        auto reg=tube(jet,gammaj<4>(),interior::h);B b=val(reg);
        check(b[1].l> -100*I::scale&&b[0].u<5*I::scale,"early domain");
        z=advance(z,init<1>(b),MP(interior::h),34);
        jet=step(jet,reg,interior::h,12);
        lift=mul(ab(jac(jet)),rad);
        B dep=full();for(int i=0;i<3;i++)jet[i][0]=intersect(jet[i][0],dep[i]);
        return b;
    }
    Y0 save()const{
        Y0 a=z;for(int j=0;j<3;j++)a[j][0].e+=lift[j].u;
        return a;
    }
};
}
