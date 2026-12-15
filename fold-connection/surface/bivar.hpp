// Bivariate Taylor model. Monomial index n(d)+j denotes u^(d-j) v^j.
// u and v range over the square [-1,1]^2. The error is uniform there.
#pragma once
#include "models.hpp"
namespace surface {
template<int K> struct Model {
    static constexpr int n(int d){return d*(d+1)/2;}
    static constexpr int count=n(K+1);
    static_assert(K>=2 && K<=15);
    Z128 c[count]{},e=0;
    Model()=default;
    Model(int x){c[0]=base*Z128(x);guard();}
    explicit Model(I x){
        P a(x);c[0]=a.c[0];e=a.e;
    }
    Z128 norm()const{Z128 x=0;for(auto v:c)x+=abs128(v);return x;}
    void guard()const{
        if(e<0 || norm()+e>=(Z128(1)<<99))throw runtime_error("surface model size");
    }
    I range()const{
        guard();
        Z128 r=norm()+e-abs128(c[0]);
        return {wide(c[0]-r)<<(I::P-80),wide(c[0]+r)<<(I::P-80)};
    }
    Model& operator+=(const Model& b){
        for(int i=0;i<count;++i)c[i]+=b.c[i];
        e+=b.e;guard();return *this;
    }
    friend Model operator+(Model a,const Model& b){return a+=b;}
    friend Model operator-(Model a){for(auto& v:a.c)v=-v;return a;}
    friend Model operator-(Model a,const Model& b){return a-=b;}
    Model& operator-=(const Model& b){
        for(int i=0;i<count;++i)c[i]-=b.c[i];
        e+=b.e;guard();return *this;
    }
    friend Model operator*(const Model& a,const Model& b){
        Model out;
        Z128 total=0,big[K+2]{};
        for(int d=K;d>=0;--d){
            big[d]=big[d+1];
            for(int j=n(d);j<n(d+1);++j)big[d]+=abs128(b.c[j]);
        }
        for(int d=0;d<=K;++d){
            Z128 mass=0;
            for(int i=0;i<=d;++i){
                auto x=a.c[n(d)+i];
                mass+=abs128(x);
                if(!x)continue;
                for(int t=0;t<=K-d;++t)for(int j=0;j<=t;++j)
                    out.c[n(d+t)+i+j]+=product(x,b.c[n(t)+j]);
            }
            total+=mass;
            out.e+=product(mass,big[K+1-d])+1;
        }
        out.e+=product(a.e,big[0]+b.e)+product(b.e,total)+2;
        // Number of retained pairs is C(K+4,4).
        out.e+=(K+1)*(K+2)*(K+3)*(K+4)/24;
        out.guard();return out;
    }
    Model& operator*=(const Model& b){return *this=*this*b;}
    friend Model operator/(Model a,int d){
        if(d<=0)throw runtime_error("surface divisor");
        for(auto& v:a.c)v/=d;
        a.e=a.e/d+(count+1);a.guard();return a;
    }
    Model constant()const{Model a;a.c[0]=c[0];return a;}
    friend Model operator/(const Model& a,const Model& b){
        Model t(b.constant().range().inv());
        Model delta=Model(1)-b*t;
        check(delta.norm()+delta.e<=base/16,"surface reciprocal");
        Model v(1);
        for(int j=0;j<20;++j)v=Model(1)+v*delta;
        v.e++;v.guard();
        return a*(t*v);
    }
    friend Model scalar_exp(const Model& x){
        Model t=x.constant(),u=x-t,v(1);
        check(u.norm()+u.e<=base/2,"surface exp variation");
        for(int j=21;j>0;--j)v=Model(1)+(v*u)/j;
        v.e++;v.guard();
        return Model(::scalar_exp(t.range()))*v;
    }
};
} // namespace surface
