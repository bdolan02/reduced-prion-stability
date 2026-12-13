// Scaled ODE after Taprooted (PR 453). Fixed-time shooting from x=-1.
// Jet slots: value, H0, y0, r, H0H0, H0y0, H0r, y0y0, y0r, rr.
// The second partials are derivatives, not divided Taylor coefficients.
#pragma once
#include <array>
#include <vector>
#include <string>
#include <iostream>
#include <stdexcept>
#include <algorithm>
#include <gmpxx.h>
using std::array;
using std::vector;
using std::string;
using std::runtime_error;
template<class S,int D> struct J{
    array<S,D> a{};
    J()=default;
    J(int n){a[0]=n;}
    explicit J(const S& c){a[0]=c;}
    S& operator[](int i){return a.at(i);}
    const S& operator[](int i)const{return a.at(i);}
    J& operator+=(const J& b){for(int k=0;k<D;k++)a[k]+=b[k];return *this;}
    J& operator-=(const J& b){for(int k=0;k<D;k++)a[k]-=b[k];return *this;}
    friend J operator+(J a,const J&b){return a+=b;}
    friend J operator-(J a,const J&b){return a-=b;}
    friend J operator*(J a,const S& b){for(auto& x:a.a)x*=b;return a;}
    friend J operator/(J a,int n){for(auto& x:a.a)x=x/n;return a;}
    void mac(const J& x,const J& y){
        // Only called with output distinct from both factors.
        for(int k=0;k<D;k++)a[k]+=x[0]*y[k];
        for(int k=1;k<D;k++)a[k]+=x[k]*y[0];
        if constexpr(D==10){
            int k=4;
            for(int i=1;i<=3;i++)for(int j=i;j<=3;j++,k++)
                a[k]+=x[i]*y[j]+x[j]*y[i];
        }
    }
    friend J operator*(const J& x,const J& y){J r;r.mac(x,y);return r;}
    J inv() const{
        J r; r[0]=S(1)/a[0];
        for(int i=1;i<=3 && i<D;i++)r[i]=-a[i]*r[0]*r[0];
        if constexpr(D==10){
            int k=4;
            for(int i=1;i<=3;i++)for(int j=i;j<=3;j++,k++)
                r[k]=-(a[k]*r[0]+a[i]*r[j]+a[j]*r[i])*r[0];
        }
        return r;
    }
    J expjet() const{
        J r; r[0]=scalar_exp(a[0]);
        for(int i=1;i<=3 && i<D;i++)r[i]=r[0]*a[i];
        if constexpr(D==10){
            int k=4;
            for(int i=1;i<=3;i++)for(int j=i;j<=3;j++,k++)
                r[k]=r[0]*(a[k]+a[i]*a[j]);
        }
        return r;
    }
};
template<class T> using V=array<T,3>;
template<class T> V<T> field(const V<T>&z,const T&g){
    T E=z[0].expjet(),K=z[2].expjet()*T(32768),W=(g*(z[0]-z[2])).expjet();
    return {(z[1]-E/128-K)*(T(1)+K/128).inv(),T(1)-z[1]/128-E+E/16384,(W-T(1))*T(128)};
}
template<class T> T det3(const V<T>&a,const V<T>&b,const V<T>&c){
    return a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0]);
}
// Taylor series in normalized step time, derivatives multiplied by h.
template<class S,int D> V<J<S,D>> series(const V<J<S,D>>& u,const J<S,D>&g,
                                         S h,int N,bool last_only){
    using T=J<S,D>;
    vector<T> e(N),k(N),w(N),dx(N),dy(N),dw(N);
    e[0]=u[0].expjet(); k[0]=u[2].expjet()*S(32768);
    w[0]=(g*(u[0]-u[2])).expjet();
    T rec=(T(1)+k[0]/128).inv(),H=u[1];
    V<T> sum=u;
    for(int i=0;i<N;i++){
        T den;
        for(int j=1;j<=i;j++)den.mac(k[j],dx[i-j]);
        dx[i]=((H-e[i]/128-k[i])*h-den/128)*rec;
        dy[i]=(w[i]-T(i==0))*S(128)*h;
        H=((T(i==0)-H/128-e[i]+e[i]/16384)*h)/(i+1);
        if(i+1==N && last_only)return {dx[i]/N,H,dy[i]/N};
        if(!last_only){sum[0]+=dx[i]/(i+1);sum[1]+=H;sum[2]+=dy[i]/(i+1);}
        if(i+1==N)break;
        dw[i]=g*(dx[i]-dy[i]);
        T a,b,c;
        for(int j=0;j<=i;j++){
            a.mac(e[j],dx[i-j]);b.mac(k[j],dy[i-j]);c.mac(w[j],dw[i-j]);
        }
        e[i+1]=a/(i+1);k[i+1]=b/(i+1);w[i+1]=c/(i+1);
    }
    return sum;
}
template<class S,int D> V<J<S,D>> initial(const array<S,4>&q){
    V<J<S,D>> u{J<S,D>(-1),J<S,D>(q[0]),J<S,D>(q[1])};
    if constexpr(D>=3){u[1][1]=1;u[2][2]=1;}
    return u;
}
template<class S,int D> J<S,D> parameter(const array<S,4>&q){
    J<S,D> g(q[3]); if constexpr(D>=4)g[3]=1;
    return g/6400;
}
template<class S> struct Result{
    array<S,4> v{};
    array<array<S,4>,4> jac{};
    S tr{},det{},speed{};
};
template<class S,int D> Result<S> shooting(const V<J<S,D>>&u,const array<S,4>&q){
    Result<S> out;
    auto f=field(u,parameter<S,D>(q));
    // G=z(L)-z(0), q=(H0,y0,L,6400*gamma).
    auto z=initial<S,D>(q);
    V<S> a,b,c;
    for(int i=0;i<3;i++){
        out.v[i]=u[i][0]-z[i][0];
        a[i]=out.jac[i][0]=u[i][1]-z[i][1];
        b[i]=out.jac[i][1]=u[i][2]-z[i][2];
        c[i]=out.jac[i][2]=f[i][0];
        if constexpr(D>=4)out.jac[i][3]=u[i][3];
    }
    out.speed=c[0];
    // Transverse derivative at a return to the section.
    S A=u[1][1]-c[1]*u[0][1]/c[0],B=u[1][2]-c[1]*u[0][2]/c[0];
    S C=u[2][1]-c[2]*u[0][1]/c[0],D2=u[2][2]-c[2]*u[0][2]/c[0];
    out.tr=A+D2;out.det=A*D2-B*C;
    out.v[3]=det3(a,b,c);
    if constexpr(D==10){
        int alpha[4]={4,5,0,6},beta[4]={5,7,0,8},idx[4]={1,2,0,3};
        auto ft=f;
        for(int i=0;i<3;i++){
            ft[i]=J<S,D>(u[i][0]);ft[i][1]=c[i];
        }
        auto ftime=field(ft,J<S,D>(q[3])/6400);
        for(int j=0;j<4;j++){
            V<S> da,db,dc;
            for(int i=0;i<3;i++){
                da[i]=j==2?f[i][1]:u[i][alpha[j]];
                db[i]=j==2?f[i][2]:u[i][beta[j]];
                dc[i]=j==2?ftime[i][1]:f[i][idx[j]];
            }
            out.jac[3][j]=det3(da,b,c)+det3(a,db,c)+det3(a,b,dc);
        }
    }
    return out;
}
