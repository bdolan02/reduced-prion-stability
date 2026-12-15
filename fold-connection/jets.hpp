// Two parameters and true (unscaled) second derivatives of the shooting map.
// Adapted from bdolan02/periodic-fold with the coordinates of Taprooted, PR 453.
#pragma once
#include <array>
#include <vector>

namespace arc {
using std::array;
template<class T> using State = array<T,3>;
template<class T> using Input = array<T,5>; // H0, y0, L, s=640p, r=6400 gamma
template<class T> using Four = array<T,4>;
template<class T> T det(const State<T>& a,const State<T>& b,const State<T>& c) {
    return a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0]);
}

// N=2 for H0 and y0 to first order. N=4 adds s,r and all second derivatives.
// N=0 for the closure only, N=3 for first partials in H0, y0 and s.
// The integration time is differentiated at the end.
template<class T,int N> struct Jet {
    static_assert(N==0 || N==2 || N==3 || N==4);
    static constexpr int count=N==4?15:N+1;
    static constexpr int h(int i,int j) {
        return i<=j ? 5+j*(j+1)/2+i : 5+i*(i+1)/2+j;
    }
    array<T,count> a{};
    Jet()=default;
    explicit Jet(const T& z){a[0]=z;}
    T& operator[](int k){return a[k];}
    const T& operator[](int k)const{return a[k];}
    Jet& operator+=(const Jet& b){for(int k=0;k<count;++k)a[k]+=b[k];return *this;}
    friend Jet operator+(Jet x,const Jet& y){return x+=y;}
    friend Jet operator-(Jet x,const Jet& y){for(int k=0;k<count;++k)x[k]-=y[k];return x;}
    friend Jet operator*(Jet x,const T& b){for(T& z:x.a)z*=b;return x;}
    friend Jet operator/(Jet x,int d){for(T& z:x.a)z=z/d;return x;}
    // The accumulator is distinct from both factors.
    void add_product(const Jet& x,const Jet& y) {
        for(int k=0;k<count;++k)a[k]+=x[0]*y[k];
        for(int k=1;k<count;++k)a[k]+=x[k]*y[0];
        if constexpr(N==4)
            for(int j=0;j<N;++j)for(int i=0;i<=j;++i)
                a[h(i,j)]+=x[i+1]*y[j+1]+x[j+1]*y[i+1];
    }
    friend Jet operator*(const Jet& x,const Jet& y){Jet v;v.add_product(x,y);return v;}
    Jet exp()const{
        Jet v;
        v[0]=scalar_exp(a[0]);
        for(int i=1;i<=N;++i)v[i]=v[0]*a[i];
        if constexpr(N==4)
            for(int j=0;j<N;++j)for(int i=0;i<=j;++i)
                v[h(i,j)]=v[0]*(a[h(i,j)]+a[i+1]*a[j+1]);
        return v;
    }
    Jet inv()const{
        Jet v;
        v[0]=T(1)/a[0];
        for(int i=1;i<=N;++i)v[i]=-a[i]*v[0]*v[0];
        if constexpr(N==4)
            for(int j=0;j<N;++j)for(int i=0;i<=j;++i)
                v[h(i,j)]=-(a[h(i,j)]*v[0]+a[i+1]*v[j+1]+a[j+1]*v[i+1])*v[0];
        return v;
    }
};

template<class T,int N> struct Shot {
    using J=Jet<T,N>;
    State<J> z;
    J p,g;
    explicit Shot(const Input<T>& q):z{J(T(-1)),J(q[0]),J(q[1])},p(q[3]),g(q[4]){
        if constexpr(N>=2){z[1][1]=T(1);z[2][2]=T(1);}
        if constexpr(N>=3)p[3]=T(1);
        if constexpr(N==4)g[4]=T(1);
        p=p/640;g=g/6400;
    }
};

template<class T,int N> State<Jet<T,N>> rhs(const State<Jet<T,N>>& z,
                                           const Jet<T,N>& p,const Jet<T,N>& g){
    using J=Jet<T,N>;
    J E=z[0].exp(),K=(z[2]+p*(z[0]-z[2])).exp()*T(32768),W=(g*(z[0]-z[2])).exp();
    const J one(T(1));
    return {(z[1]-E/128-K)*(one+K/128).inv(),one-z[1]/128-E+E/16384,(W-one)*T(128)};
}

// Taylor expansion on a panel of length d. Either the sum through degree n,
// or the degree n term alone, evaluated on a Picard tube for the remainder.
template<class T,int N> State<Jet<T,N>> step(const State<Jet<T,N>>& z,
        const Jet<T,N>& p,const Jet<T,N>& g,const T& d,int n,bool last){
    using J=Jet<T,N>;
    std::vector<J> E(n),K(n),W(n),X(n),U(n),V(n);
    E[0]=z[0].exp();
    K[0]=(z[2]+p*(z[0]-z[2])).exp()*T(32768);
    W[0]=(g*(z[0]-z[2])).exp();
    J inv=(J(T(1))+K[0]/128).inv(),H=z[1];
    State<J> sum=z;
    for(int i=0;i<n;++i){
        J den;
        for(int j=1;j<=i;++j)den.add_product(K[j],X[i-j]);
        X[i]=((H-E[i]/128-K[i])*d-den/128)*inv;
        J one(T(i==0));
        J Y=(W[i]-one)*T(128)*d;
        H=((one-H/128-E[i]+E[i]/16384)*d)/(i+1);
        if(last && i+1==n)return {X[i]/n,H,Y/n};
        if(!last){sum[0]+=X[i]/(i+1);sum[1]+=H;sum[2]+=Y/(i+1);}
        if(i+1==n)break;
        U[i]=Y+p*(X[i]-Y);
        V[i]=g*(X[i]-Y);
        J a,b,c;
        for(int j=0;j<=i;++j){
            a.add_product(E[j],X[i-j]);b.add_product(K[j],U[i-j]);c.add_product(W[j],V[i-j]);
        }
        E[i+1]=a/(i+1);K[i+1]=b/(i+1);W[i+1]=c/(i+1);
    }
    return sum;
}

template<class T> struct Map {
    Four<T> F{}; // G and D
    Input<Four<T>> col{}; // columns of the derivative of (G,D)
    Input<Input<State<T>>> dd{}; // Hessian of G
    T Bs{},Br{},speed{},product{};
};

template<class T,int N> Map<T> finish(const State<Jet<T,N>>& z,const Input<T>& q){
    using J=Jet<T,N>;
    Map<T> out;
    Shot<T,N> start(q);
    for(int i=0;i<3;++i)out.F[i]=z[i][0]-start.z[i][0];
    if constexpr(N>=2){
        auto f=rhs(z,start.p,start.g);
        State<T> a,b,c;
        for(int i=0;i<3;++i){
            a[i]=out.col[0][i]=z[i][1]-start.z[i][1];
            b[i]=out.col[1][i]=z[i][2]-start.z[i][2];
            c[i]=out.col[2][i]=f[i][0];
        }
        out.F[3]=det(a,b,c);
        out.speed=c[0];
        // Numerator of the return determinant with denominator speed.
        State<T> u{z[0][1],z[1][1],z[2][1]},v{z[0][2],z[1][2],z[2][2]};
        out.product=det(u,v,c);
        if constexpr(N==3){
            State<T> s;
            for(int i=0;i<3;++i)s[i]=out.col[3][i]=z[i][3];
            out.Bs=det(b,c,s);
        }
        if constexpr(N==4){
            State<T> s,r;
            State<J> time;
            for(int i=0;i<3;++i){
                s[i]=out.col[3][i]=z[i][3];r[i]=out.col[4][i]=z[i][4];
                time[i][0]=z[i][0];time[i][1]=c[i];
            }
            out.Bs=det(b,c,s);out.Br=det(b,c,r);
            auto ftime=rhs(time,J(start.p[0]),J(start.g[0]));
            constexpr int idx[5]={0,1,-1,2,3};
            for(int j=0;j<5;++j){
                for(int k=0;k<5;++k)for(int i=0;i<3;++i){
                    if(j==2 && k==2)out.dd[j][k][i]=ftime[i][1];
                    else if(j==2 || k==2)out.dd[j][k][i]=f[i][1+idx[j==2?k:j]];
                    else out.dd[j][k][i]=z[i][J::h(idx[j],idx[k])];
                }
                auto& u=out.dd[j];
                out.col[j][3]=det(u[0],b,c)+det(a,u[1],c)+det(a,b,u[2]);
            }
        }
    }
    return out;
}

template<class T> T jac(const Four<Four<T>>& c) {
    auto minor=[&](int i,int j,int k){
        auto top=[&](int m){return State<T>{c[m][0],c[m][1],c[m][2]};};
        return det(top(i),top(j),top(k));
    };
    return -c[0][3]*minor(1,2,3)+c[1][3]*minor(0,2,3)
           -c[2][3]*minor(0,1,3)+c[3][3]*minor(0,1,2);
}
template<class T> Four<Four<T>> matrix(const Map<T>& m) {
    return {m.col[0],m.col[1],m.col[2],m.col[3]};
}
template<class T> Four<T> minors(Four<Four<T>> A,const Four<T>& b) {
    Four<T> v;
    for(int j=0;j<4;++j){
        auto saved=A[j];A[j]=b;v[j]=jac(A);A[j]=saved;
    }
    return v;
}
template<class T> T projected(const Map<T>& m,const Input<T>& v,const Input<T>& u) {
    State<T> b{},c{},w{};
    for(int i=0;i<3;++i){
        b[i]=m.col[1][i];c[i]=m.col[2][i];
        for(int j=0;j<5;++j)for(int k=0;k<5;++k)
            w[i]+=m.dd[j][k][i]*v[j]*u[k];
    }
    return det(b,c,w);
}
template<class T> T projected(const Map<T>& m,const Input<T>& v) {return projected(m,v,v);}
} // namespace arc
