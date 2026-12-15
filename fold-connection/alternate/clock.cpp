// Positive time change d sigma / du = 1 + K/128.
// All derivatives in a jet are taken at fixed u.
#include "binary.hpp"

struct Jet {
    // Value, first derivatives in H0, y0, s, r, then the lower triangle of
    // the Hessian, row by row. These are derivatives without factorials.
    std::array<I,15> c{};
    Jet(I p=I(0)) { c[0]=p; }
    I value() const { return c[0]; }
    I d(int i) const { return c[i+1]; }
};
Jet operator+(const Jet& u, const Jet& v) {
    Jet w;
    for (int i=0; i<15; ++i) w.c[i]=u.c[i]+v.c[i];
    return w;
}
Jet operator-(const Jet& u, const Jet& v) {
    Jet w;
    for (int i=0; i<15; ++i) w.c[i]=u.c[i]-v.c[i];
    return w;
}
Jet operator*(I v, const Jet& u) {
    Jet w;
    for (int i=0; i<15; ++i) w.c[i]=v*u.c[i];
    return w;
}
Jet operator/(const Jet& u, int v) {
    Jet w;
    for (int i=0; i<15; ++i) w.c[i]=u.c[i]/v;
    return w;
}
Jet operator*(const Jet& u, const Jet& v) {
    Jet z(u.value()*v.value());
    for (int i=0; i<4; ++i) z.c[i+1]=u.d(i)*v.value()+u.value()*v.d(i);
    int t=5;
    for (int i=0; i<4; ++i) for (int j=0; j<=i; ++j) {
        z.c[t]=u.c[t]*v.value()+u.d(i)*v.d(j)+u.d(j)*v.d(i)+u.value()*v.c[t];
        ++t;
    }
    return z;
}
Jet exponential(const Jet& u) {
    I z=exp_interval(u.value());
    Jet w(z);
    for (int i=0; i<4; ++i) w.c[i+1]=z*u.d(i);
    int t=5;
    for (int i=0; i<4; ++i) for (int j=0; j<=i; ++j) {
        w.c[t]=z*(u.c[t]+u.d(i)*u.d(j));
        ++t;
    }
    return w;
}

using Z=std::array<Jet,3>;  // x,H,y
Jet P,G;                   // s/640, r/6400
const Jet one(I(1));
const I m(unit/128,unit/128), ell(unit-unit/16384,unit-unit/16384);

struct Point {
    Jet E,K,W,X,A,Y;
    explicit Point(const Z& z) {
        Jet diff=z[0]-z[2];
        E=exponential(z[0]);
        K=I(32768)*exponential(z[2]+P*diff);
        W=exponential(G*diff);
        X=z[1]-m*E-K;
        A=(one-m*z[1]-ell*E)*(one+m*K);
        Y=(Jet(I(128))+K)*(W-one);
    }
    Z velocity() const { return {X,A,Y}; }
    Z acceleration(const Z& z) const {
        Jet E1=E*X, K1=K*(Y+P*(X-Y)), W1=W*G*(X-Y);
        return {A-m*E1-K1,
                (Jet()-m*A-ell*E1)*(one+m*K)+(one-m*z[1]-ell*E)*(m*K1),
                (Jet(I(128))+K)*W1+K1*(W-one)};
    }
};

// Only a complete strict inclusion accepts a panel.
Z tube(const Z& u, I h) {
    Z b=u;
    for (int t=0; t<35; ++t) {
        auto f=Point(b).velocity();
        bool ok=true;
        for (int i=0; i<3; ++i) for (int j=0; j<15; ++j) {
            I y=u[i].c[j]+I(0,h.b)*f[i].c[j];
            I& x=b[i].c[j];
            if (y.a<=x.a || y.b>=x.b) {
                S e=(y.b-y.a)/8+(unit>>45);
                x=I(std::min(x.a,y.a-e), std::max(x.b,y.b+e));
                ok=false;
            }
        }
        if (ok) return b;
    }
    fail(__LINE__,"tube");
}

constexpr int max_order=44, max_panels=1200;
struct Taylor {
    Jet x[max_order+1], a[max_order+1], y[max_order+1];
    Jet E[max_order+1], K[max_order+1], W[max_order+1];
    Jet X[max_order], Y[max_order], Z1[max_order], Z2[max_order];
    Jet D[max_order], C[max_order];
    I clock[max_order+1];

    // Coefficients in panel time from 0 to 1, with u increment h.
    void make(const Z& u, I h, int n) {
        Point f(u);
        x[0]=u[0]; a[0]=u[1]; y[0]=u[2];
        E[0]=f.E; K[0]=f.K; W[0]=f.W;
        for (int i=0; i<n; ++i) {
            X[i]=h*(a[i]-m*E[i]-K[i]);
            D[i]=(i==0 ? one : Jet())+m*K[i];
            C[i]=(i==0 ? one : Jet())-m*a[i]-ell*E[i];
            Jet A{},B{};
            for (int j=0; j<=i; ++j) {
                A=A+D[j]*C[i-j];
                B=B+D[j]*(W[i-j]-(i==j ? one : Jet()));
            }
            Y[i]=I(128)*(h*B);
            x[i+1]=X[i]/(i+1);
            a[i+1]=(h*A)/(i+1);
            y[i+1]=Y[i]/(i+1);
            clock[i+1]=(h*D[i].value())/(i+1);
            if (i+1==n) break;
            Z1[i]=Y[i]+P*(X[i]-Y[i]);
            Z2[i]=G*(X[i]-Y[i]);
            Jet t{},s{},r{};
            for (int j=0; j<=i; ++j) {
                t=t+E[j]*X[i-j];
                s=s+K[j]*Z1[i-j];
                r=r+W[j]*Z2[i-j];
            }
            E[i+1]=t/(i+1);
            K[i+1]=s/(i+1);
            W[i+1]=r/(i+1);
        }
    }
};

int main() {
    int N,n;
    REQUIRE(bool(std::cin>>N>>n));
    REQUIRE(100<=N && N<=max_panels && 8<=n && n<=max_order);
    std::array<S,5> q{},e{};
    for (S& x:q) x=read_integer();
    for (S& x:e) {
        x=read_integer();
        REQUIRE(x>=0);
    }
    std::cin>>std::ws;
    REQUIRE(std::cin.eof());
    std::array<Jet,5> v;
    for (int i=0; i<5; ++i) v[i]=Jet(I(q[i]-e[i],q[i]+e[i]));
    REQUIRE(v[0].value().b<0 && v[3].value().a>=0 && v[4].value().a>0);
    v[0].c[1]=I(1); v[1].c[2]=I(1);
    v[3].c[3]=I(1); v[4].c[4]=I(1);
    P=v[3]/640; G=v[4]/6400;
    Z start{Jet(I(-1)),v[0],v[1]},z=start;
    I h=v[2].value()/N,sigma(0);
    REQUIRE(h.a>0);
    Taylor b,t;
    int prefix=0,suffix=0;
    bool safe[max_panels]{},neg[max_panels]{};
    for (int j=0; j<N; ++j) {
        current_panel=j;
        Z r=tube(z,h);
        I x=r[0].value(),a=r[1].value(),y=r[2].value();
        REQUIRE(-32*unit<x.a && x.b<4*unit && -12*unit<a.a && a.b<12*unit);
        REQUIRE(-30*unit<y.a && y.b<0);
        safe[j]=x.b<-unit || x.a>-unit || a.a>0;
        neg[j]=a.b<0;

        // Degree n on the tube bounds the remainder of the degree n-1 sum.
        b.make(r,h,n);
        t.make(z,h,n-1);
        z={b.x[n],b.a[n],b.y[n]};
        sigma=sigma+b.clock[n];
        for (int i=0; i<n; ++i) {
            z[0]=z[0]+t.x[i];
            z[1]=z[1]+t.a[i];
            z[2]=z[2]+t.y[i];
            if (i>0) sigma=sigma+t.clock[i];
        }
    }
    while (prefix<N && neg[prefix]) ++prefix;
    while (suffix<N && neg[N-1-suffix]) ++suffix;
    REQUIRE(prefix>0 && suffix>0 && prefix+suffix<N);
    for (int j=prefix; j<N-suffix; ++j) REQUIRE(safe[j]);

    Point f(z);
    Z c=f.velocity(),cc=f.acceleration(z);
    std::cout<<N<<' '<<n<<' '<<prefix<<' '<<suffix<<'\n';
    for (S x:q) std::cout<<decimal(x)<<' ';
    std::cout<<'\n';
    for (S x:e) std::cout<<decimal(x)<<' ';
    std::cout<<'\n';
    sigma.emit();
    // Each component gives 15 closing entries, the endpoint velocity,
    // its four parameter derivatives and the endpoint acceleration.
    for (int i=0; i<3; ++i) {
        Jet g=z[i]-start[i];
        for (auto x:g.c) x.emit();
        c[i].value().emit();
        for (int j=0; j<4; ++j) c[i].d(j).emit();
        cc[i].value().emit();
    }
    REQUIRE(bool(std::cout));
}
