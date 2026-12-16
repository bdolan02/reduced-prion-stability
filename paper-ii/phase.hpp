// Paper II calculations. Brandon R. Dolan / OpenAI Codex (GPT-6).
// Gabriel ODE in Taprooted coordinates. Uses bdolan02 periodic-fold headers.
#pragma once
#include "models.hpp"
#include <utility>
namespace phase {
using std::cout;
using std::endl;
using std::to_string;
using B=V<I>; using A=V<B>;
I dec(const string&s){return I::decimal(s);}
I tiny(int n){return dec("0."+string(n-1,'0')+"1");}
I hull(const I&a,const I&b){return I(std::min(a.l,b.l),std::max(a.u,b.u));}
I mag(const I&a){auto t=std::max(mpz_class(-a.l),a.u);return {t,t};}
I ball(const I&a){auto t=mag(a);return {-t.u,t.u};}
I midpoint(const I&a){mpz_class t=(a.l+a.u)>>1;return {t,t};}
I isqrt(const I&a){
    check(a.l>0,"nonpositive sqrt");
    mpz_class lo=sqrt(mpz_class(a.l*I::scale)),hi=sqrt(mpz_class(a.u*I::scale));
    return {lo,hi+1};
}
I intersect(const I&a,const I&b){return {std::max(a.l,b.l),std::min(a.u,b.u)};}
void inner(const I&a,const string&lo,const string&hi,const string&label){
    check(a.l>dec(lo).u&&a.u<dec(hi).l,label+" "+fmt(a,19));
}
void small(const I&a,const string&hi,const string&label){
    check(mag(a).u<dec(hi).l,label+" "+fmt(a,18));
}
I maxup(const I&a,const I&b){mpz_class h=std::max(a.u,b.u);return {h,h};}
string show(const B&v,int n=9){return fmt(v[0],n)+" "+fmt(v[1],n)+" "+fmt(v[2],n);}
B e(int j){B b{};b[j]=1;return b;}
A eye(){return {e(0),e(1),e(2)};}
I dot(const B&u,const B&v){return u[0]*v[0]+u[1]*v[1]+u[2]*v[2];}
B column(const A&a,int j){return {a[0][j],a[1][j],a[2][j]};}
B mul(const A&a,const B&v){return {dot(a[0],v),dot(a[1],v),dot(a[2],v)};}
B mul(const B&v,const A&a){return {dot(v,column(a,0)),dot(v,column(a,1)),dot(v,column(a,2))};}
A mul(const A&a,const A&b){return {mul(a[0],b),mul(a[1],b),mul(a[2],b)};}
B operator+(const B&v,const B&w){return {v[0]+w[0],v[1]+w[1],v[2]+w[2]};}
B operator-(const B&v,const B&w){return {v[0]-w[0],v[1]-w[1],v[2]-w[2]};}
B operator*(const I&c,const B&v){return {c*v[0],c*v[1],c*v[2]};}
B ab(const B&v){return {mag(v[0]),mag(v[1]),mag(v[2])};}
B box(const B&v){return {ball(v[0]),ball(v[1]),ball(v[2])};}
B sup(const B&v,const B&w){return {maxup(v[0],w[0]),maxup(v[1],w[1]),maxup(v[2],w[2])};}
A ab(const A&a){return {ab(a[0]),ab(a[1]),ab(a[2])};}
A err(const A&a,const A&b){return {ab(a[0]-b[0]),ab(a[1]-b[1]),ab(a[2]-b[2])};}
template<int D> J<I,D> gammaj(){return J<I,D>(I(1)/640);}
template<int D> B val(const Z<D>&z){return {z[0][0],z[1][0],z[2][0]};}
template<int D> A jac(const Z<D>&z){
    static_assert(D>=4);A m;for(int i=0;i<3;i++)for(int j=0;j<3;j++)m[i][j]=z[i][j+1];
    return m;
}
template<int D> Z<D> init(const B&b){
    Z<D> z;
    for(int i=0;i<3;i++){
        z[i][0]=b[i];if constexpr(D>=4)z[i][1+i]=1;
    }
    return z;
}
B rhs(const B&b){return val(field(init<1>(b),gammaj<1>()));}
A linear(const B&b){return jac(field(init<4>(b),gammaj<4>()));}
I V0(const B&z){return I(8192)+I(64)*z[1]-scalar_exp(z[0])/2;}
I D0(const B&z){return I(1)+I(256)*scalar_exp(z[2]);}
template<int D> Z<D> step(const Z<D>&z,const Z<D>&region,const I&h,int order){
    auto g=gammaj<D>();
    auto r=series(z,g,h,order-1,false),q=series(region,g,h,order,true);
    for(int i=0;i<3;i++)r[i]+=q[i];
    return r;
}
template<int D> Z<D> step(const Z<D>&z,const I&h,int order){
    check(h.l>=0,"step time");if(h.u==0)return z;
    return step(z,tube(z,gammaj<D>(),h),h,order);
}
template<int D> Z<D> symtube(const Z<D>&z,const I&rad){
    auto b=z;const I span=ball(rad);
    for(int n=0;n<28;n++){
        const auto f=field(b,gammaj<D>());
        bool ok=true;Z<D> next;
        for(int i=0;i<3;i++)for(int j=0;j<D;j++){
            I v=z[i][j]+span*f[i][j];
            if(v.l<=b[i][j].l||v.u>=b[i][j].u)ok=false;
            mpz_class p=((v.u-v.l)>>3)+32;
            next[i][j]=I(v.l-p,v.u+p);
        }
        if(ok)return b;
        b=next;
    }
    throw runtime_error("Picard +/- inclusion");
}
template<int D> Z<D> project(const Z<D>&z,const I&rad,I *dt=nullptr){
    auto b=symtube(z,rad);
    I speed=rhs(val(b))[0];
    check(rad.l>0&&speed.u<0&&mag(z[0][0]+I(1)).u<(-speed*rad).l,"signed projection");
    I t=intersect((-I(1)-z[0][0])/speed,ball(rad));
    auto r=step(z,b,t,9);
    r[0][0]=I(-1);
    if(dt)*dt=t;
    return r; // jets here are fixed-time derivatives evaluated at the hitting time
}
struct Orbit{
    B s; I L; B f;
    explicit Orbit(const string&path){
        std::ifstream in(path);
        string a,b,c,d,junk;
        check(bool(in>>a>>b>>c>>d)&&!(in>>junk)&&in.eof(),"seed");
        I rad=ball(tiny(46));s={I(-1),dec(a)+rad,dec(b)+rad};L=dec(c)+rad;
        check(dec(d).l==10*I::scale&&dec(d).u==10*I::scale,"r");f=rhs(s);
    }
};
struct Linear{
    B n; I q,lambda,mu,tau;
    explicit Linear(const Orbit&o,const A&j){
        B H=j[1]-(o.f[1]/o.f[0])*j[0],Y=j[2]-(o.f[2]/o.f[0])*j[0];
        I a=H[1],b=H[2],c=Y[1],d=Y[2],delta=isqrt((a-d)*(a-d)+I(4)*b*c);
        lambda=(a+d+delta)/2;mu=(a+d-delta)/2;
        inner(lambda,"1.70396412517","1.70396412518","Lambda");
        inner(mu,".04054826839",".04054826840","mu");
        q=b/(mu-a);
        n={-(o.f[1]-q*o.f[2])/o.f[0],1,-q};
        tau=dot(j[0],{I(0),q,I(1)})/o.f[0];
    }
    void print()const{
        cout<<"Lambda "<<fmt(lambda,19)<<" mu "<<fmt(mu,19)<<"\n";
        cout<<"normal "<<show(n,18)<<" tau "<<fmt(tau,17)<<endl;
    }
};
}
