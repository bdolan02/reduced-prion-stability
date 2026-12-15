// Independent fixed-final-time flow on a multivariate quotient algebra.
// bdolan02, AI-assisted with OpenAI Codex (GPT-6).
// Gabriel's ODE, normalized after Taprooted. Earlier numerical work by 147as001.
// Independent from the primary shooting code. Requires C++20 and GMP/GMPXX.
#include <array>
#include <vector>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <gmpxx.h>
using namespace std;
using Z=mpz_class;
constexpr int bits=252;
const Z unit=Z(1)<<bits;
void need(bool p,const char *what){if(!p)throw runtime_error(what);}
Z divup(const Z& n,const Z& d){need(d>0,"denominator");return -Z((-n)/d) + ((n>0 && n%d!=0)?1:0);}
Z divdn(const Z& n,const Z& d){return -divup(-n,d);}
struct Ball{
    Z c,r;
    Ball(long n=0):c(unit*n){}
    Ball(Z a,Z e):c(a),r(e){need(e>=0,"radius");}
    Z low()const{return c-r;}
    Z high()const{return c+r;}
    static Ball bounds(Z a,Z b){need(b>=a,"bounds");Z t=(a+b)>>1;return {t,b-t};}
    Ball& operator+=(const Ball&b){c+=b.c;r+=b.r;return *this;}
    Ball& operator-=(const Ball&b){c-=b.c;r+=b.r;return *this;}
    friend Ball operator-(const Ball&a){return {-a.c,a.r};}
    friend Ball operator+(Ball a,const Ball&b){return a+=b;}
    friend Ball operator-(Ball a,const Ball&b){return a-=b;}
    friend Ball operator*(const Ball&a,long n){return {a.c*n,a.r*(n<0?-n:n)};}
    friend Ball operator*(const Ball&a,const Ball&b){
        Z p=a.c*b.c;
        Z e=abs(a.c)*b.r+abs(b.c)*a.r+a.r*b.r;
        return {p>>bits,(e>>bits)+2};
    }
    friend Ball operator/(const Ball&a,long n){
        need(n>0,"integer division");
        return {a.c/n,a.r/n+2};
    }
    Ball recip()const{
        if(high()<0)return -(-*this).recip();
        need(low()>0,"zero division");
        return bounds(divdn(unit*unit,high()),divup(unit*unit,low()));
    }
};
Ball seed(string s,int prec){
    need(!s.empty(),"empty seed token");
    bool neg=s.front()=='-'; if(neg)s.erase(0,1);
    auto pos=s.find('.');need(pos!=string::npos,"decimal point");
    s.erase(pos,1);
    need(!s.empty()&&s.find_first_not_of("0123456789")==string::npos,"seed digits");
    Z t=Z(s,10)*unit,den,p;
    if(neg)t=-t;
    mpz_ui_pow_ui(den.get_mpz_t(),10,s.size()-pos);
    mpz_ui_pow_ui(p.get_mpz_t(),10,prec);
    return {t/den,2+unit/p};
}
Ball ex(const Ball& a){
    need(abs(a.c)+a.r<=32*unit,"exponential argument");
    Ball x=a/128,v=1;
    // independent forward summation through degree 48
    Ball t=1;
    for(int j=1;j<=48;j++){t=t*x/j;v+=t;}
    ++v.r;
    for(int j=0;j<7;++j)v=v*v;
    return v;
}
// First and selected second Taylor coefficients in the nonsheared chart.
// Slots 0,1,...,7 give 1,X0,y0,r,A,B,beta,p.
// Slots 8,...,14 contain X0 times all seven variables.
// Slots 15,...,20 contain y0 times variables y0 through p.
// Products of other monomials are dropped as an ideal. The two repeated
// second directions therefore require multiplication by 2 on extraction.
constexpr int width=21;
struct Pair{int i,j,k;};
constexpr auto product(){
    array<Pair,65> factors{};
    int n=0;
    for(int i=0;i<width;i++){
        factors[n++]={i,0,i};
        if(i!=0)factors[n++]={0,i,i};
    }
    int k=8;
    for(int i=1;i<=2;i++)for(int j=i;j<=7;j++){
        factors[n++]={i,j,k};
        if(i!=j)factors[n++]={j,i,k};
        ++k;
    }
    if(n!=65||k!=width)throw 1;
    return factors;
}
constexpr auto factors=product();
struct Jet{
    array<Ball,width> q{};
    Jet(Ball a=Ball(0),int j=0){q[0]=a;if(j)q.at(j)=1;}
    Ball& operator[](int i){return q.at(i);}
    const Ball& operator[](int i)const{return q.at(i);}
    Jet& operator+=(const Jet& b){for(int i=0;i<width;i++)q[i]+=b[i];return *this;}
    Jet& operator-=(const Jet& b){for(int i=0;i<width;i++)q[i]-=b[i];return *this;}
    friend Jet operator+(Jet a,const Jet&b){return a+=b;}
    friend Jet operator-(Jet a,const Jet&b){return a-=b;}
    friend Jet operator*(Jet a,long n){for(auto& c:a.q)c=c*n;return a;}
    friend Jet operator/(Jet a,long n){for(auto& c:a.q)c=c/n;return a;}
    friend Jet operator*(Jet a,const Ball& n){for(auto& c:a.q)c=c*n;return a;}
    friend Jet operator*(const Jet& a,const Jet& b){
        Jet s;
        for(auto t:factors)s[t.k]+=a[t.i]*b[t.j];
        return s;
    }
    Jet nil()const{Jet u=*this;u[0]=Ball(0);return u;}
    Jet exp()const{
        Jet u=nil();
        return (Jet(Ball(1))+u+u*u/2)*ex(q[0]);
    }
    Jet inverse()const{
        Ball c=q[0].recip();
        Jet u=nil()*c;
        return (Jet(Ball(1))-u+u*u)*c;
    }
};
struct Parameters{
    Jet A{Ball(1),4},B{Ball(1),5},beta{Ball(256)/513,6},p{Ball(0),7},gamma;
    Parameters(const Ball& r):gamma(Jet(r,3)/6400){}
};
using State=array<Jet,3>;
using Series=vector<State>;
const Jet one(Ball(1));
// Coordinates are (x,X,y) throughout. X=(w/alpha0-1)*128.
// E=e^x, R=exp((1-p)y+p x), W=exp(gamma(x-y)), P=w/(alpha+257 beta R).
Series series(const State& z,const Parameters& p,int n){
    Series u(n+1);u[0]=z;
    vector<Jet>E(n),R(n),W(n),D(n),P(n),U(n+1),V(n+1),S(n+1);
    E[0]=z[0].exp();
    R[0]=((one-p.p)*z[2]+p.p*z[0]).exp();
    W[0]=(p.gamma*(z[0]-z[2])).exp();
    Jet inv;
    for(int i=0;i<n;i++){
        if(i){
            for(int j=1;j<=i;j++){
                E[i]+=E[i-j]*U[j]; R[i]+=R[i-j]*S[j];
                W[i]+=W[i-j]*(U[j]-V[j]);
            }
            E[i]=E[i]/i;R[i]=R[i]/i;W[i]=p.gamma*W[i]/i;
        }
        Jet id(Ball(i==0)),N=id+u[i][1]/128;
        D[i]=((one-p.beta)*id+p.beta*R[i]*257)*513/257;
        if(!i){need(D[i][0].low()>0,"positive denominator");inv=D[0].inverse();}
        Jet numer=N;
        for(int j=1;j<=i;j++)numer-=D[j]*P[i-j];
        P[i]=numer*inv;
        Jet consumption;
        for(int j=0;j<=i;j++)consumption+=E[j]*P[i-j];
        auto change=(p.A+p.B/513)*id*513/257-p.A*N-p.B*consumption;
        U[i+1]=(P[i]-id)*128;
        V[i+1]=(W[i]-id)*128;
        S[i+1]=(one-p.p)*V[i+1]+p.p*U[i+1];
        u[i+1]={U[i+1]/(i+1),change/(i+1),V[i+1]/(i+1)};
    }
    return u;
}
int maxiter=0;
State box(const State& z,const Parameters& p,const Ball& h){
    State b=z;
    Ball time=Ball::bounds(0,h.high());
    for(int j=1;j<=40;j++){
        State v=series(b,p,1).at(1);
        bool ok=true;
        State test=b;
        for(int i=0;i<3;i++){
            Jet r=z[i]+v[i]*time;
            for(int k=0;k<width;k++){
                const Ball& old=b[i][k];
                Ball t=r[k];
                if(abs(t.c-old.c)+t.r>=old.r)ok=false;
                t.r+=t.r/5+51;
                test[i][k]=t;
            }
        }
        if(ok){maxiter=max(maxiter,j);return b;}
        b=test;
    }
    throw runtime_error("tube");
}
void save(const Ball&a){cout<<a.c<<" "<<a.r<<"\n";}
int main(int argc,char**argv){
    try{
        need(argc==2,"one four-coordinate seed required");
        ifstream in(argv[1]);constexpr int np=400,order=38;
        array<Ball,4> q;string value;
        for(auto& a:q){need(bool(in>>value),"seed");a=seed(value,22);}
        need(!(in>>value),"extra");
        Parameters p(q[3]);
        Ball X0=q[0]-ex(Ball(-1))/128;
        State z{Jet(Ball(-1)),Jet(X0,1),Jet(q[1],2)};
        Ball h=q[2]/np;need(h.low()>0,"duration");
        for(int j=0;j<np;j++){
            try{
                State b=box(z,p,h);
                need(b[1][0].low()>-128*unit,"positive density");
                auto s=series(z,p,order-1);
                auto v=series(b,p,order).back();
                for(int i=order-1;i>=0;i--)for(int a=0;a<3;a++)v[a]=v[a]*h+s[i][a];
                z=v;
            }catch(const exception&e){cerr<<"panel "<<j<<" ";throw;}
        }
        cerr<<"strict inclusions "<<np<<" max tube iterations "<<maxiter<<"\n";
        cout<<bits<<" "<<np<<" "<<order<<" 22\n";
        for(auto&a:q)save(a);
        save(X0);
        auto w=series(z,p,2);
        for(auto&t:w)for(auto&a:t)for(auto&b:a.q)save(b);
        return 0;
    }catch(const exception&e){cerr<<"FAIL "<<e.what()<<"\n";return 1;}
}
