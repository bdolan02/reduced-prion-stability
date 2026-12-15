// Adapted from fold-threshold/profile.cpp for the descending fold.
// Delta = 6400*(gamma - gamma_plus), the positive side of recovery.
// All coefficients of X^k are ordinary Taylor coefficients (divided derivatives).
#include "validate.hpp"

struct Jet {
    array<I,4> a{};
    Jet()=default;
    Jet(int n){a[0]=n;}
    explicit Jet(const I& x){a[0]=x;}
    I& operator[](int i){return a.at(i);}
    const I& operator[](int i)const{return a.at(i);}
    Jet& operator+=(const Jet& z){
        for(int i=0;i<4;++i)a[i]+=z[i];
        return *this;
    }
    Jet& operator-=(const Jet& z){
        for(int i=0;i<4;++i)a[i]-=z[i];
        return *this;
    }
    friend Jet operator+(Jet a,const Jet& b){return a+=b;}
    friend Jet operator-(Jet a,const Jet& b){return a-=b;}
    friend Jet operator-(const Jet& x){return Jet()-x;}
    friend Jet operator*(const Jet& u,const Jet& v){
        Jet c;
        for(int i=0;i<4;++i)for(int j=0;j<=i;++j)c[i]+=u[j]*v[i-j];
        return c;
    }
    Jet& operator*=(const Jet& z){return *this=*this*z;}
    friend Jet operator/(Jet z,int n){
        for(I& x:z.a)x=x/n;
        return z;
    }
    friend Jet operator/(const Jet& u,const Jet& v){
        Jet r;
        for(int i=0;i<4;++i){
            I x=u[i];
            for(int j=1;j<=i;++j)x-=v[j]*r[i-j];
            r[i]=x/v[0];
        }
        return r;
    }
    friend Jet scalar_exp(const Jet& u){
        Jet r(scalar_exp(u[0]));
        for(int i=1;i<4;++i){
            I x;
            for(int j=1;j<=i;++j)x+=I(j)*u[j]*r[i-j];
            r[i]=x/i;
        }
        return r;
    }
};

using C=J<Jet,1>;
using State=V<C>;

// Normalize each panel to [0,1]. The panel duration itself can depend on X.
State enclose(const State& u,const C& gamma,const Jet& h){
    State box=u;
    const Jet time(I(0,I::scale));
    for(int attempt=0;attempt<32;++attempt){
        auto f=field(box,gamma);
        State next;
        bool ok=true;
        for(int i=0;i<3;++i){
            Jet x=u[i][0]+time*(h*f[i][0]);
            for(int j=0;j<4;++j){
                const I& b=box[i][0][j];
                const I& a=x[j];
                if(a.l<=b.l||a.u>=b.u)ok=false;
                mpz_class pad=((a.u-a.l)>>3)+16;
                next[i][0][j]=I(a.l-pad,a.u+pad);
            }
        }
        if(ok)return box;
        box=next;
    }
    throw runtime_error("jet tube");
}

V<I> coefficient(const Vec& q,int panels,int order,I k,I tau,I k2,I tau2,int degree){
    Jet H(q[0]),y(q[1]),T(q[2]);
    H[1]=1;y[1]=k;T[1]=tau;y[2]=k2;T[2]=tau2;
    State start{C(-1),C(H),C(y)},z=start;
    C gamma{Jet(q[3]/6400)};
    Jet h=T/panels;
    for(int i=0;i<panels;++i){
        auto box=enclose(z,gamma,h);
        auto tail=series(box,gamma,h,order,true);
        z=series(z,gamma,h,order-1,false);
        for(int j=0;j<3;++j)z[j]+=tail[j];
    }
    V<I> result;
    for(int i=0;i<3;++i){
        auto delta=z[i][0]-start[i][0];
        for(int j=0;j<=1;++j)check(delta[j].l<=0&&delta[j].u>=0,"fold tangent");
        result[i]=delta[degree];
    }
    return result;
}

void profile(const Vec& q,int panels,int order){
    auto d1=march<4>(q,panels,order);
    V<I> a,b,c,d;
    for(int i=0;i<3;++i){
        a[i]=d1.jac[i][0];b[i]=d1.jac[i][1];c[i]=d1.jac[i][2];d[i]=d1.jac[i][3];
    }
    I D=det3(b,c,d);
    I k=-det3(a,c,d)/D,tau=det3(a,b,d)/D;
    V<I> neg{I(0),I(-1),-k};
    I den=det3(b,c,neg);
    check(D.l>0&&den.u<0,"fold determinants");
    auto solve=[&](const V<I>& w){
        return V<I>{det3(w,c,neg)/den,det3(b,w,neg)/den,det3(b,c,w)/den};
    };
    auto u=coefficient(q,panels,order,k,tau,0,0,2);
    auto w=solve({-u[0],-u[1],-u[2]});
    I k2=w[0],tau2=w[1],A=w[2],B=-D/den;
    auto v=coefficient(q,panels,order,k,tau,k2,tau2,3);
    auto r=solve({-v[0],-v[1],I(2)*k2*A-v[2]});
    I cubic=r[2],period=q[2]*I(128),Pu=tau*I(128);
    I correction=(Pu+period*(A-cubic/A))/(I(2)*A);
    check(B.l>0&&A.l>0&&Pu.u<0,"orientation");
    std::cout<<"panels "<<panels<<" order "<<order<<"\n";
    for(auto [key,t]:std::initializer_list<std::pair<std::string,I>>{
        {"branch slope",k},{"period derivative",Pu},{"quadratic graph",k2},
        {"quadratic time",tau2},{"quadratic return",A},{"parameter",B},
        {"cubic return",cubic},{"log coefficient",correction}})
        std::cout<<key<<" "<<fmt(t,14)<<"\n";
}

I det4(const Mat& z){
    V<I> a,b,c,d;
    for(int i=0;i<3;++i){a[i]=z[i][0];b[i]=z[i][1];c[i]=z[i][2];d[i]=z[i][3];}
    return -z[3][0]*det3(b,c,d)+z[3][1]*det3(a,c,d)-z[3][2]*det3(a,b,d)+z[3][3]*det3(a,b,c);
}
void refine(Vec& q){
    // Apply the mean derivative identity between this center and the root in CENTRAL.md.
    const I radius=I::decimal("0."+std::string(21,'0')+"1");
    const I small=I::decimal("0."+std::string(25,'0')+"1");
    Vec full=q;
    for(I& x:full)x+=I(-radius.u,radius.u);
    auto J=march<10>(full,288,38).jac;
    I den=det4(J);
    check(den.u<0,"augmented derivative");
    auto err=march<10>(q,352,52).v;
    for(int i=0;i<4;++i){
        Mat temp=J;
        for(int j=0;j<4;++j)temp[j][i]=err[j];
        I delta=det4(temp)/den;
        check(magnitude(delta).u<small.l,"correction outside 1e-26");
        q[i]-=delta;
        check(q[i].u-q[i].l<I::decimal("0."+std::string(33,'0')+"1").l,"refinement width");
        std::cout<<"refined coordinate "<<i<<" "<<fmt(q[i],34)<<"\n";
    }
}
int main(int argc,char** argv){
    try{
        check(argc==2,"fold seed required");
        std::ifstream input(argv[1]);
        Vec q;
        for(int i=0;i<5;++i){
            string value;
            check(bool(input>>value),"fold seed");
            I v=I::decimal(value);
            if(i==3){check(v.l==0&&v.u==0,"p at the fold");continue;}
            q[i<3?i:3]=v;
        }
        std::string extra;
        check(!(input>>extra),"seed end");
        refine(q);
        profile(q,288,40);
        profile(q,320,42);
        std::cout<<"PASS upper cubic return calculation\n";
        return std::cout.good()?0:3;
    }catch(const std::exception& e){
        std::cerr<<"FAIL "<<e.what()<<"\n";
        return 1;
    }
}
