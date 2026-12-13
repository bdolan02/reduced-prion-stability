// Separate interval verifier for fixed-time periodic shooting and its fold.
// C++17 plus GMP. No floating-point operations, numerical ODE libraries or input files.
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>

using namespace std;
using Z = mpz_class;
void check(bool ok, const string& why) { if (!ok) throw runtime_error(why); }

// Endpoints are signed integers in units of 2^(-bits).
constexpr int bits=192;
const Z unit=Z(1)<<bits;
Z down(const Z& a, const Z& b) {
    Z z; mpz_fdiv_q(z.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t()); return z;
}
Z up(const Z& a, const Z& b) { return -down(-a,b); }
struct I {
    Z l,u;
    I(long a=0): l(unit*a),u(l) {}
    I(const Z& a,const Z& b): l(a),u(b) {check(a<=b,"reversed endpoints");}
    static I point(const Z& a) {return I(a,a);}
    static I dec(string s) {
        auto p=s.find('.');
        Z den=1;
        if (p!=string::npos) {
            for (size_t k=p+1;k<s.size();++k) den*=10;
            s.erase(p,1);
        }
        Z num=unit*Z(s,10);
        return I(down(num,den),up(num,den));
    }
    I mid() const {return point((l+u)>>1);}
    Z mag() const {return max(Z(-l),u);}
    friend I operator+(const I& a,const I& b) {return I(a.l+b.l,a.u+b.u);}
    friend I operator-(const I& a,const I& b) {return I(a.l-b.u,a.u-b.l);}
    friend I operator-(const I& a) {return I(-a.u,-a.l);}
    friend I operator*(const I& a,const I& b) {
        Z L,U;
        if (a.l>=0) {
            if (b.l>=0) {L=a.l*b.l; U=a.u*b.u;}
            else if (b.u<=0) {L=a.u*b.l; U=a.l*b.u;}
            else {L=a.u*b.l; U=a.u*b.u;}
        } else if (a.u<=0) {
            if (b.l>=0) {L=a.l*b.u; U=a.u*b.l;}
            else if (b.u<=0) {L=a.u*b.u; U=a.l*b.l;}
            else {L=a.l*b.u; U=a.l*b.l;}
        } else {
            if (b.l>=0) {L=a.l*b.u; U=a.u*b.u;}
            else if (b.u<=0) {L=a.u*b.l; U=a.l*b.l;}
            else {L=min(Z(a.l*b.u),Z(a.u*b.l)); U=max(Z(a.l*b.l),Z(a.u*b.u));}
        }
        // GMP shifts of signed mpz_class round toward minus infinity.
        return I(L>>bits,-((-U)>>bits));
    }
    friend I operator*(const I& a,long n) {
        return n>=0 ? I(a.l*n,a.u*n) : I(a.u*n,a.l*n);
    }
    friend I operator/(const I& a,long n) {
        check(n>0,"integer divisor"); return I(down(a.l,n),up(a.u,n));
    }
    friend I operator/(const I& a,const I& b) {
        if (b.u<0) return (-a)/(-b);
        check(b.l>0,"interval divisor contains zero");
        return I(down(a.l*unit,a.l>=0?b.u:b.l),up(a.u*unit,a.u>=0?b.l:b.u));
    }
    friend ostream& operator<<(ostream& out,const I& a) {
        const Z scale("100000000000000000000");
        auto fixed=[](const Z& n) {
            string d=Z(abs(n)).get_str();
            if(d.size()<=20) d.insert(0,21-d.size(),'0');
            d.insert(d.size()-20,".");
            return n<0?"-"+d:d;
        };
        return out<<"["<<fixed(down(a.l*scale,unit))<<","<<fixed(up(a.u*scale,unit))<<"]";
    }
};
I sym(const Z& r) { return I(-r,r); }
I mag(const I& a) {return I::point(a.mag());}
I positive_root(const I& a) {
    check(a.l>0,"positive discriminant");
    Z l=a.l*unit,u=a.u*unit;
    mpz_sqrt(l.get_mpz_t(),l.get_mpz_t());
    mpz_sqrt(u.get_mpz_t(),u.get_mpz_t());
    return I(l,u+1);
}
I expo(const I& a) {
    check(a.mag()<=unit*64,"exp domain");
    auto endpoint=[](const Z& v) {
        I t=I::point(v)/256, s=1;
        for(int j=99;j>=1;--j) s=1+t*s/j;
        s=s+sym(1); // absolute tail <= 2*(1/4)^100 < 2^-192
        for(int j=0;j<8;++j) s=s*s;
        return s;
    };
    return I(endpoint(a.l).l,endpoint(a.u).u);
}

// Products and quotients of derivatives, with true (unscaled) second partials.
// The independent variables here are H0, y0, and optionally r. Time is separate.
template<int m,bool second=false> struct Jet {
    static constexpr int size=1+m+(second?m*(m+1)/2:0);
    array<I,size> v;
    Jet(const I& a=0) {v[0]=a;}
    Jet(long a):Jet(I(a)){}
    static int idx(int i,int j) {
        if (i>j) swap(i,j);
        return 1+m+j*(j+1)/2+i;
    }
    const I& val() const {return v[0];}
    I& d(int i) {return v[1+i];}
    const I& d(int i) const {return v[1+i];}
    I& dd(int i,int j) {return v[idx(i,j)];}
    const I& dd(int i,int j) const {return v[idx(i,j)];}
    friend Jet operator+(Jet a,const Jet& b) {
        for(int k=0;k<size;++k) a.v[k]=a.v[k]+b.v[k];
        return a;
    }
    friend Jet operator-(Jet a,const Jet& b) {
        for(int k=0;k<size;++k) a.v[k]=a.v[k]-b.v[k];
        return a;
    }
    friend Jet operator*(Jet a,long n) {
        for(I& s:a.v) s=s*n;
        return a;
    }
    friend Jet operator*(Jet a,const I& b) {
        for(I& s:a.v) s=s*b;
        return a;
    }
    friend Jet operator/(Jet a,long n) {
        for(I& s:a.v) s=s/n;
        return a;
    }
    friend Jet operator*(const Jet& a,const Jet& b) {
        Jet c(a.val()*b.val());
        for(int i=0;i<m;++i) c.d(i)=a.d(i)*b.val()+a.val()*b.d(i);
        if constexpr(second) for(int j=0;j<m;++j) for(int i=0;i<=j;++i)
            c.dd(i,j)=a.dd(i,j)*b.val()+a.val()*b.dd(i,j)+a.d(i)*b.d(j)+a.d(j)*b.d(i);
        return c;
    }
    friend Jet operator/(const Jet& a,const Jet& b) {
        Jet c(a.val()/b.val());
        for(int i=0;i<m;++i) c.d(i)=(a.d(i)-c.val()*b.d(i))/b.val();
        if constexpr(second) for(int j=0;j<m;++j) for(int i=0;i<=j;++i)
            c.dd(i,j)=(a.dd(i,j)-c.val()*b.dd(i,j)-c.d(i)*b.d(j)-c.d(j)*b.d(i))/b.val();
        return c;
    }
    friend Jet expjet(const Jet& a) {
        Jet c(expo(a.val()));
        for(int i=0;i<m;++i) c.d(i)=c.val()*a.d(i);
        if constexpr(second) for(int j=0;j<m;++j) for(int i=0;i<=j;++i)
            c.dd(i,j)=c.val()*(a.dd(i,j)+a.d(i)*a.d(j));
        return c;
    }
};

constexpr int degree=40, grid=65536, invRad=16384; // complex time radius = 8 steps
using Vec=array<I,4>;
using Mat=array<Vec,4>;
template<class T> using Triple=array<T,3>;
template<class J> Triple<J> exponentials(const Triple<J>& z,const J& r) {
    return {expjet(z[0]),expjet(z[2])*32768,expjet((z[0]-z[2])*r/6400)};
}
template<class J> Triple<J> field(const Triple<J>& z,const J& r) {
    auto e=exponentials(z,r);
    return {(z[1]*128-e[0]-e[1]*128)/(128+e[1]),
            1-(z[1]*128+e[0]*16383)/16384,(e[2]-1)*128};
}

// A posteriori test of an analytic extension in time and local perturbations.
// The initial condition as a function of perturbations is its degree-1 or
// degree-2 Taylor polynomial. This suffices for derivatives through that order.
template<int m,bool second>
int advance(Triple<Jet<m,second>>& z,const Jet<m,second>& r,const I& left,int& phase) {
    using J=Jet<m,second>;
    auto e=exponentials(z,r);
    I x=z[0].val(), H=z[1].val(), y=z[2].val();
    int rx=1,ex=3;
    while(rx<8 && x.u<=-(rx+1)*unit) {++rx; ex*=3;}
    Triple<int> R={rx,4,1};
    I A=I(1)/invRad;
    I E=mag(e[0].val())*ex, K=mag(e[1].val())*3, B=mag(H)+R[1];
    I arg=(mag(r.val())+A)*(mag(x-y)+R[0]+R[2])/6400;
    check(K.u<128*unit && arg.u<unit,"analytic domain");
    Triple<I> M={(B*128+E+K*128)/(128-K),1+B/128+E,arg*128/(1-arg)};
    Z ticks=grid;
    for(int j=0;j<3;++j) {
        I D;
        for(int k=1;k<J::size;++k)
            D=D+mag(z[j].v[k])*(k<=m?A:A*A); // mixed and diagonal bounds
        check(M[j].u>0 && D.u<R[j]*unit,"analytic initial data");
        Z cap=down((R[j]*unit-D.u)*grid-1,8*M[j].u);
        ticks=min(ticks,cap);
    }
    check(ticks>0 && left.l>0,"step size");
    I h=I::point(ticks*(unit/grid));
    if (left.l<=h.u && left.u>h.u) {
        ticks/=2;
        h=I::point(ticks*(unit/grid));
        check(h.l>0,"last full step");
    }
    bool final=left.u<=h.u;
    check(h.l==h.u && (final || left.l>h.u),"time subdivision");
    I u=final?left/h:I(1);
    check(u.l>0 && u.u<=unit,"last step");

    // For the real step, |z_j(s)-z_j(0)| <= R_j/7 by Cauchy.
    Triple<I> tube;
    for(int j=0;j<3;++j) tube[j]=z[j].val()+sym(up(R[j]*unit,7));
    check(tube[0].u<5*unit && tube[1].l>-16*unit,"coordinate domain");
    bool downwards=tube[1].u<0;
    bool misses=tube[0].l>-unit || tube[0].u<-unit || tube[1].l>0;
    if (phase==0 && !downwards) phase=1;
    if (phase==1 && !misses) phase=2;
    check(phase!=2 || downwards,"extra crossing not excluded");

    // Series in u, with physical time increment h*u. A_n,B_n,C_n are
    // coefficients of the physical velocities, not of dz/du.
    array<J,degree> a,c,Eser,Kser,Wser;
    Eser[0]=e[0]; Kser[0]=e[1]; Wser[0]=e[2];
    J Hn=z[1], den=128+Kser[0], gamma=r/6400;
    I power=1;
    for(int n=0;n<degree;++n) {
        J num=Hn*128-Eser[n]-Kser[n]*128;
        for(int k=1;k<=n;++k) num=num-Kser[k]*a[n-k];
        a[n]=num/den;
        J b=J(n==0?1:0)-(Hn*128+Eser[n]*16383)/16384;
        c[n]=(Wser[n]-(n==0?1:0))*128;
        power=power*u;
        I hq=h/(n+1);
        Hn=b*hq;
        z[0]=z[0]+a[n]*(hq*power);
        z[1]=z[1]+Hn*power;
        z[2]=z[2]+c[n]*(hq*power);
        if(n+1==degree) break;
        J p,q,t;
        for(int k=0;k<=n;++k) {
            p=p+a[k]*Eser[n-k];
            q=q+c[k]*Kser[n-k];
            t=t+(a[k]-c[k])*Wser[n-k];
        }
        Eser[n+1]=p*hq;
        Kser[n+1]=q*hq;
        Wser[n+1]=(gamma*t)*hq;
    }
    // Sum_{n>degree} 8^-n = 8^-degree/7. At order 2 allow a
    // factor 2 for conversion of a pure coefficient to a partial.
    for(int j=0;j<3;++j) for(int k=0;k<J::size;++k) {
        long scale=k==0?1:(k<=m?invRad:2L*invRad*invRad);
        Z err=up(unit*R[j]*scale,Z(7)<<(3*degree));
        z[j].v[k]=z[j].v[k]+sym(err);
    }
    return final?0:static_cast<int>(ticks.get_si());
}

I det(const Mat& a,int n);
I cofactor(const Mat& a,int n,int i,int j) {
    Mat b;
    for(int k=0;k<n;++k) if(k!=i)
        for(int l=0;l<n;++l) if(l!=j) b[k-(k>i)][l-(l>j)]=a[k][l];
    I d=det(b,n-1);
    return (i+j)%2?-d:d;
}
I det(const Mat& a,int n) {
    if(n==1) return a[0][0];
    I d;
    for(int j=0;j<n;++j) d=d+a[0][j]*cofactor(a,n,0,j);
    return d;
}
struct Shot {
    Vec value;
    Mat jac;
    int steps=0;
};
template<int m,bool second=false> Shot shoot(const Vec& q) {
    using J=Jet<m,second>;
    static_assert(m==0 || m==2 || m==3);
    static_assert(!second || m==3);
    Triple<J> z={-1,q[0],q[1]};
    J r(q[3]);
    if constexpr(m>=2) {z[1].d(0)=1; z[2].d(1)=1;}
    if constexpr(m==3) r.d(2)=1;
    check(q[0].u<0 && q[2].l>0 && q[3].l>0,"shooting domain");
    I left=q[2];
    int phase=0;
    Shot shot;
    for(;;) {
        check(++shot.steps<=4096,"step budget");
        int ticks=advance(z,r,left,phase);
        if(!ticks) break;
        left=left-I(ticks)/grid;
    }
    check(phase==2,"terminal downward arc");
    shot.value={z[0].val()+1,z[1].val()-q[0],z[2].val()-q[1],0};
    if constexpr(m>=2) {
        auto f=field(z,r);
        for(int i=0;i<3;++i) {
            for(int j=0;j<2;++j) shot.jac[i][j]=z[i].d(j)-(i==j+1?1:0);
            shot.jac[i][2]=f[i].val();
            if constexpr(m==3) shot.jac[i][3]=z[i].d(2);
        }
        shot.value[3]=det(shot.jac,3);
        if constexpr(second) {
            Triple<Jet<1>> w;
            for(int i=0;i<3;++i) {
                w[i]=z[i].val();
                w[i].d(0)=f[i].val();
            }
            auto acc=field(w,Jet<1>(r.val()));
            // Differentiate det[G_H,G_y,G_L] by columns. q order is H,y,L,r.
            for(int k=0;k<4;++k) {
                int u=k==3?2:k;
                for(int j=0;j<3;++j) {
                    Mat a=shot.jac;
                    for(int i=0;i<3;++i) {
                        if(j==2) a[i][j]=k==2?acc[i].d(0):f[i].d(u);
                        else a[i][j]=k==2?f[i].d(j):z[i].dd(j,u);
                    }
                    shot.jac[3][k]=shot.jac[3][k]+det(a,3);
                }
            }
        }
    }
    return shot;
}

// For T(q)=q-C*F(q), test ||DT||_infty <= b < 1 on the box,
// and ||T(center)-center||_infty / radius + b < 1.
void contraction(const Vec& f,const Mat& jac,int n,const I& radius) {
    Mat a,c;
    for(int i=0;i<n;++i) for(int j=0;j<n;++j) a[i][j]=jac[i][j].mid();
    I d=det(a,n);
    for(int i=0;i<n;++i) for(int j=0;j<n;++j) c[i][j]=(cofactor(a,n,j,i)/d).mid();
    Z b=0,shift=0;
    for(int i=0;i<n;++i) {
        I h;
        for(int k=0;k<n;++k) h=h+c[i][k]*f[k];
        shift=max(shift,h.mag());
        Z rowsum=0;
        for(int j=0;j<n;++j) {
            I aij(i==j?1:0);
            for(int k=0;k<n;++k) aij=aij-c[i][k]*jac[k][j];
            rowsum+=aij.mag();
        }
        b=max(b,rowsum);
    }
    I bound=I::point(b), offset=I::point(shift)/radius;
    cout<<"  derivative bound "<<bound<<", relative shift bound "<<offset<<"\n";
    check((bound+offset).u<unit,"shooting contraction");
}

enum class Kind {attracting,saddle,fold};
Vec verify(const string& label,Kind kind,const Vec& center) {
    constexpr int p=65;
    I radius=I::point(unit>>p);
    bool fold=kind==Kind::fold;
    int n=fold?4:3;
    Vec box=center;
    for(int j=0;j<n;++j) box[j]=box[j]+sym(radius.u);
    cout<<label<<" with radius 2^-"<<p<<" in "<<n<<" variables\n";
    cout<<"  H0 "<<box[0]<<" y0 "<<box[1]<<"\n  L "<<box[2]<<" r "<<box[3]<<"\n";
    cout<<"  period "<<box[2]*128<<" gamma "<<box[3]/6400<<endl;
    Shot central=fold?shoot<3>(center):shoot<0>(center);
    Shot whole=fold?shoot<3,true>(box):shoot<2>(box);
    cout<<"  steps at center / on box "<<central.steps<<" / "<<whole.steps<<"\n";
    contraction(central.value,whole.jac,n,radius);
    auto& a=whole.jac;
    I fx=a[0][2];
    check(fx.u<0,"transverse return");
    Mat P;
    for(int i=0;i<2;++i) for(int j=0;j<2;++j)
        P[i][j]=a[i+1][j]+(i==j?1:0)-a[i+1][2]*a[0][j]/fx;
    I trace=P[0][0]+P[1][1], delta=det(P,2);
    I plus=1-trace+delta, minus=1+trace+delta;
    cout<<"  x velocity "<<fx<<"\n  return trace "<<trace<<", determinant "<<delta<<"\n";
    cout<<"  p(1) "<<plus<<" p(-1) "<<minus<<"\n";
    I diff=positive_root(trace*trace-delta*4);
    I small=(trace-diff)/2,large=(trace+diff)/2;
    cout<<"  multipliers "<<small<<" and "<<large<<"\n";
    check(minus.l>0 && small.l>0 && small.u<unit && small.u<large.l,"separated roots");
    if(kind==Kind::attracting) check(plus.l>0 && large.u<unit,"attracting return");
    if(kind==Kind::saddle) check(plus.u<0 && large.l>unit,"saddle return");
    if(fold) {
        Mat b;
        for(int i=0;i<3;++i) for(int j=0;j<3;++j) b[i][j]=a[i][j+1];
        I B=det(b,3), D4=det(a,4);
        I curvature=D4/(B*B);
        cout<<"  det[G_y,G_L,G_r] "<<B<<"\n  augmented determinant "<<D4
            <<"\n  d^2 r / d H0^2 "<<curvature<<"\n";
        check(B.u<0 && D4.l>0 && curvature.l>0 && delta.l>0 && delta.u<unit,
              "simple minimum and multiplier");
        I slope=B*curvature/(fx*(1-delta));
        cout<<"  derivative of critical multiplier in H0 "<<slope<<"\n";
        check(slope.l>0 && plus.l<=0 && plus.u>=0 && large.l<=unit && large.u>=unit,
              "fold orientation and consistency");
    }
    cout<<"  PASS"<<endl;
    return box;
}
int main() try {
    Vec a=verify("Attracting cycle at r=8",Kind::attracting,{
        I::dec("-5.5453069143744481563592987795027927"),
        I::dec("-10.1454292974014608291949970615659808"),
        I::dec("13.7668514806025271171734772439178344"),8});
    Vec b=verify("Saddle cycle at r=8",Kind::saddle,{
        I::dec("-3.7873060329033986762516053779544459"),
        I::dec("-9.0077426577800505333049558893093346"),
        I::dec("11.7902585537500569982480785854279753"),8});
    check(a[0].u<b[0].l && a[2].l>b[2].u,"disjoint sections and least periods");
    Vec c=verify("Attracting cycle at r=10",Kind::attracting,{
        I::dec("-5.9293164780992537780019096290487253"),
        I::dec("-10.0887969925846747519528486520036218"),
        I::dec("14.3739621458450659425708366597102318"),10});
    Vec d=verify("Saddle cycle at r=10",Kind::saddle,{
        I::dec("-4.3044720260474908413541124715509312"),
        I::dec("-8.9447043790016151786389538649915396"),
        I::dec("12.4003496503140347355490600208926022"),10});
    check(c[0].u<d[0].l && c[2].l>d[2].u,"disjoint sections and least periods");
    verify("Fold",Kind::fold,{
        I::dec("-4.0443353260177341826592961672653017"),
        I::dec("-9.4995498950187905258407027112901769"),
        I::dec("12.0934511065220277654626052983352281"),
        I::dec("5.3041017052006944201900912720380897")});
    cout<<"ALL CHECKS PASSED\n";
    return 0;
} catch(const exception& e) {
    cerr<<"FAILED: "<<e.what()<<"\n";
    return 1;
}
