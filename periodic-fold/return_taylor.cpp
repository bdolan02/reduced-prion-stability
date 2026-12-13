// Independent floating-point continuation for a three-dimensional autonomous ODE.
// C++17, no packages. Coordinates and output units are given in NUMERICS.md.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
using namespace std;
using Scalar = double;
constexpr int order=20;
constexpr Scalar m=1./128;
constexpr int nd=3;
using Z=array<Scalar, nd>; // (a, c, G)
struct Jet {
    Scalar x;
    Z d{};
    Scalar h[6]{};
    Jet(Scalar v=0):x(v) {}
    Jet(Scalar v,int k):x(v) {d[k]=1;}
    Scalar second(int i,int j) const {
        if (i<j) swap(i,j);
        return h[i*(i+1)/2+j];
    }
    Jet& operator+=(const Jet& b) {
        x+=b.x;
        for(int i=0;i<3;++i) d[i]+=b.d[i];
        for(int i=0;i<6;++i) h[i]+=b.h[i];
        return *this;
    }
};
Jet operator+(Jet a,const Jet& b) {return a+=b;}
Jet operator-(Jet a,const Jet& b) {
    a.x-=b.x;
    for(int i=0;i<3;++i) a.d[i]-=b.d[i];
    for(int i=0;i<6;++i) a.h[i]-=b.h[i];
    return a;
}
Jet operator*(Jet a,Scalar b) {
    a.x*=b;
    for(auto& t:a.d)t*=b;
    for(auto& t:a.h)t*=b;
    return a;
}
Jet operator*(Scalar b,Jet a){return a*b;}
Jet operator*(const Jet& a,const Jet& b) {
    Jet r(a.x*b.x);
    int k=0;
    for(int i=0;i<3;++i) {
        r.d[i]=a.d[i]*b.x+a.x*b.d[i];
        for(int j=0;j<=i;++j,++k)
            r.h[k]=a.x*b.h[k]+a.h[k]*b.x+a.d[i]*b.d[j]+a.d[j]*b.d[i];
    }
    return r;
}
Jet chain(const Jet& a,Scalar val,Scalar first,Scalar second) {
    Jet r(val);
    int k=0;
    for(int i=0;i<3;++i) {
        r.d[i]=first*a.d[i];
        for(int j=0;j<=i;++j,++k)
            r.h[k]=first*a.h[k]+second*a.d[i]*a.d[j];
    }
    return r;
}
Jet inv(const Jet& a) {
    Scalar u=1/a.x;
    return chain(a,u,-u*u,2*u*u*u);
}
Jet ex(const Jet& a) {
    Scalar u=exp(a.x);
    return chain(a,u,u,u);
}
Jet ex1(const Jet& a) {
    Scalar u=expm1(a.x);
    return chain(a,u,1+u,1+u);
}
using Series=array<Jet,order+1>;
template<typename T> Jet horner(const Series& p,T dt) {
    Jet w=p[order];
    for(int j=order-1;j>=0;--j)w=p[j]+w*dt;
    return w;
}
template<typename T> Jet slope(const Series& p,T dt) {
    Jet w=order*p[order];
    for(int j=order-1;j>0;--j)w=p[j]*j+w*dt;
    return w;
}
Jet prod(const Series& p,const Series& q,int n,int start=0) {
    Jet y;
    for(int j=start;j<=n;++j)y+=p[j]*q[n-j];
    return y;
}
struct Return {
    Jet a,c,period;
    Scalar speed, logdet, errorB;
    int downs, steps;
};
// a=(V-8192)/64, b=log(W)/gamma, c=log(Q), G=64000 gamma.
// sigma=t/128. r=512 exp(c), s=exp(b+c), u=128(W-1), f=(a-128r)/(1+r).
// da=1-ma-2s(1+mf), db=f-u, dc=u, dr=r u, ds=s f, du=gamma (128+u) db.
// rho integrates s/(1+r) as a separate divergence check.
Return shoot(const Z& z,Scalar step) {
    Jet A(z[0],0),B(0.),C(z[1],1),gamma=Jet(z[2],2)*(1./64000.);
    Scalar I=0;
    int downs=0;
    if(!(A.x>65536*exp(C.x) && gamma.x>0))throw runtime_error("initial crossing not upward");
    for(int k=0;k*step<40;++k) {
        Series a,b,c,r,s,u,f,db,rho,iota;
        a[0]=A; b[0]=B; c[0]=C; r[0]=512*ex(C); s[0]=ex(B+C); u[0]=128*ex1(gamma*B);
        Jet deninv=inv(1+r[0]);
        for(int n=0;n<order;++n) {
            Scalar w=1./(n+1);
            f[n]=(a[n]-128*r[n]-prod(r,f,n,1))*deninv;
            Jet sf=prod(s,f,n);
            a[n+1]=w*((n==0?1.:0.)-m*a[n]-2*(s[n]+m*sf));
            db[n]=f[n]-u[n];
            b[n+1]=w*db[n];
            c[n+1]=w*u[n];
            iota[n]=(s[n]-prod(r,iota,n,1))*deninv;
            rho[n+1]=w*iota[n];
            s[n+1]=w*sf;
            r[n+1]=w*prod(r,u,n);
            u[n+1]=w*gamma*(128*db[n]+prod(u,db,n));
        }
        Scalar h=step;
        Jet D=horner(b,h);
        if(!isfinite(D.x))throw runtime_error("non-finite Taylor value");
        // Floating-point diagnostic only. A truncated polynomial that could
        // approach zero must be monotone throughout this individual step.
        Scalar osc=0, derivativeOsc=0;
        for(int i=order;i>0;--i) {
            osc=(osc+abs(b[i].x))*h;
            if(i>1) derivativeOsc=(derivativeOsc+i*abs(b[i].x))*h;
        }
        if(abs(B.x)<=osc+1e-12 && abs(b[1].x)<=derivativeOsc+1e-12)
            throw runtime_error("ambiguous zero in Taylor polynomial");
        if(B.x>=0 && D.x<0)++downs;
        if(B.x<0 && D.x>=0) {
            // Bisection on the scalar polynomial, then lift the simple zero
            // to its first and second derivatives by Newton iterations on jets.
            Scalar lo=0,hi=h;
            for(int l=0;l<55;++l) {
                Scalar mid=(lo+hi)*.5;
                if(horner(b,mid).x<0)lo=mid; else hi=mid;
            }
            Jet dt((lo+hi)*.5);
            for(int j=0;j<3;++j)dt=dt-horner(b,dt)*inv(slope(b,dt));
            Jet time=k*step+dt;
            Jet Ca=horner(a,dt),Cc=horner(c,dt);
            I+=horner(rho,dt.x).x;
            Scalar speed=slope(b,dt).x;
            if(!(speed>0 && downs==1 && dt.x>=-1e-10 && dt.x<=h+1e-10))
                throw runtime_error("invalid return");
            // div = -m-2m*s/(1+r)-gamma*(128+u).
            // Poincare determinant also carries the initial/final normal speed ratio.
            Scalar init=(z[0]-65536*exp(z[1]))/(1+512*exp(z[1]));
            Scalar logdet=-(m+128*gamma.x)*time.x-2*m*I-gamma.x*(Cc.x-z[1])+log(init/speed);
            return {Ca,Cc,time*128,speed,logdet,abs(horner(b,dt).x),downs,k+1};
        }
        A=horner(a,h); B=D; C=horner(c,h);
        I+=horner(rho,h).x;
    }
    throw runtime_error("no return");
}
using Mat=array<Z,3>;
struct Data {
    Return p;
    Z F;
    Mat D;
    Scalar tr,det;
    Data(const Z& z,Scalar h):p(shoot(z,h)) {
        tr=p.a.d[0]+p.c.d[1];
        det=p.a.d[0]*p.c.d[1]-p.a.d[1]*p.c.d[0];
        F={p.a.x-z[0],p.c.x-z[1],1-tr+det};
        D[0]=p.a.d;D[1]=p.c.d;
        D[0][0]-=1;D[1][1]-=1;
        for(int j=0;j<3;++j)
            D[2][j]=p.a.second(0,j)*D[1][1]+D[0][0]*p.c.second(1,j)
                      -p.a.second(1,j)*D[1][0]-D[0][1]*p.c.second(0,j);
    }
    Scalar residual() const {return max(abs(F[0]),abs(F[1]));}
};
Z linear(Mat A,Z b) {
    for(int i=0;i<3;++i){
        int pivot=i;
        for(int k=i+1;k<3;++k)if(abs(A[k][i])>abs(A[pivot][i]))pivot=k;
        swap(A[i],A[pivot]);swap(b[i],b[pivot]);
        if(abs(A[i][i])<1e-14)throw runtime_error("singular matrix");
        Scalar s=1/A[i][i];
        for(auto& v:A[i])v*=s;
        b[i]*=s;
        for(int k=0;k<3;++k)if(k!=i) {
            Scalar u=A[k][i];
            for(int l=0;l<3;++l)A[k][l]-=u*A[i][l];
            b[k]-=u*b[i];
        }
    }
    return b;
}
// hold=1 fixes c, hold=2 fixes G, hold=-1 solves the extended fold system.
Data correct(Z& z,Scalar h,int hold) {
    for(int k=0;k<12;++k) {
        Data d(z,h);
        if(d.residual()<3e-13 && (hold!=-1 || abs(d.F[2])<3e-13))return d;
        if(hold!=-1) {
            d.D[2]={};d.D[2][hold]=1;d.F[2]=0;
        }
        Z w=linear(d.D,d.F);
        for(int i=0;i<3;++i)z[i]-=w[i];
    }
    throw runtime_error("Newton failed");
}
Z tangent(Data d,int hold) {
    d.D[2]={};d.D[2][hold]=1;
    return linear(d.D,Z{0,0,1});
}
void moveTo(Z& z,const Data& d,int hold,Scalar val) {
    Z w=tangent(d,hold);
    Scalar dv=val-z[hold];
    for(int i=0;i<3;++i)z[i]+=dv*w[i];
    z[hold]=val;
}
void header(){
    cout<<"branch,G,gamma,V,logQ,Q,T,mu1,mu2,mu_imag_abs,det,det_check_abs_error,V_V,V_logQ,logQ_V,logQ_logQ,residual,section_error,d_b_d_sigma,steps,dG_dlogQ\n";
}
void row(const string& tag,const Z& z,const Data& d) {
    Scalar disc=d.tr*d.tr-4*d.det;
    Scalar re1=.5*(d.tr+sqrt(max(0.,disc))),re2=.5*(d.tr-sqrt(max(0.,disc)));
    auto& p=d.p;
    cout<<tag<<','<<z[2]<<','<<z[2]/64000<<','<<8192+64*z[0]<<','<<z[1]<<','<<exp(z[1])<<','<<p.period.x<<','
        <<re1<<','<<re2<<','<<.5*sqrt(max(0.,-disc))<<','<<d.det<<','<<abs(d.det-exp(p.logdet))<<','
        <<p.a.d[0]<<','<<64*p.a.d[1]<<','<<p.c.d[0]/64<<','<<p.c.d[1]<<','
        <<d.residual()<<','<<p.errorB<<','<<p.speed<<','<<p.steps<<','<<tangent(d,1)[2]<<'\n';
}
struct Fold {
    Scalar va,wa,wc,fg,quad,curvature;
    Fold(const Data& d) {
        // Right null vector v=(va,1) and left null vector w=(wa,wc) of F_z.
        // Normalize w.v=1 before projecting the derivatives of P-id.
        va=-d.D[0][1]/d.D[0][0];
        Scalar left=-d.D[1][0]/d.D[0][0];
        wc=1/(1+left*va);
        wa=left*wc;
        fg=wa*d.D[0][2]+wc*d.D[1][2];
        auto twice=[this](const Jet& p) {
            return p.second(0,0)*va*va+2*p.second(0,1)*va+p.second(1,1);
        };
        quad=wa*twice(d.p.a)+wc*twice(d.p.c);
        curvature=-quad/fg;
    }
};
void diagnostics(const Z& z, const Data& d, const Fold& f, Scalar h) {
    cerr<<setprecision(16)
        <<"G_fold "<<z[2]<<"\ngamma_fold "<<z[2]/64000
        <<"\ninverse_gamma_fold "<<64000/z[2]
        <<"\ndet_of_DP_minus_I "<<d.F[2]
        <<"\nv_a "<<f.va<<"\nv_c 1\nw_a "<<f.wa<<"\nw_c "<<f.wc
        <<"\nw_dot_F_G "<<f.fg<<"\nw_dot_F_gamma "<<64000*f.fg
        <<"\nw_dot_F_zz_vv "<<f.quad
        <<"\nd2_G_dc2 "<<f.curvature<<"\nd2_gamma_dc2 "<<f.curvature/64000
        <<"\nF_a_G "<<d.D[0][2]<<"\nF_c_G "<<d.D[1][2]<<'\n';
    for(Scalar eps:{.01,.001,.0001}) {
        // Check projected derivatives by ordinary central differences.
        auto proj=[&](Scalar dv,Scalar dg) {
            Z y={z[0]+f.va*dv,z[1]+dv,z[2]+dg};
            Data u(y,h);
            return f.wa*u.F[0]+f.wc*u.F[1];
        };
        Scalar fg=(proj(0,eps)-proj(0,-eps))/(2*eps);
        Scalar quad=(proj(eps,0)+proj(-eps,0)-2*proj(0,0))/(eps*eps);
        Z l=z, r=z;
        moveTo(l,d,1,z[1]-eps);moveTo(r,d,1,z[1]+eps);
        correct(l,h,1);correct(r,h,1);
        Scalar curv=((l[2]-z[2])+(r[2]-z[2]))/(eps*eps);
        cerr<<"central_eps "<<eps<<" w_dot_F_G "<<fg<<" w_dot_F_zz_vv "<<quad
            <<" d2_G_dc2 "<<curv<<'\n';
    }
}
void match(const Z& zf,const Fold& f,Scalar h,Scalar target) {
    for(int k:{-1,1}) {
        Scalar dc=k*sqrt(2*(target-zf[2])/f.curvature);
        Z y={zf[0]+f.va*dc,zf[1]+dc,target};
        Data r=correct(y,h,2);
        if(k*r.F[2]>=0)throw runtime_error("fold side mismatch");
        row(k<0?"pair_stable":"pair_saddle",y,r);
    }
}
void compare_reference(const Z& seed,const Z& z,const Data& d,Scalar h) {
    Data r(seed,h);
    cerr<<setprecision(16)
        <<"step_original "<<128*h<<"\nref_seed_residual_V "<<64*r.F[0]
        <<"\nref_seed_residual_logQ "<<r.F[1]<<"\nref_seed_return_T "<<r.p.period.x
        <<"\ncorrected_minus_ref_V "<<64*(z[0]-seed[0])
        <<"\ncorrected_relative_Q_difference "<<expm1(z[1]-seed[1])
        <<"\ncorrected_minus_ref_T "<<d.p.period.x-1839.86715215<<'\n';
    for(Scalar eps:{.001,.0001,.00001}) {
        Z l=z,r=z;
        l[0]-=eps;r[0]+=eps;
        Data lm(l,h),rp(r,h);
        l=z;r=z;l[1]-=eps;r[1]+=eps;
        Data lc(l,h),rc(r,h);
        cerr<<"central_eps "<<eps<<" DP_V_logQ "
            <<(rp.p.a.x-lm.p.a.x)/(2*eps)<<' '<<64*(rc.p.a.x-lc.p.a.x)/(2*eps)<<' '
            <<(rp.p.c.x-lm.p.c.x)/(128*eps)<<' '<<(rc.p.c.x-lc.p.c.x)/(2*eps)<<'\n';
    }
}
int main(int argc,char** argv){
    try{
        if(argc>2)throw runtime_error("expected at most one step argument");
        int step=argc==2?stoi(argv[1]):4;
        if(step!=2 && step!=4 && step!=8)throw runtime_error("choose step 2, 4 or 8");
        Scalar h=step*m;
        cout<<setprecision(16);
        header();
        const Z seed={(8396.045284-8192)/64,log(1.9053861e-9),100};
        Z z=seed;
        auto d=correct(z,h,2);
        compare_reference(seed,z,d,h);
        row("stable",z,d);
        for(int j=1;j<=46;++j){
            moveTo(z,d,2,100.-j);
            d=correct(z,h,2);
            row("stable",z,d);
        }
        Z zf{};
        for(int j=0;j<=6;++j) {
            moveTo(z,d,1,-14.+j*.05);
            d=correct(z,h,1);
            if(j==5) {
                zf=z;
                Data df=correct(zf,h,-1);
                row("fold",zf,df);
                Fold f(df);
                diagnostics(zf,df,f,h);
                // Paired parameter probes are separate from the continuation.
                for(Scalar gamma:{.000828766,.00082877,.0008288,.000829,.00083})
                    match(zf,f,h,gamma*64000);
            }
            row("by_logQ",z,d);
        }
        for(int j=0;j<8;++j){
            moveTo(z,d,2,(532.+j)/10.);
            d=correct(z,h,2);
            row("saddle",z,d);
        }
        for(int j=0;j<=46;++j){
            moveTo(z,d,2,54.+j);
            d=correct(z,h,2);
            row("saddle",z,d);
        }
    }catch(const exception& e){cerr<<"error: "<<e.what()<<'\n';return 1;}
}
