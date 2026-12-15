#pragma once
// Forward return at the high-r fold in Gabriel's reduced equations.
// Coordinate system of Taprooted. Uses the periodic-fold and first-loss
// interval arithmetic by bdolan02. C++20, 64-bit long, GMP and GMPXX.
#include "model3.hpp"

namespace central {
using passage::M;
using std::cout;
using std::cin;
using std::endl;
I dec(const string& x){return I::decimal(x);}
I ball(const string& x){
    I r=dec(x);
    check(r.l>0,"positive radius");
    return I(-r.u,r.u);
}
void inside(const I& x,const string& lo,const string& hi,const string& name){
    check(dec(lo).u<x.l && x.u<dec(hi).l,name+" "+fmt(x,12));
}
void above(const I& x,const string& lo,const string& name){
    check(dec(lo).u<x.l,name+" "+fmt(x,12));
}
I determinant(const Mat& a){
    V<I> x,y,z,w;
    for(int i=0;i<3;++i){x[i]=a[i][0];y[i]=a[i][1];z[i]=a[i][2];w[i]=a[i][3];}
    return -a[3][0]*det3(y,z,w)+a[3][1]*det3(x,z,w)
           -a[3][2]*det3(x,y,w)+a[3][3]*det3(x,y,z);
}

struct Fold {
    // H, y, L, r at the fold, then the exact neutral slope.
    I H,y,L,r,k;
};
Fold point(){
    // The five input coordinates are H, y, L, s, r. The middle exponent
    // s=640p is zero. The four actual unknowns are H, y, L, r.
    const I rho=I::decimal("0.0000000000000000000001");
    Vec center{},box{};
    for(int i=0;i<5;++i){
        string word;
        check(bool(cin>>word),"missing fold coordinate");
        I x=dec(word);
        if(i==3){check(x.l==0 && x.u==0,"nonzero s");continue;}
        int j=i<3?i:3;
        center[j]=x;
        box[j]=x+I(-rho.u,rho.u);
    }
    string extra;
    check(!(cin>>extra),"trailing data");
    const auto f=march<10>(center,288,38),u=march<10>(box,288,38);
    const I j=determinant(u.jac);
    inside(j,"-5.95","-5.94","augmented Jacobian");
    cout<<"Fold J "<<fmt(j,11)<<endl;
    for(int i=0;i<4;++i){
        Mat a=u.jac;
        for(int t=0;t<4;++t)a[t][i]=f.v[t];
        I ratio=magnitude(determinant(a)/j)/rho;
        check(ratio.u<dec(".000017").l,"fold correction "+fmt(ratio));
        cout<<"  row "<<i+1<<" "<<fmt(ratio,12)<<endl;
    }
    V<I> a,b,c,d;
    for(int i=0;i<3;++i){
        a[i]=u.jac[i][0];b[i]=u.jac[i][1];c[i]=u.jac[i][2];d[i]=u.jac[i][3];
    }
    const I baseDet=det3(b,c,d),k=-det3(a,c,d)/baseDet;
    inside(baseDet,".8319",".8321","regular graph");
    inside(k,".74636517957",".74636517961","neutral slope");
    check(c[0].u<0 && box[0].u<0,"mark");
    inside(u.det,".0142",".0143","noncritical multiplier");
    const I kbox=dec(".74636517959")+ball(".00000000002");
    Fold fold{box[0],box[1],box[2],box[3],kbox};
    inside(fold.H,"-6.015576","-6.015575","mark H");
    inside(fold.y,"-9.278202","-9.278201","mark y");
    inside(fold.L,"14.7511","14.7512","fold duration");
    inside(fold.r,"13.63485","13.63486","fold parameter");
    cout<<"  H "<<fmt(fold.H,16)<<" y "<<fmt(fold.y,16)<<endl;
    cout<<"  L "<<fmt(fold.L,16)<<" r "<<fmt(fold.r,16)<<endl;
    cout<<"  k "<<fmt(k,13)<<" multiplier "<<fmt(u.det,12)<<endl;

    // Left covector pairing to one with (1,k). In (h,v) it is (1,-alpha).
    I A=b[1]-c[1]*b[0]/c[0],B=d[1]-c[1]*d[0]/c[0];
    I F=d[2]-c[2]*d[0]/c[0]-k*B;
    I alpha=-A/(I(1)-u.det),beta=B-alpha*F;
    I kappa=-j/(I(2)*baseDet*baseDet);
    inside(alpha,"1.06634","1.06635","alpha");
    inside(beta,".09516",".09518","beta");
    inside(kappa,"4.2942","4.2943","fold bending");
    cout<<"  alpha "<<fmt(alpha,11)<<" beta "<<fmt(beta,11)
        <<" kappa "<<fmt(kappa,11)<<" product "<<fmt(beta*kappa,11)<<endl;

    // Exact v minus a rational reference t at the same mark.
    auto difference=[&](const I& h,const I& H0,const I& y0,const I& m){
        return y0-fold.y+fold.k*(fold.H-H0)+(m-fold.k)*(h-H0);
    };
    I H0=dec("-6.015575"),y0=dec("-9.278201"),m=dec(".746365");
    I broad=I(-6)+ball("2"),central=H0+ball(".061");
    I outer=difference(broad,H0,y0,m),inner=difference(central,H0,y0,m);
    inside(outer,"-.0000005",".0000005","reference all");
    inside(inner,"-.00000009",".00000009","reference central");
    inside(m-fold.k,"-.00000018","-.00000017","reference slope difference");
    I tight=difference(broad,dec("-6.015575206377941"),dec("-9.278201084828217"),
                      dec(".74636517959"));
    inside(tight,"-.00000000005",".00000000005","fine reference");
    cout<<"  v-t broad "<<fmt(outer,12)<<" central "<<fmt(inner,12)
        <<" fine "<<fmt(tight,13)<<endl;
    return fold;
}

template<class T,int D> using State=V<J<T,D>>;
template<class T,int D> Z<D> hull(const State<T,D>& z){
    Z<D> u;
    for(int i=0;i<3;i++)for(int k=0;k<D;k++)u[i][k]=z[i][k].range();
    return u;
}
template<int D> void state_bounds(const Z<D>& u){
    const I &x=u[0][0],&H=u[1][0],&y=u[2][0];
    check(x.l> -32*I::scale&&x.u<4*I::scale&&H.l> -12*I::scale&&H.u<12*I::scale&&
          y.l> -30*I::scale&&y.u<0,"state bounds");
}
template<int D,bool mixed=false,class T> State<T,D> first(const T& H0,const T& y0,const T& r,const T& L,
                                         const T& slope,const I& eps,int steps,int order,bool lower_fold=false){
    // D=10 uses tangent H as first direction and slot 4 as its
    // unmixed second derivative. With mixed=true add y and r in slots 2,3.
    // D=3 uses the directions y,r.
    static_assert(D==10||D==3);
    using A=J<T,D>;
    State<T,D> u{A(-1),A(H0),A(y0)};
    A g(r);
    J<I,D> gh(r.range());
    if constexpr(D==3){u[2][1]=T(1);g[2]=T(1);gh[2]=I(1);}
    else{u[1][1]=T(1);u[2][1]=slope;}
    if constexpr(mixed){
        static_assert(D==10);
        u[2][2]=T(1);g[3]=T(1);gh[3]=I(1);
    }
    g=g/6400;gh=gh/6400;
    T h=L/steps;
    I hh=h.range();
    check(eps.l>0&&eps.u<hh.l,"short final slab");
    I time(-eps.u,eps.u);
    if(lower_fold)inside(L.range()+time,"11.95","12.25","lower duration");
    else inside(L.range()+time,"14.66","14.84","duration");
    cout<<"  duration "<<fmt(L.range()+time,8);
    bool early=true,late=false;
    for(int i=0;i<steps;i++){
        try{
            auto box=tube(hull(u),gh,hh);
            state_bounds(box);
            const I &x=box[0][0],&H=box[1][0];
            if(!i)check(H.u<0,"initial orientation");
            if(H.u>=0)early=false;
            if(!early&&x.l<=-I::scale&&x.u>=-I::scale&&H.l<=0)late=true;
            if(late)check(H.u<0,"possible intermediate marked crossing");
            auto tail=series(box,gh,hh,order,true);
            u=series(u,g,h,order-1,false);
            for(int j=0;j<3;j++)for(int k=0;k<D;k++) u[j][k]+=T(tail[j][k]);
        }catch(const std::exception&e){throw runtime_error("panel "+std::to_string(i)+": "+e.what());}
    }
    check(!early,"initial descent must end");
    // First-exit inclusion on the symmetric slab around predicted time.
    auto U=hull(u);auto box=U;
    cout<<" x+1 "<<fmt(U[0][0]+I(1),8);
    for(int n=0;n<24;n++){
        auto f=field(box,gh);
        bool ok=true;
        auto next=box;
        for(int i=0;i<3;i++)for(int k=0;k<D;k++){
            auto x=U[i][k]+time*f[i][k];
            auto& b=box[i][k];
            if(x.l<=b.l||x.u>=b.u)ok=false;
            mpz_class pad=((x.u-x.l)>>3)+16;
            next[i][k]=I(x.l-pad,x.u+pad);
        }
        if(ok){
            state_bounds(box);
            check(box[1][0].u<0&&f[0][0].u<0,"final descent");
            I margin=-eps*f[0][0]-magnitude(U[0][0]+I(1));
            check(margin.l>0,"crossing "+fmt(margin));
            cout<<" margin "<<fmt(margin,8)<<endl;
            for(int i=0;i<3;i++)for(int k=0;k<D;k++)u[i][k]+=T(time*f[i][k]);
            u[0][0]=T(-1); // Only the value, never the fixed-time derivatives.
            return u;
        }
        box=next;
    }
    throw runtime_error("slab Picard test");
}
template<class T> T predict(const Fold& f,const T& h,const T& v,const T& w){
    return T(f.L)-T(dec("1.342655275"))*h+T(dec(".40349998"))*v-T(dec(".03293705"))*w;
}

} // namespace central
