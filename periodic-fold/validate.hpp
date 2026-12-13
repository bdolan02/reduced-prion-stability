#pragma once
// Computer-assisted shooting proof. C++17, GMP. No floating point in the checks.
#include "interval.hpp"
#include "flow.hpp"
#include <fstream>
#include <sstream>
void check(bool ok,const string&msg){if(!ok)throw runtime_error(msg);}
I magnitude(const I&z){return I(0,std::max(mpz_class(-z.l),z.u));}
string fmt(const I&x,int n=15){
    auto endpoint=[n](mpz_class t,bool lower){
        mpz_class p;mpz_ui_pow_ui(p.get_mpz_t(),10,n);t*=p;
        if(lower)mpz_fdiv_q_2exp(t.get_mpz_t(),t.get_mpz_t(),I::P);
        else mpz_cdiv_q_2exp(t.get_mpz_t(),t.get_mpz_t(),I::P);
        bool negative=t<0;if(negative)t=-t;
        string s=t.get_str();
        if(s.size()<=size_t(n))s=string(n+1-s.size(),'0')+s;
        return (negative?"-":"")+s.substr(0,s.size()-n)+"."+s.substr(s.size()-n);
    };
    return "["+endpoint(x.l,true)+", "+endpoint(x.u,false)+"]";
}
template<int D> using Z=V<J<I,D>>;
template<int D> Z<D> tube(const Z<D>&u,const J<I,D>&g,const I&h){
    I time(0,h.u);
    Z<D> box=u;
    for(int step=0;step<24;step++){
        auto f=field(box,g);bool ok=true;
        Z<D> next;
        for(int i=0;i<3;i++)for(int k=0;k<D;k++){
            I z=u[i][k]+time*f[i][k];
            auto& b=box[i][k];
            if(z.l<=b.l||z.u>=b.u)ok=false;
            mpz_class pad=((z.u-z.l)>>3)+16;
            next[i][k]=I(z.l-pad,z.u+pad);
        }
        if(ok)return box;
        box=next;
    }
    throw runtime_error("Picard inclusion failed");
}
template<int D> Result<I> march(const array<I,4>&q,int steps,int order){
    auto u=initial<I,D>(q);
    auto g=parameter<I,D>(q);
    I h=q[2]/steps;
    check(h.l>0&&g[0].l>0,"nonpositive time or parameter");
    bool early=true,late=false;
    for(int i=0;i<steps;i++){
        try{
            auto box=tube(u,g,h);
            const I &x=box[0][0],&H=box[1][0],&y=box[2][0];
            check(x.l> -32*I::scale&&x.u<4*I::scale&&H.l> -12*I::scale&&H.u<12*I::scale&&
                  y.l> -30*I::scale&&y.u<0,"state bounds");
            if(!i)check(H.u<0,"initial orientation");
            if(H.u>=0)early=false;
            if(!early&&x.l<=-I::scale&&x.u>=-I::scale&&H.l<=0)late=true;
            if(late)check(H.u<0,"possible intermediate marked crossing");
            const auto tail=series(box,g,h,order,true);
            u=series(u,g,h,order-1,false);
            for(int j=0;j<3;j++)u[j]+=tail[j];
#ifdef TRACE
            if(i%25==0||i==steps-1)std::cerr<<i<<" "<<fmt(x,3)<<" "<<fmt(H,3)<<" "<<fmt(y,3)<<" width log2 "
              <<long(mpz_sizeinbase(mpz_class(u[0][0].u-u[0][0].l).get_mpz_t(),2))-I::P<<"\n";
#endif
        }catch(const std::exception&e){throw runtime_error("panel "+std::to_string(i)+": "+e.what());}
    }
    check(late&&!early,"missing final crossing");
    return shooting(u,q);
}
using Mat=array<array<I,4>,4>;
using Vec=array<I,4>;
Mat inverse_midpoint(const Mat&J,int n){
    // Enclose a point preconditioner by interval row operations on midpoints.
    Mat A{},B{};
    for(int i=0;i<n;i++){
        B[i][i]=1;
        for(int j=0;j<n;j++){
            mpz_class mid=(J[i][j].l+J[i][j].u)>>1;
            A[i][j]=I(mid,mid);
        }
    }
    for(int i=0;i<n;i++){
        int p=i;
        for(int k=i+1;k<n;k++)if(magnitude(A[k][i]).u>magnitude(A[p][i]).u)p=k;
        std::swap(A[i],A[p]);std::swap(B[i],B[p]);
        I denom=A[i][i];
        for(int j=0;j<n;j++){A[i][j]=A[i][j]/denom;B[i][j]=B[i][j]/denom;}
        for(int k=0;k<n;k++)if(k!=i){
            I f=A[k][i];
            for(int j=0;j<n;j++){A[k][j]-=f*A[i][j];B[k][j]-=f*B[i][j];}
        }
    }
    return B;
}
