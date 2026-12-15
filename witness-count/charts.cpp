// First marked returns on two rectangles near r = 10 for Gabriel's ODE.
// Uses Taprooted's coordinates and the bdolan02 interval and passage headers.
// AI-assisted mathematics by bdolan02 with OpenAI Codex (GPT-6).
#include "section.hpp"

namespace charts {
using central::M;
using central::dec;
using central::inside;
using central::hull;
using central::state_bounds;
using std::cout;
using Jet = J<M,3>;  // value and ordinary fixed-time derivatives in u,v
using Flow = V<Jet>;

void below(const I& x,const string& cap,const string& label){
    check(magnitude(x).u<dec(cap).l,label+" "+fmt(x,12));
}

struct Chart{
    bool saddle;
    I H,y,k;
    explicit Chart(bool s):saddle(s),
        H(dec(s?"-4.304472026":"-5.929316478")),
        y(dec(s?"-8.944704379":"-10.088796993")),
        k(dec(s?".403":"1.308")){}
};

void compare_seed(const Chart& a){
    // The old periodic-fold point tests take H,y,T as free, r fixed.
    std::ifstream in(a.saddle?"return.txt":"start.txt");
    array<I,4> seed;
    for(auto& z:seed){
        string s;
        check(bool(in>>s),"seed");
        z=dec(s);
    }
    string extra;
    check(!(in>>extra)&&in.eof(),"extra seed input");
    check(seed[3].l==10*I::scale&&seed[3].u==10*I::scale,"seed parameter");
    I rho=central::ball(".0000000000000000000001");
    I u=seed[0]+rho-a.H,v=seed[1]+rho-a.y-a.k*u,T=seed[2]+rho;
    below(u,".000000001","seed u");
    below(v,".000000001","seed v");
    if(a.saddle)inside(T,"12.34","12.46","seed duration");
    else inside(T,"14.09","14.67","seed duration");
    cout<<(a.saddle?"S":"A")<<" seed u "<<fmt(u,12)<<" v "<<fmt(v,12)
        <<" T "<<fmt(T,11)<<"\n";
}

M predict(bool saddle,const M& u,const M& v,const M& w){
    // Only the bracket test below validates this candidate.
    auto d=[&](const char* a,const char* s){return M(dec(saddle?s:a));};
    return d("14.3739621455","12.4003496502")
        +u*d("-1.12911679","-1.23602242")+v*d(".35848225",".51473436")
        +w*d("-.0080400","-.06017035")+u*u*d(".1636",".0644")
        +u*v*d(".16304",".05091")+v*v*d(".0371",".05311");
}

Flow crossing(Flow z,const M& r,const M& L,bool saddle){
    constexpr int panels=220,order=22;
    const Jet g=Jet(r)/6400;
    const J<I,3> gi=J<I,3>(r.range())/6400;
    const M h=L/panels;
    const I hi=h.range(),eps=dec(saddle?".000004":".00035");
    const I span(-eps.u,eps.u);
    check(gi[0].l>0&&eps.l>0&&eps.u<hi.l,"parameter or time");
    if(saddle)inside(L.range()+span,"12.34","12.46","S duration");
    else inside(L.range()+span,"14.09","14.67","A duration");
    cout<<"  T "<<fmt(L.range()+span,9);

    // Initial negative-H descent, panels excluding the mark, final descent.
    bool initial=true,final_descent=false;
    for(int j=0;j<panels;++j){
        const auto region=tube(hull(z),gi,hi);
        state_bounds(region);
        const I& x=region[0][0];
        const I& H=region[1][0];
        if(j==0)check(H.u<0,"initial descent");
        if(H.u>=0)initial=false;
        if(!initial&&x.l<=-I::scale&&x.u>=-I::scale&&H.l<=0)final_descent=true;
        if(final_descent)check(H.u<0,"intervening mark");
        const auto err=series(region,gi,hi,order,true);
        z=series(z,g,h,order-1,false);
        for(int i=0;i<3;++i)for(int k=0;k<3;++k)z[i][k]+=M(err[i][k]);
    }
    check(!initial,"uninterrupted descent");

    const auto end=hull(z);
    auto box=end;
    for(int n=0;n<24;++n){
        const auto f=field(box,gi);
        bool ok=true;
        Z<3> next;
        for(int i=0;i<3;++i)for(int k=0;k<3;++k){
            I t=end[i][k]+span*f[i][k];
            if(t.l<=box[i][k].l||t.u>=box[i][k].u)ok=false;
            mpz_class pad=((t.u-t.l)>>3)+16;
            next[i][k]=I(t.l-pad,t.u+pad);
        }
        if(ok){
            state_bounds(box);
            check(box[1][0].u<0&&f[0][0].u<0,"final orientation");
            I margin=-eps*f[0][0]-magnitude(end[0][0]+I(1));
            check(margin.l>0,"failed time bracket");
            cout<<" x(L)+1 "<<fmt(end[0][0]+I(1),9)
                <<" margin "<<fmt(margin,9)<<"\n";
            for(int i=0;i<3;++i)for(int k=0;k<3;++k)z[i][k]+=M(span*f[i][k]);
            z[0][0]=M(-1);  // keep both fixed-time x derivatives
            return z;
        }
        box=next;
    }
    throw runtime_error("final slab");
}

void tile(const Chart& a,int j){
    I radius=dec(a.saddle?".04":".06");
    M u=M(I(j)*radius)+M::variable(0,radius);
    M v=M::variable(1,dec(a.saddle?".004":".03"));
    M w=M::variable(2,I(4)/25/512);   // r - 10 = (4/25)(q - 125/2)
    M k(a.k),r=M(10)+w;
    Flow z{Jet(-1),Jet(M(a.H)+u),Jet(M(a.y)+k*u+v)};
    z[1][1]=M(1);z[2][1]=k;z[2][2]=M(1);
    cout<<(a.saddle?"S":"A")<<" tile "<<j<<"\n";
    z=crossing(z,r,predict(a.saddle,u,v,w),a.saddle);
    const auto f=field(z,Jet(r)/6400);
    auto project=[&](int i,int j){return z[i][j]-f[i][0]*z[0][j]/f[0][0];};
    const M P=z[1][0]-M(a.H),V1=z[2][0]-M(a.y)-k*P;
    const M Pu=project(1,1),Pv=project(1,2);
    const M Vu=project(2,1)-k*Pu,Vv=project(2,2)-k*Pv;
    cout<<"  P "<<fmt(P.range(),9)<<" V "<<fmt(V1.range(),9)<<"\n"
        <<"  Pu "<<fmt(Pu.range(),9)<<" Pv "<<fmt(Pv.range(),9)
        <<" Vu "<<fmt(Vu.range(),9)<<" Vv "<<fmt(Vv.range(),9)<<"\n";
    if(a.saddle){
        M gap=P-M(dec("1.704"))*u;
        cout<<"  P-1.704u "<<fmt(gap.range(),9)<<"\n";
        below(P.range(),".09","S P");
        below(V1.range(),".002","S V");
        below(gap.range(),".013","S faces");
        central::above(Pu.range(),"1.67","S expansion");
        below(Pv.range(),"2.88","S Pv");
        below(Vu.range(),".027","S Vu");
        below(Vv.range(),".084","S Vv");
    }else{
        below(P.range(),".15","A P");
        below(V1.range(),".012","A V");
        below(Pu.range(),".59","A Pu");
        below(Pv.range(),".98","A Pv");
        below(Vu.range(),".1","A Vu");
        below(Vv.range(),".26","A Vv");
    }
}
}
int main(){
    using namespace charts;
    try{
        const Chart A(false),S(true);
        compare_seed(A);
        compare_seed(S);
        cout<<"q = 125/2 +/- 1/512, 220 panels, order 22\n";
        for(int j:{-3,-1,1,3})tile(A,j);
        tile(S,0);
        cout<<"PASS both closed section boxes and the five first-return tests\n";
        return 0;
    }catch(const std::exception& e){
        std::cerr<<e.what()<<"\n";return 1;
    }
}
