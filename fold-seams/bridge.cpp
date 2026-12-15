// Two tilted charts for local returns on the two-cycle side of each fold.
// Reuses CHARTS, right-recovery/section.hpp, first-loss/passage and periodic-fold from bdolan02.
// Pierre Gabriel's ODE in Taprooted coordinates. Codex (GPT-6) for bdolan02.
#include "section.hpp"
#include <algorithm>
namespace seams {
using namespace central;
using Zj=J<M,3>;
using Flow=V<Zj>;
struct Params{
    bool lower;
    I H,Y,k,r,L,d0,d1,R,w;
    int steps,order;
    M val(const char* low,const char* up)const{return M(dec(lower?low:up));}
    explicit Params(bool l):
        lower(l),H(dec(l?"-4.044335326":"-6.015575206")),
        Y(dec(l?"-9.499549895":"-9.278201085")),k(dec(l?".520121":".74636518")),
        r(dec(l?"5.304101705":"13.634851848")),L(dec(l?"12.093451107":"14.751123188")),
        d0(dec(l?".0003":".001")),d1(dec(l?".016":".05")),
        R(dec(".18")),w(dec(l?".00075":".0025")),steps(204),order(22){}
    M graph(const M&h,const M&t)const{
        return M(Y)+M(k)*h+val("-.143","-.283")*h*h+val(".158","-.214")*t
           +val(".055",".111")*h*h*h+val("-.053",".123")*h*t+val("-.01","-.01")*t*t;
    }
    M slope(const M&h,const M&t)const{
        return M(k)+val("-.286","-.566")*h+val(".165",".333")*h*h+val("-.053",".123")*t;
    }
    M predict(const M& h,const M& v,const M& t)const{
        return M(L)+val("-.944449","-1.342655")*h+val(".387155",".403500")*v+val("-.02520","-.05338")*t
        +val(".02637","-.051775")*h*h+val(".12916",".031")*v*v+val(".01127","-.00675")*t*t
        +val("-.05861",".10867")*h*v+val("-.08604",".05479")*h*t+val(".05249","-.01279")*v*t;
    }
};
// Prove a symmetric slab, choose a signed predictor in it, then bracket the true crossing.
Flow finish(Flow u,const Zj&g,const J<I,3>&gi,const I& eps){
    I slab(-eps.u,eps.u);
    auto U=hull(u),box=U;
    for(int n=0;n<24;n++){
        auto f=field(box,gi);auto next=box;bool ok=true;
        for(int i=0;i<3;i++)for(int k=0;k<3;k++){
            I z=U[i][k]+slab*f[i][k];
            if(z.l<=box[i][k].l||z.u>=box[i][k].u)ok=false;
            mpz_class pad=((z.u-z.l)>>3)+16;
            next[i][k]=I(z.l-pad,z.u+pad);
        }
        if(!ok){box=next;continue;}
        state_bounds(box);
        check(box[1][0].u<0&&f[0][0].u<0,"orientation");
        // Choose arbitrary time coefficients, then validate the resulting time.
        // No conclusion depends on enclosing the Newton correction itself.
        const M proposal=-(u[0][0]+M(1))/field(u,g)[0][0];
        M tau;
        tau.c=proposal.c;
        tau.guard();
        check(magnitude(tau.range()).u<eps.l,"predictor correction "+fmt(tau.range(),9));
        auto rem=series(box,gi,tau.range(),9,true);
        u=series(u,g,tau,8,false);
        for(int i=0;i<3;i++)for(int k=0;k<3;k++)u[i][k]+=M(rem[i][k]);
        I rad=magnitude(u[0][0].range()+I(1))/(-f[0][0]);
        check(magnitude(tau.range()).u+rad.u<eps.l,"event "+fmt(rad,9));
        I span(-rad.u,rad.u);
        cout<<" Corr "<<fmt(tau.range(),8)<<" err "<<fmt(rad,10)<<endl;
        for(int i=0;i<3;i++)for(int k=0;k<3;k++)u[i][k]+=M(span*f[i][k]);
        u[0][0]=M(-1);
        return u;
    }
    throw runtime_error("final slab");
}
Flow march(Flow u,const M&r,const M&L,const Params&p){
    Zj g=Zj(r)/6400;
    J<I,3> gi=J<I,3>(r.range())/6400;
    M h=L/p.steps; I hh=h.range();
    I eps=dec(".002");
    check(gi[0].l>0&&eps.l>0&&eps.u<hh.l,"parameter or slab");
    I time=L.range()+I(-eps.u,eps.u);
    inside(time,p.lower?"11":"14",p.lower?"13":"16","duration");
    cout<<" T "<<fmt(time,7);
    bool early=true,late=false;
    for(int j=0;j<p.steps;j++){
        try{
            auto box=tube(hull(u),gi,hh);
            state_bounds(box);
            const I &x=box[0][0],&H=box[1][0];
            if(!j)check(H.u<0,"initial orientation");
            if(H.u>=0)early=false;
            if(!early&&x.l<=-I::scale&&x.u>=-I::scale&&H.l<=0)late=true;
            if(late)check(H.u<0,"possible intermediate marked crossing");
            auto tail=series(box,gi,hh,p.order,true);
            u=series(u,g,h,p.order-1,false);
            for(int i=0;i<3;i++)for(int k=0;k<3;k++)u[i][k]+=M(tail[i][k]);
        }catch(const std::exception&e){throw runtime_error("panel "+std::to_string(j)+": "+e.what());}
    }
    check(!early,"initial descent");
    return finish(u,g,gi,eps);
}
I trim(const M& a,const I& x,const I& y,const I& z){
    // natural interval enclosure of the same model on a subcell
    a.guard();
    array<I,5> u{I(1)},v{I(1)},w{I(1)};
    for(int j=1;j<=4;j++){
        u[j]=u[j-1]*x;v[j]=v[j-1]*y;w[j]=w[j-1]*z;
    }
    mpz_class e=wide(a.e)<<(I::P-80);
    I t(-e,e);
    for(int j=0;j<passage::N;j++){
        auto [d,b,c]=passage::powers[j];
        mpz_class m=wide(a.c[j])<<(I::P-80);
        t+=I(m,m)*u[b]*v[c]*w[d-b-c];
    }
    return t;
}
I cell(int j,int n){return I(I(2*j-n).l,I(2*j+2-n).u)/n;}
void tile(const Params& p,int offset){
    constexpr int n=6;
    M h=M(I(2*offset+1-n)*p.R/n)+M::variable(0,p.R/n);
    M v=M::variable(1,p.w);I dw=(p.d1-p.d0)/2;
    M t=M(p.d0+dw)+M::variable(2,dw);
    M r=M(p.r)+M(p.lower?1:-1)*t,H=M(p.H)+h,y=p.graph(h,t)+v;
    cout<<(p.lower?"lower ":"upper ")<<offset<<"/"<<n<<" h "<<fmt(h.range(),6)
        <<" t "<<fmt(t.range(),6)<<" v "<<fmt(v.range(),6)<<endl;
    Flow z{Zj(-1),Zj(H),Zj(y)};
    z[1][1]=M(1);z[2][1]=p.slope(h,t);z[2][2]=M(1);
    z=march(z,r,p.predict(h,v,t),p);
    // Project the fixed-time columns at the true event. The slope at the
    // output generally differs from the initial chart slope.
    auto f=field(z,Zj(r)/6400);
    auto pr=[&](int row,int col){return z[row][col]-f[row][0]*z[0][col]/f[0][0];};
    M P=z[1][0]-M(p.H),V=z[2][0]-p.graph(P,t);
    M A=pr(1,1),B=pr(1,2),C=pr(2,1)-p.slope(P,t)*A,D=pr(2,2)-p.slope(P,t)*B;
    // J/(1-D) is the reduced derivative on the closing graph.
    M J=(A-M(1))*(M(1)-D)+B*C;
    M G=P-h-p.val("3.9","1.07")*(V-v);
    auto show=[&](const char*s,const M& x){cout<<" "<<s<<" "<<fmt(x.range(),8);};
    show("P",P);show("V",V);show("P-h",P-h);cout<<endl;
    show("A",A);show("B",B);show("C",C);show("D",D);cout<<endl;
    show("J",J);show("G",G);cout<<endl;
    I unit(-I::scale,I::scale);
    inside(P.range(),"-.18",p.lower?".191":".197","horizontal image");
    inside(V.range(),"-.00022",".00022","vertical image");
    inside(A.range(),p.lower?".908":".84",p.lower?"1.091":"1.16","A");
    inside(B.range(),p.lower?"-3.32":"-1.22",p.lower?"-2.70":"-.90","B");
    inside(C.range(),p.lower?"-.00063":"-.003",p.lower?".00063":".003","C");
    inside(D.range(),p.lower?".214":".013",p.lower?".247":".017","D");
    if(offset==0||offset+1==n){
        I edge=trim(P-h,I(offset==0?-1:1),unit,unit);
        cout<<" edge "<<fmt(edge,9)<<endl;
        above(edge,".0025","protected edge");
    }
    // Bound the unit vertical input of a solution to V(h,v,t)=v.
    auto graphY=[&](I a,I b){
        I z=unit;
        for(int m=0;m<2;++m){
            auto y=trim(V,a,z,b)/p.w;
            z=I(std::max(z.l,y.l),std::min(z.u,y.u));
        }
        return z;
    };
    // Require negative reduced displacement or the designated derivative sign.
    // All cells touching h=0 must certify negative displacement.
    const int N=64;
    int negative=0,sign=0;
    mpz_class margin=I::scale;
    for(int x=0;x<N;x++)for(int d=0;d<N;d++){
        I a=cell(x,N),b=cell(d,N),zeta=graphY(a,b);
        I g0=trim(G,a,zeta,b),j=trim(J,a,zeta,b);
        bool center=(offset==n/2-1&&x==N-1)||(offset==n/2&&x==0);
        mpz_class val=-g0.u;
        if(!center)val=std::max(val,(offset<n/2?mpz_class(-j.u):j.l));
        check(val>0,"root sign at "+std::to_string(x)+","+std::to_string(d));
        margin=std::min(margin,val);
        if(g0.u<0)++negative;else ++sign;
    }
    cout<<" negative "<<negative<<" derivative "<<sign<<" margin "<<fmt(I(margin,margin),10)<<endl;
    const I origin=I(2*offset+1-n)*p.R/n,dr=p.R/n;
    // Root brackets inside this tile, bounded by 64 parameter subintervals.
    I w=dec(offset==0||offset==5?".14":offset==1||offset==4?".10":".007");
    if(!p.lower && (offset==1||offset==4))w=dec(offset==1?".09":".11");
    if(offset<n/2)w=-w;
    I a=(w-origin)/dr;
    check(magnitude(a).u<=I::scale,"bracket lies in tile");
    I start=(offset==1||offset==4)?dec(p.lower?".015":".049"):p.d0;
    check(start.l>=p.d0.l && start.u<p.d1.l,"bracket parameter");
    I span=(p.d1-start)/2;
    mpz_class score=I::scale;
    for(int d=0;d<N;d++){
        I b=(start+span+span*cell(d,N)-p.d0-dw)/dw;
        b=I(std::max(b.l,unit.l),std::min(b.u,unit.u));
        I result=trim(G,a,graphY(a,b),b);
        score=std::min(score,(offset==0||offset==5?result.l:mpz_class(-result.u)));
    }
    cout<<" bracket "<<fmt(w,4)<<" margin "<<fmt(I(score,score),10)<<endl;
    check(score>0,"root bracket");
}
}
int main(){
    try{
        for(bool lower:{true,false})for(int j=0;j<6;++j)seams::tile(seams::Params(lower),j);
        std::cout<<"PASS local seam bounds and root signs in both closed charts."<<std::endl;
    }catch(const std::exception&e){std::cerr<<e.what()<<std::endl;return 1;}
    return std::cout.good()?0:2;
}
