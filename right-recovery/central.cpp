#include "section.hpp"

namespace central {
void tangent(const Fold& f){
    cout<<"Tangent segment, v=w=0"<<endl;
    P h(dec(".06"));std::swap(h.c[0],h.c[1]);
    P H=P(f.H)+h,k=P(f.k),y=P(f.y)+k*h,r=P(f.r),L=predict(f,h,P(),P());
    auto u=first<10>(H,y,r,L,k,dec(".0004"),194,22);
    auto field0=field(u,J<P,10>(r)/6400);
    V<J<P,3>> t;
    for(int i=0;i<3;i++){t[i][0]=u[i][0];t[i][1]=field0[i][0];}
    auto acc=field(t,J<P,3>(r)/6400);
    P dt=-u[0][1]/field0[0][0];
    V<P> W;
    for(int i=0;i<3;i++)W[i]=u[i][4]+P(2)*field0[i][1]*dt+acc[i][1]*dt*dt;
    auto pr=[&](int i){return (W[i]-field0[i][0]*W[0]/field0[0][0])/2;};
    P E=pr(1),G=pr(2)-k*E;
    inside(E.range(),".074",".149","tangent H");
    inside(G.range(),"-.336","-.222","tangent v");
    cout<<"  E "<<fmt(E.range(),8)<<" G "<<fmt(G.range(),8)<<endl;
    for(string s:{".75","1.25"}){
        I gain=(E-P(dec(s))*G).range();
        above(gain,".24","quadratic gain");
        cout<<"  slope "<<s<<" E-sG "<<fmt(gain,8)<<endl;
    }
}

void patch(const Fold& f,int sign){
    cout<<(sign<0?"Negative":"Positive")<<" h half"<<endl;
    M h=M(I(sign)*dec(".03"))+M::variable(0,dec(".03"));
    M v=M::variable(1,dec(".016")),w=M(dec(".035"))+M::variable(2,dec(".035"));
    M H=M(f.H)+h,k=M(f.k),y=M(f.y)+k*h+v,r=M(f.r)+w,L=predict(f,h,v,w);
    auto u=first<3>(H,y,r,L,k,dec(".0009"),190,21);
    J<M,3> g(r);g[2]=M(1);
    auto field0=field(u,g/6400);
    auto pr=[&](int i,int j){return u[i][j]-field0[i][0]*u[0][j]/field0[0][0];};
    M A=pr(1,1),B=pr(1,2),C=pr(2,1)-k*A,F=pr(2,2)-k*B;
    inside(A.range(),"-1.131","-.99","A");
    inside(B.range(),".298",".353","B");
    inside(C.range(),"-.036",".088","C");
    inside(F.range(),".175",".235","F");
    cout<<"  A "<<fmt(A.range(),8)<<" B "<<fmt(B.range(),8)
        <<" C "<<fmt(C.range(),8)<<" F "<<fmt(F.range(),8)<<endl;
    for(string s:{".75","1.25"}){
        I trans=(A-M(dec(s))*C).range(),param=(B-M(dec(s))*F).range();
        inside(trans,"-1.24","-.94","transverse combination");
        above(param,".004","parameter combination");
        cout<<"  slope "<<s<<" A-sC "<<fmt(trans,8)<<" B-sF "<<fmt(param,8)<<endl;
    }
}
void consequences(const Fold& f){
    const I unit(0,I::scale);
    I h=ball(".06"),v=ball(".016"),w=unit*dec(".07");
    I hh=unit*dec(".0036");
    I Hout=f.H+h+dec(".149")*hh+dec("1.131")*v+dec(".353")*w;
    I vout=-dec(".336")*hh+dec(".088")*v+dec(".235")*w;
    inside(Hout,"-6.094","-5.912","returned mark H");
    inside(vout,"-.00262",".01786","returned mark v");
    above(dec("14.66")-Hout/2,"17.61","second mark time");
    cout<<"Returned H "<<fmt(Hout,8)<<" v "<<fmt(vout,8)<<endl;
}
} // namespace central

int main(){
    try{
        auto f=central::point();
        central::tangent(f);
        central::patch(f,-1);
        central::patch(f,1);
        central::consequences(f);
        std::cout<<"PASS fold and first-return drift"<<std::endl;
    }catch(const std::exception& e){std::cerr<<e.what()<<std::endl;return 1;}
}
