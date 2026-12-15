// Return bounds for the attracting disk near gamma_-.
#include "section.hpp"
namespace central {
void lower(){
    Vec q;
    for(int i=0;i<4;++i){
        string s;
        check(bool(cin>>s),"fold seed");
        q[i]=dec(s)+ball(".0000000000000000000001");
    }
    string rest;check(!(cin>>rest),"trailing data");
    auto a=march<10>(q,288,40);
    V<I> A,B,C,D;
    for(int i=0;i<3;i++){
        A[i]=a.jac[i][0];B[i]=a.jac[i][1];C[i]=a.jac[i][2];D[i]=a.jac[i][3];
    }
    auto base=det3(B,C,D);
    check(base.u<0 && determinant(a.jac).l>0,"lower fold signs");
    I k=-det3(A,C,D)/base;
    inside(k,".52012",".52013","lower slope");
    I th=det3(A,B,D)/base,tv=-B[0]/C[0],tr=-D[0]/C[0];
    cout<<"k "<<fmt(k,11)<<" t derivatives "<<fmt(th,9)<<fmt(tv,9)<<fmt(tr,9)<<endl;
    I delta=dec(".00018");
    M v=M::variable(1,dec(".001")),w=M(delta)+M::variable(2,delta);
    M r=M(q[3])+w;
    for(int i:{-1,1}){
        M h=M(I(i)*dec(".016"))+M::variable(0,dec(".016"));
        M H=M(q[0])+h,y=M(q[1])+M(k)*h+v;
        M L=M(q[2])+M(th)*h+M(tv)*v+M(tr)*w;
        auto u=first<10,true>(H,y,r,L,M(k),dec(".00055"),192,22,true);
        J<M,10> g(r);g[3]=M(1);
        auto field0=field(u,g/6400);
        auto pr=[&](int i,int j){return u[i][j]-field0[i][0]*u[0][j]/field0[0][0];};
        for(int j=1;j<=3;j++){
            M p=pr(1,j),v=pr(2,j)-M(k)*p;
            if(j==1){inside(p.range(),".984","1.016","horizontal");inside(v.range(),"-.01",".01","vertical");}
            if(j==2){inside(p.range(),"-3.06","-2.94","horizontal");inside(v.range(),".20",".26","vertical");}
            if(j==3){inside(p.range(),".27",".30","horizontal");inside(v.range(),".117",".126","vertical");}
            cout<<j<<" P "<<fmt(p.range(),7)<<" V "<<fmt(v.range(),7)<<endl;
        }
    }
}
}
int main(){
    try{central::lower();}
    catch(const std::exception&e){std::cerr<<e.what()<<std::endl;return 2;}
    return std::cout.good()?0:3;
}
