// True parameter derivatives, without differentiating Taylor model errors.
#include "angular.hpp"
namespace interior {
Angular<Bundle> direction(const Bundle&r,const Y&start,int k,int side,int sign){
    I arg=I(side)*(trial(k,side)+ball(dq))/sizeQ, scale=I(k==1?3008:178)*d0/128;
    B x;
    for(int i=0;i<3;i++)x[i]=eval(start[i][0],arg);
    return Angular<Bundle>(r,arg,scale,initialVector(x,sign,d0,scale));
}
void solve(const Orbit&o,const Orbit&a,int k){
    auto y=launch(o,k,0,sizeQ,d0);
    Pair p(y,d0);
    int end=k==1?81052:81720;
    Angular<Bundle> turns[4]={direction(p.plus,y,k,-1,1),direction(p.minus,y,k,-1,-1),
            direction(p.plus,y,k,1,1),direction(p.minus,y,k,1,-1)};
    for(int t=0;t<end;t+=TIME){
        p.plus.panel();p.minus.panel();
        for(auto&r:turns)r.panel();
        if((t+TIME)%(TIME*BLOCK)==0||t+TIME==end){
            p.close();for(auto&r:turns)r.close();
        }
        if((t+TIME)%20000==0)cout<<"band "<<k<<" derivative through "<<t+TIME<<" first vector at reset "<<(t+TIME)/(TIME*BLOCK)*(TIME*BLOCK)<<" "<<show(turns[0].vel.full(),8)<<endl;
    }
    Terminal z(p,a);
    for(int i=0;i<2;i++){
        auto l=turns[2*i].projectAt(z.plus),r=turns[2*i+1].projectAt(z.minus);
        int side=2*i-1;
        I drift=I(side)*signs(k,side)*(r.shift-l.shift),charge=l.charge+r.charge;
        cout<<"band "<<k<<" side "<<side<<" lag derivative "<<fmt(drift,7)<<" charge "<<fmt(charge,7)<<endl;
        check(drift.l>charge.u,"monotone limiting lag");
    }
    cout<<"PASS both lag derivatives "<<k<<endl;
}
}
int main(int argc,char**argv){
    try{check(argc==3||argc==4,"usage: tangent return.txt start.txt [band]");
        phase::Orbit o(argv[1]),a(argv[2]);
        if(argc==4)interior::solve(o,a,std::stoi(argv[3]));
        else for(int i=1;i<=2;i++)interior::solve(o,a,i);
    }catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<std::endl;return 1;}
}
