// Prefix and terminal projection inside the two narrow intervals.
#include "core.hpp"
namespace interior {
const I d=tiny(6);
void solve(const Orbit&o,const Orbit&a,int k){
    Pair p(launch(o,k,0,sizeQ,d),d);
    int end=k==1?81052:81720;
    I q=span(-(trial(k,-1)+dq),trial(k,1)+dq)/sizeQ;
    I prev=mag(p.diff(q)),hi;int tmax=-1,nodes=0;
    cout<<"start band "<<k<<" normalized q "<<fmt(q,11)<<endl;
    for(int t=0;t<end;t+=TIME){
        I charge=p.panel();
        I current=mag(p.diff(q)),m=maxup(current,prev)+charge;
        if(m.u>=cutoff.l){m=refined(p,q,prev,current,charge);++nodes;}
        prev=current;
        if(m.u>hi.u){hi=m;tmax=t;}
        if((t+TIME)%(TIME*BLOCK)==0)p.close();
        if((t+TIME)%20000==0)cout<<"prefix "<<t+TIME<<" "<<fmt(hi,12)<<" lift "<<show(p.plus.lift,12)<<endl;
    }
    Terminal z(p,a);
    I charge=p.panel(),last=maxup(prev,mag(p.diff(q)))+charge;
    if(last.u>hi.u){hi=last;tmax=end;}
    cout<<"final "<<end+TIME<<" max "<<fmt(hi,13)<<" panel "<<tmax<<" refined "<<nodes<<endl;
    z.deep();z.test(k,-1);z.test(k,1);
    check(hi.u<cutoff.l,"prefix");
    cout<<"PASS core "<<k<<endl;
}
}
int main(int argc,char**argv){
    try{check(argc==3||argc==4,"usage: core return.txt start.txt [band]");interior::thresholds();
        phase::Orbit o(argv[1]),a(argv[2]);
        if(argc==4)interior::solve(o,a,std::stoi(argv[3]));
        else for(int i=1;i<=2;i++)interior::solve(o,a,i);
    }catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<std::endl;return 1;}
}
