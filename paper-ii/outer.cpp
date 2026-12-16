// From either outer edge to the narrow central region, uniform visible witnesses.
#include "interior.hpp"
namespace interior {
void cover(const Orbit&o,int k,int first,int past){
    I d=tiny(6),scale=I(1)/(1<<first);
    Pair p(launch(o,k,0,scale,d),d);
    int level=first;
    cout<<"outer band "<<k<<" start "<<level<<" target "<<past<<endl;
    for(int t=0;t<88000;t+=TIME){
        p.plus.panel();p.minus.panel();
        if((t+TIME)%(TIME*BLOCK))continue;
        p.close();
        I u(I::scale/2,I::scale);
        I a=absI(p.diff(u)),b=absI(p.diff(-u));
        if(a.l>hit.u&&b.l>hit.u){
            cout<<"band "<<k<<" exponent "<<level<<" time "<<t+TIME
                <<" gap for positive and negative "<<fmt(a,13)<<" "<<fmt(b,13)<<endl;
            if(++level==past)return;
            p.shrink(2);
        }
    }
    throw runtime_error("no uniform witness");
}
void test(const Orbit&o,int k){
    cover(o,k,0,8);cover(o,k,8,11);
    cout<<"PASS annuli "<<k<<" from 1/2048 through 1"<<endl;
}
}
int main(int argc,char**argv){
    try{check(argc==2||argc==5,"usage: outer return.txt [band first past]");interior::thresholds();
        phase::Orbit o(argv[1]);
        if(argc==2){interior::test(o,1);interior::test(o,2);}
        else {
            int k=std::stoi(argv[2]),a=std::stoi(argv[3]),b=std::stoi(argv[4]);
            check(k>=1&&k<=2&&0<=a&&a<b&&b<=11,"range"); interior::cover(o,k,a,b);
        }
    }catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<std::endl;return 1;}
}
