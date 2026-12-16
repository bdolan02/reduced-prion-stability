// Exact upper decision times for the two records at the marked phase.
// See FINITE.md for the global entry proof and linear elimination argument.
#include "match.hpp"
using namespace fit;
const I loose=dec(".0105");
I margin(int m){return dec(".009950330853169")/m;}
const B start=lens(".10",".18",".0105");
const B tight=lens(".019",".012",".0106");
const B later=lens(".020",".0012","1.40");
const int tlist[]={896,2880,4480,6080,7680,9216,10880};
B readings(const Data&d,int j,int m,int t){
    B b={d.y(j,192),d.y(j,1472),d.y(j,t)};
    for(auto&v:b)v+=ball(j?margin(m):loose);
    return b;
}
void trim(const Data&d,const B&ref,B&box,const B&r,int a,int b){
    check(partof(box,r),"trim domain "+show(box,6));
    auto X=vary(r);
    Block obs={Map(read0(ref,X,a),r),Map(read0(ref,X,b),r),Map(read0(ref,X,896),r)};
    List l={box};
    B y={d.y(0,a)+ball(loose),d.y(0,b)+ball(loose),d.y(0,896)+ball(loose)};
    check(Match(0,obs,{}).narrow(l,y,6),"empty early bounds");
    box=l[0];cout<<a<<" "<<b<<" radius "<<show(ab(box),8)<<endl;
}
struct Decision{
    const Match& sol;
    int j;
    int count=0,leaves=0,tossed=0,deep=0;
    I least=I(100),largest=I(0),widest=I(0);
    void cover(List boxes,B y,int depth=0){
        count++;
        deep=std::max(deep,depth);
        if(!sol.narrow(boxes,y,5)){++tossed;return;}
        auto &z=boxes[2];
        I q=hull(dec(".989"),dec("1.009"));
        I dy=z[1]+shear*z[0];
        I gap=I(j)*((I(1)-shear*q)*z[0]-q*z[1]);
        if(gap.l>0&&mag(z[0]).u<dec(".000999").l&&mag(z[1]).u<dec(".000499").l&&mag(dy).u<dec(".0008").l){
            least.l=least.u=std::min(least.l,gap.l);
            largest=maxup(largest,mag(z[0]));
            widest=maxup(widest,mag(z[1]));
            ++leaves;return;
        }
        if(depth>=32){
            cout<<"FAIL box "<<show(y,10)<<" second "<<show(z,12)<<" F "<<fmt(gap,14)<<endl;
            throw runtime_error("corner limit");
        }
        int k=0;
        mpz_class sum=-1;
        for(int i=0;i<3;i++){
            auto d=y[i];
            const int factor[3]={1,18,24};
            mpz_class w=(d.u-d.l)*factor[i];
            if(w>sum){k=i;sum=w;}
        }
        B r=y;
        y[k].u=r[k].l=(y[k].u+y[k].l)>>1;
        cover(boxes,y,depth+1);cover(boxes,r,depth+1);
    }
};
int main(int argc,char**argv){
    check(argc==3,"return seed, records");
    Orbit o(argv[1]);Data d(argv[2]);B ref=reference(o);
    cout<<"reference at 896 "<<show(ref,15)<<endl;
    for(int j:{-1,1})for(int t=192;t<=1472;t+=64)
       check((mag(d.y(j,t)-d.y(0,t))+margin(1)).u<loose.l,"initial sample tolerance");
    B box0=box(start);
    trim(d,ref,box0,lens(".101",".181",".011"),704,1088);
    trim(d,ref,box0,lens(".045",".110",".011"),512,1216);
    trim(d,ref,box0,lens(".029",".05",".011"),384,1344);
    trim(d,ref,box0,lens(".025",".026",".011"),192,1472);
    check(partof(box0,tight),"first box "+show(box0,8));
    auto X=vary(tight),Y=vary(later);
    auto reach=pack(firstMark(o,ref,X),tight),advance=pack(nextMark(o,Y),later);
    Map a(read0(ref,X,192),tight),b(read0(ref,X,1472),tight);
    Chain chain={reach};
    List boxes={box0};
    for(int i=0;i<=6;i++){
        int t=tlist[i];
        Map f=i?Map(readMark(o,Y,i,t),later):Map(read0(ref,X,t),tight);
        Match fit(i,{a,b,f},chain);
        B y=readings(d,0,1,t);
        for(int j:{-1,1}){
            auto v=readings(d,j,1,t);
            for(int k=0;k<3;k++)y[k]=hull(y[k],v[k]);
        }
        check(fit.narrow(boxes,y,7),"empty input");
        cout<<"clock "<<t;
        for(int k=0;k<int(boxes.size());k++)cout<<" "<<k<<" "<<show(ab(boxes[k]),8);
        cout<<endl;
        if(i>=5)for(int j:{1,-1}){
            int m=i==5?2:1;
            Decision w{fit,j};
            w.cover(boxes,readings(d,j,m,t));
            check(w.leaves>0,"true cell");
            cout<<"PASS upper "<<j<<" factor 1/"<<m<<" at "<<t<<" boxes "<<w.count<<" kept "<<w.leaves<<" empty "<<w.tossed<<" depth "<<w.deep<<" min F "<<fmt(w.least,13)<<" max u,v "<<fmt(w.largest,9)<<" "<<fmt(w.widest,9)<<endl;
        }
        if(i<6){
            check(partof(boxes.back(),later),"next mark domain");
            if(i<5)chain.push_back(advance);
        }
    }
}
