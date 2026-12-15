// Finite cover for maxima, contacts and marked minima in THEOREM.md.
#include "dynamic.hpp"
#include "exit_check.hpp"
#include "descent.hpp"
#include <iostream>
#include <array>
#include <string>
using U=uint64_t;
constexpr int limit=36;
struct Tile {
    double u,v,g,dx,dy,dg;
};
struct Cover {
    bool tail, section;
    string& tree;
    array<U,15> counts{};
    U leaves=0,steps=0,weight=0;
    int level=0;
    double tmax=0, last=0;
    int stop=0;
    Tile current{};
    void dump(){
        auto [u,v,g,dx,dy,dg]=current;
        cerr.precision(17);
        cerr<<"box "<<u-dx<<" "<<u+dx<<" "<<v-dy<<" "<<v+dy<<" "<<g-dg<<" "<<g+dg<<" local time "<<last<<" max "<<tmax<<" guard "<<stop<<endl;
    }
    int outer(Tile t,int& axis){
        auto [u,v,g,dx,dy,dg]=t;
        T A(u),B(v); A.c[1]=dx;B.c[2]=dy;
        parameter=T(g);parameter.c[10]=dg;
        Box w;
        T upper;
        double M;
        if(tail){
            w={A,B,T(-28)};
            T e=ex(A),X=B-e*m,p=X*m;
            upper=X*X*(T(.5)-p.div(3)+p*p*.5)-A-T(1)+e-X.div(500);
            upper.check();
            M=peak_upper(upper.hi());
        }else{
            T K=ex(B)*32768.,E=ex(A);
            w={A,K+E*m,B};M=min(8.53125,u+dx);
            if(u+dx<=CAP && u-dx>=3 && v+dy< -9 && v-dy> -14){
                try{if(trigger(w,steps))return 11;}catch(Bad&){}
            }
            if(u-dx>=8.53125||w.H.lo()>128 || (K+E*128-T(128)).hi()<0 ||
               (K*(force(A-B)+T(m))+E-T(1)).hi()<0)return 1;
        }
        Criteria criteria(M);
        if(int j=criteria.barrier(w))return j;
        reset_clock();double time=0;stop=1;
        for(int i=0;i<10000;i++){
            if(++steps>100000000)throw runtime_error("root effort limit");
            time+=step(w,.33);last=time;tmax=max(time,tmax);stop=2;
            if(tail){
                if(i%3==0&&gained(A,B,w.H))return 2;
                if(w.x.lo()>0&&(ex(w.x)-w.x-T(1)-upper).lo()>0)return 9;
            }else{
                if((w.x-A).lo()>0)return 2;
                if(M<=CAP&&nearpeak(w,A))return 12;
                if(M<=CAP && w.H.c[0]<-4. && abs(w.x.c[0]+1)<.25){
                    try{if(transfer(w))return 11;}catch(Bad&){}
                }
                if(w.y.hi()<-28){
                    if(M<=CAP)return 10;
                    T E=ex(w.x),X=w.H-E*m,z=X*m;
                    T phi=X*X*(T(.5)-z.div(3)+z*z*.25-z*z*z.div(5));
                    if((E-w.x+phi-T(.26)+A-ex(A)).lo()>0)return 14;
                }
            }
            if(w.H.lo()>128||w.H.hi()<-128)return 3;
            if(int j=criteria.barrier(w))return j;
            // Effort limits cause subdivision. None is a success test.
            if(time>32){stop=3;return 0;}
            if(w.x.r>max(.45,-w.x.c[0]*.35)){stop=4;return 0;}
            if(w.y.r>.75){stop=5;return 0;}
            if(w.H.r>10){stop=6;return 0;}
            stop=1;
            if(i%4==0){
                auto influence=[&](int j){
                    return abs(w.x.c[j])+.6*abs(w.y.c[j])+.1*abs(w.H.c[j]);
                };
                double a=influence(1),b=influence(2),c=influence(10);
                if(a+b+c>.15)axis=(c>1.1*max(a,b))?2:((a>b)?0:1);
            }
        }
        return 0;
    }
    int inner(Tile t,int& axis){
        auto [u,v,g,dx,dy,dg]=t;
        T A(u),B(v); A.c[1]=dx;B.c[2]=dy;
        parameter=T(g);parameter.c[10]=dg;

        if(too_high(A,B))return 1;
        Box w{T(-1),A,initial_y(A,B)};
        Criteria criteria(CAP);
        reset_clock();
        double time=0;
        stop=1;
        for(int i=0;i<2000;i++){
            if(++steps>100000000)throw runtime_error("root effort limit");
            double prev=w.x.c[0];
            time+=step(w,.33);last=time;tmax=max(time,tmax);stop=2;
            if(w.x.lo()>CAP)return 2;
            if(w.y.hi()<-28)return 10;
            if(w.H.lo()>128||w.H.hi()<-128)return 3;
            if(int j=criteria.barrier(w))return j;
            if(nearpeak(w,T(CAP)))return 13;
            if(time>4.&&prev<-1.&&w.x.c[0]>=-1.22&&w.H.c[0]<-1.9){
                Box p=w;
                double save=timebound,low=timelower;
                try{
                    if(to_mark(p))if(int j=decrease(A,B,p))return j;
                }catch(Bad&){}
                timebound=save;timelower=low;
            }
            if(time>20.){stop=3;return 0;}
            if(w.x.r>max(.35,-w.x.c[0]*.25)){stop=4;return 0;}
            if(w.y.r>.32){stop=5;return 0;}
            if(w.H.r>5){stop=6;return 0;}
            stop=1;
            if(i%4==0){
                auto influence=[&](int j){
                    return abs(w.x.c[j])+.6*abs(w.y.c[j])+.1*abs(w.H.c[j]);
                };
                double a=influence(1),b=influence(2),c=influence(10);
                if(a+b+c>.00002)axis=(c>max(a,b))?2:((a>b)?0:1);
            }
        }
        return 0;
    }
    void visit(Tile t,int depth=0){
        auto [u,v,g,dx,dy,dg]=t;
        current=t;last=0;stop=0;
        int axis=(section?dx>=10*dy:tail?dx>=dy*3:dx*2>=dy)?0:1,code=0;
        if(dx<=(tail?4.:.25)&&dy<=(section?.03125:tail?4.:.5)){
            try{code=section?inner(t,axis):outer(t,axis);}catch(Bad&){}
        }
        if(code){
            tree+=char('A'+code-1);
            ++counts.at(code);++leaves;weight+=U(1)<<(limit-depth);
            level=max(level,depth);return;
        }
        if(depth>=limit){
            cerr.precision(15);
            cerr<<"unresolved box "<<u<<" "<<v<<" "<<g<<" +/- "<<dx<<" "<<dy<<" "<<dg<<endl;
            throw runtime_error("incomplete cover");
        }
        if(section && axis!=2){
            if(dx>dy*64.)axis=0;
            if(dy>dx*4.)axis=1;
            if(dx<.02*dg&&dy<.002*dg)axis=2;
        }else if(axis!=2){
            if(dx>dy*(tail?64.:8.))axis=0;
            if(dy>dx*(tail?8.:64.))axis=1;
            if(dx<(tail?.02:.0005)*dg&&dy<(tail?.01:.004)*dg)axis=2;
        }
        tree+=char('0'+axis);
        for(int sign:{-1,1}){
            if(axis==0)visit({u+sign*dx/2,v,g,dx/2,dy,dg},depth+1);
            if(axis==1)visit({u,v+sign*dy/2,g,dx,dy/2,dg},depth+1);
            if(axis==2)visit({u,v,g+sign*dg/2,dx,dy,dg/2},depth+1);
        }
    }
};

// First seven rectangles are maxima, last three are crossings.
// Bisection goes to the low child first. The second line is the full tree.
#ifdef PAIR_TEST
constexpr double edges[]={85.2109375,85.21875};
#else
constexpr double edges[]={85.2109375,85.5};
#endif
constexpr double rectangles[10][4]={
    {-.625,1,-28,-5.5},{1,2,-28,-5.5},{2,3,-28,-5.5},
    {3,4,-28,-5.5},{4,5,-28,-5.5},{5,6,-28,-5.5},
    {6,9,-28,-5.5},{-143,-28,-52,-8},{-143,-28,-8,9},
    {-143,-28,9,128}
};
// Root rectangles in (H,t).
constexpr double marks[10][4]={
    {-7.0,-6.75,-2.,.5},
    {-6.75,-6.5,-2.,.5},
    {-6.5,-6.25,-2.,.5},
    {-6.25,-6.0,-2.,.5},
    {-6.0,-5.75,-2.,.5},
    {-5.75,-5.5,-2.,.5},
    {-5.5,-5.25,-2.,.5},
    {-5.25,-5.0,-2.,.5},
    {-5.0,-4.75,-2.,.5},
    {-4.75,-4.5,-2.,.5}
};

int main(int argc,char**argv){
    if(argc!=3)return 1;
    for(int j:{1,2})
        if(argv[j][0]<'0'||argv[j][0]>'9'||argv[j][1])return 1;
    int band=argv[1][0]-'0',root=argv[2][0]-'0';
    if(band>1||fegetround()!=FE_TONEAREST)return 1;
    volatile double small=numeric_limits<double>::min();
    if(!(small*.5>0 && (small*.5)*2==small))return 1;
#ifdef PAIR_TEST
    if(band!=1)return 1; // The outer calculation is shared with the full interval.
#endif
    precise=(band==1);
    auto [a,b,c,d]=(precise?marks:rectangles)[root];
    double q=edges[0],top=edges[1];
    string tree;
    Cover z{!precise && root>=7,precise,tree};
    try{z.visit({(a+b)/2,(c+d)/2,(q+top)/2,(b-a)/2,(d-c)/2,(top-q)/2});}
    catch(const runtime_error& e){
        z.dump();cerr<<e.what()<<" steps="<<z.steps<<" leaves="<<z.leaves<<endl;
        return 2;
    }
    if(z.weight!=(U(1)<<limit)||tree.size()!=2*z.leaves-1)return 2;
    cerr.precision(17);cerr<<"tmax "<<z.tmax<<endl;
    cout.precision(14);cout<<"PASS "<<band<<" "<<root<<" "<<a<<" "<<b<<" "<<c<<" "<<d
        <<" "<<q<<" "<<top<<" leaves "<<z.leaves<<" steps "<<z.steps
        <<" depth "<<z.level<<" codes";
    for(int j=1;j<=14;j++)cout<<" "<<z.counts[j];
    cout<<"\n"<<tree<<endl;
    return cout.good()?0:2;
}
