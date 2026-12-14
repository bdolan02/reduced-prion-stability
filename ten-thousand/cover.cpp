// Finite cover for the extremum and small-K tests in EXTENSION.md.
#include "barrier.hpp"
#include "exit_check.hpp"
#include <iostream>
#include <array>
using U=uint64_t;
constexpr int limit=38;
struct Tile {
    double u,v,g,dx,dy,dg;
};
struct Cover {
    bool tail;
    int band;
    array<U,11> counts{};
    U leaves=0,steps=0,weight=0;
    int level=0;
    int test(Tile t,int& axis){
        auto [u,v,g,dx,dy,dg]=t;
        T A(u),B(v); A.c[1]=dx;B.c[2]=dy;
        parameter=T(g);parameter.c[10]=dg;
        Box w;
        T upper;
        double M;
        if(tail){
            w={A,B,T(-18)};
            T e=ex(A),X=B-e*m,p=X*m;
            upper=X*X*(T(.5)-p.div(3)+p*p*.5)-A-T(1)+e-X.div(500);
            upper.check();
            M=10;
            if(upper.hi()<83)M=4.5;
            else if(upper.hi()<237)M=5.5;
            else if(upper.hi()<657)M=6.5;
            else if(upper.hi()<1790)M=7.5;
            else if(upper.hi()<4900)M=8.5;
            if(int j=barrier(w,M,band))return j;
        }else{
            T K=ex(B)*32768.,E=ex(A);
            w={A,K+E*m,B};M=u+dx;
            if(w.H.lo()>128 || (K+E*128-T(128)).hi()<0 ||
               (K*(force(A-B)+T(m))+E-T(1)).hi()<0)return 1;
        }
        double time=0;
        for(int i=0;i<6000;i++){
            if(++steps>100000000)throw runtime_error("root effort limit");
            time+=step(w,.26);
            if(tail){
                if(i%3==0&&gained(A,B,w.H))return 2;
                if(w.x.lo()>0&&(ex(w.x)-w.x-T(1)-upper).lo()>0)return 9;
            }else{
                if((w.x-A).lo()>0)return 2;
                if(M<=3&&w.y.hi()<-18)return 10;
            }
            if(w.H.lo()>128||w.H.hi()<-128)return 3;
            if(int j=barrier(w,M,band))return j;
            // Effort limits cause subdivision. None is a success test.
            if(time>100||w.x.r>.45||w.y.r>.65||w.H.r>8)return 0;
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
    void visit(Tile t,int depth=0){
        auto [u,v,g,dx,dy,dg]=t;
        int axis=(tail?dx>=dy*3:dx*2>=dy)?0:1,code=0;
        if(dx<=(tail?4.:.25)&&dy<=(tail?4.:.5)){
            try{code=test(t,axis);}catch(Bad&){}
        }
        if(code){
            ++counts.at(code);++leaves;weight+=U(1)<<(limit-depth);
            level=max(level,depth);return;
        }
        if(depth>=limit){
            cerr<<"unresolved box "<<u<<" "<<v<<" "<<g<<" +/- "<<dx<<" "<<dy<<" "<<dg<<endl;
            throw runtime_error("incomplete cover");
        }
        if(axis!=2){
            if(dx>dy*(tail?64.:8.))axis=0;
            if(dy>dx*(tail?8.:64.))axis=1;
            if(dx<(tail?.02:.0005)*dg&&dy<(tail?.01:.004)*dg)axis=2;
        }
        for(int sign:{-1,1}){
            if(axis==0)visit({u+sign*dx/2,v,g,dx/2,dy,dg},depth+1);
            if(axis==1)visit({u,v+sign*dy/2,g,dx,dy/2,dg},depth+1);
            if(axis==2)visit({u,v,g+sign*dg/2,dx,dy,dg/2},depth+1);
        }
    }
};
int main(int argc,char**argv){
    if(argc!=3||string(argv[1]).size()!=1||string(argv[2]).size()!=1)return 1;
    int band=argv[1][0]-'0',root=argv[2][0]-'0';
    if(band<0||band>3||root<0||root>8)return 1;
    constexpr double ends[]={8.875,7.5,6.25,5,4};
    double q=ends[band+1],top=ends[band];
    int idx=0;
    if(fegetround()!=FE_TONEAREST||numeric_limits<double>::round_style!=round_to_nearest)
        return 1;
    U leaves=0,steps=0;
    auto run=[&](bool tail,double a,double b,double c,double d){
        if(root!=idx++)return;
        Cover z{tail,band};
        z.visit({(a+b)/2,(c+d)/2,(q+top)/2,(b-a)/2,(d-c)/2,(top-q)/2});
        if(z.weight!=(U(1)<<limit))throw runtime_error("weight");
        cout<<(tail?"boundary":"maximum")<<" ["<<a<<","<<b<<"] x ["<<c<<","<<d
            <<"] leaves "<<z.leaves<<" steps "<<z.steps<<" depth "<<z.level<<" codes";
        for(int j=1;j<=10;j++)cout<<" "<<z.counts[j];
        cout<<endl;
        leaves+=z.leaves;steps+=z.steps;
    };
    run(false,-1,2,-18,-5.5);
    run(false,2,3,-18,-5.5);
    run(false,3,4,-18,-5.5);
    run(false,4,10,-18,-5.5);
    run(true,-618,-18,-52,-20);
    run(true,-618,-18,-20,-5);
    run(true,-618,-18,-5,10);
    run(true,-618,-18,10,128);
    run(false,-2,-1,-18,-5.5);
    if(idx!=9||leaves==0)return 1;
    cout<<"PASS root "<<root<<", "<<q<<" <= 40000 gamma <= "<<top<<", "<<leaves<<" leaves, "<<steps<<" step attempts"<<endl;
}
