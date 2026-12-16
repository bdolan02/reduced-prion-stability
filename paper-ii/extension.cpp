// Continue all signed starts at one of the three smaller gaps.
// Read the output of prefix.cpp (covered separately and reproduced bytewise).
#include "angular.hpp"
#include <fstream>
namespace interior {
using Number=mpz_class;
struct Resume {
    int n,k,begin;
    struct Poly{array<Number,7> coef{};Number radius;};
    array<array<Poly,3>,2> values;
    array<B,4> velocities;
    Resume(int n,int k,const string&path):n(n),k(k),begin(14400*(n-6)){
        std::ifstream f(path);
        string s;int a,b,t;
        check(n>=7&&n<=9&&(k==1||k==2),"index");
        check(bool(f>>s>>a>>b>>t)&&s=="begin"&&a==n&&b==k&&t==begin,"prefix id");
        while(f>>s&&s!="state224"){}
        check(f&&s=="state224","data");
        for(auto &z:values)for(auto &p:z){
            for(auto&x:p.coef)f>>x;
            f>>p.radius;check(f&&p.radius>=0,"polynomial");
        }
        check(bool(f>>s)&&s=="direction224","tangent");
        for(auto &v:velocities)for(auto&x:v){
            f>>x.l>>x.u;check(f&&x.l<=x.u,"vector");
        }
        check(bool(f>>s)&&s=="PASS"&&bool(f>>s>>a>>b)&&s=="prefix"&&a==n&&b==k&&!(f>>s)&&f.eof(),"terminator");
    }
    Y load(int sign,I radius)const{
        check(radius.l>0&&radius.u<=I::scale,"parameter radius");
        Y a;
        for(int i=0;i<3;i++){
            const auto&p=values[sign==1?0:1][i];auto&v=a[i][0];
            I pow(1);
            for(int j=0;j<7;j++){
                P q(pow*I(p.coef[j],p.coef[j]));
                v.c[j]=q.c[0];v.e+=q.e;v.guard();
                pow=pow*radius;
            }
            v+=P(I(-p.radius,p.radius));
        }
        return a;
    }
    Pair family(I radius)const{return Pair(load(1,radius),load(-1,radius));}
    Angular<Bundle> direction(const Bundle&b,int i)const{
        int side=i<2?-1:1;
        I x=I(side)*(trial(k,side,n)+ball(dq))/sizeQ;
        return Angular<Bundle>(b,x,I(k==1?3008:178)*tiny(n)/128,velocities.at(i));
    }
};
void outer(const Resume&a,int first,int past){
    Pair p=a.family(I(1)/(1<<first));
    int level=first;
    for(int t=a.begin;t<terminalTime(a.n,a.k);t+=TIME){
        p.plus.panel();p.minus.panel();
        if((t+TIME)%(TIME*BLOCK))continue;
        p.close();
        I s(I::scale/2,I::scale);
        I x=absI(p.diff(s)),y=absI(p.diff(-s));
        if(x.l>hit.u&&y.l>hit.u){
            cout<<"band "<<a.k<<" exponent "<<level<<" time "<<t+TIME
                <<" gap for positive and negative "<<fmt(x,13)<<" "<<fmt(y,13)<<endl;
            if(++level==past)return;
            p.shrink(2);
        }
    }
    throw runtime_error("missing outer witness");
}
void core(const Resume&a,const Orbit&cycle){
    Pair p=a.family(sizeQ);
    Angular<Bundle> w[4]={a.direction(p.plus,0),a.direction(p.minus,1),
        a.direction(p.plus,2),a.direction(p.minus,3)};
    I q=span(-(trial(a.k,-1,a.n)+dq),trial(a.k,1,a.n)+dq)/sizeQ;
    I prev=mag(p.diff(q)),best;
    int end=terminalTime(a.n,a.k),tmax=-1,refines=0;
    cout<<"central "<<a.n<<" "<<a.k<<" tested argument "<<fmt(q,11)<<endl;
    for(int t=a.begin;t<end;t+=TIME){
        I charge=p.panel(),curr=mag(p.diff(q)),m=maxup(prev,curr)+charge;
        for(auto&r:w)r.panel();
        if(m.u>=cutoff.l){m=refined(p,q,prev,curr,charge);++refines;}
        if(m.u>best.u){tmax=t;best=m;}
        prev=curr;
        if((t+TIME)%(TIME*BLOCK)==0||t+TIME==end){
            p.close();for(auto&r:w)r.close();
        }
        if((t+TIME)%20000==0)cout<<"through "<<t+TIME<<" max "<<fmt(best,12)<<" lift "<<show(p.plus.lift,12)<<endl;
    }
    Terminal z(p,cycle);
    for(int i=0;i<2;i++){
        auto l=w[2*i].projectAt(z.plus),r=w[2*i+1].projectAt(z.minus);
        int side=2*i-1;
        I drift=I(side)*signs(a.k,side)*(r.shift-l.shift),cost=l.charge+r.charge;
        cout<<"band "<<a.k<<" side "<<side<<" lag derivative "<<fmt(drift,7)<<" charge "<<fmt(cost,7)<<endl;
        check(drift.l>cost.u,"monotone limiting lag");
    }
    I charge=p.panel(),last=maxup(prev,mag(p.diff(q)))+charge;
    if(last.u>best.u){tmax=end;best=last;}
    cout<<"final "<<end+TIME<<" max "<<fmt(best,13)<<" panel "<<tmax<<" refined "<<refines<<endl;
    z.deep();z.test(a.k,-1,a.n);z.test(a.k,1,a.n);
    check(best.u<cutoff.l,"central prefix");
    cout<<"PASS core and both lag derivatives "<<a.n<<" "<<a.k<<endl;
}
void run(const Orbit&cycle,const Resume&a){
    thresholds();
    cout<<"continue "<<a.n<<" "<<a.k<<" from "<<a.begin<<endl;
    core(a,cycle);
    outer(a,0,8);outer(a,8,11);
    cout<<"PASS continuous phase test "<<a.n<<" "<<a.k<<endl;
}
}
int main(int argc,char**argv){
    try{
        check(argc==5,"usage: extension start.txt decade band prefix-output");
        interior::run(phase::Orbit(argv[1]),interior::Resume(std::stoi(argv[2]),std::stoi(argv[3]),argv[4]));
    }catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<std::endl;return 1;}
}
