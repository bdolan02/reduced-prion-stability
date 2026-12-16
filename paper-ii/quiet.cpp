// Common-clock bound on *all* times for the two exact exceptional phases.
#define QUIET
#include "enclosure.hpp"
#include "claims.hpp"
namespace quiet {
using namespace phase;
using tracking::State;
using tracking::TIME;
using tracking::BLOCK;
using tracking::Poly;
using tracking::point;
constexpr int LIMIT=164000;
const I kappa=dec("1.308");
const I hA=dec("-5.929316478"),yA=dec("-10.088796993");
struct Mark{
    I u,v,t;
    bool ok=false;
    explicit Mark(const B&z){
        if(mag(z[0]+I(1)).u>dec(".135").u||mag(z[1]-hA).u>dec(".12").u)return;
        I r=dec(".026");
        auto a=init<1>(z),b=symtube(a,r);
        I speed=rhs(val(b))[0];
        if(speed.u>=0||mag(z[0]+I(1)).u>=(-speed*r).l)return;
        t=ball(r);
        for(int i=0;i<16;i++){
            I m=midpoint(t);
            t=intersect(t,m-(step(a,b,m,23)[0][0]+I(1))/speed);
        }
        B q=val(step(a,b,t,23));
        u=q[1]-hA;v=q[2]-yA-kappa*u;
        ok=mag(u).u<dec(".0019").l&&mag(v).u<dec(".000475").l;
    }
};
B exact(const Orbit&o,int k){
    I theta=rootTime(k)/128;
    I m=midpoint(theta);
    int n=k==1?212:484;
    auto z=init<1>(o.s);
    for(int i=0;i<n;i++)z=step(z,m/n,44);
    return val(step(z,symtube(z,tiny(32)),theta-m,12));
}
struct Visibility{
    I lower,upper;
    int witness=0;
    void panel(const Poly&v,int t){
        I a=point(v,I(0)),x=a.l<0?-a:a;
        if(x.l>lower.l){lower=I(x.l,x.l);witness=t;}
        I z=mag(point(v,I(0,I::scale)));
        if(z.u>upper.u){
            for(int i=0;i<8;i++){
                I s(I(i).l,I(i+1).u);
                upper=maxup(upper,mag(point(v,s/8)));
            }
        }
    }
};
void test(const Orbit&o,int k,int n){
    B c=exact(o,k);I d=tiny(n),eps=V0(c)*d/128;
    State l(c-eps*e(1)),u(c+eps*e(1));
    Visibility seen;
    cout<<"root "<<k<<" n "<<n<<" start "<<show(c,21)<<endl;
    I target=I(750)*d;
    for(int t=0;t<LIMIT;t+=TIME){
        auto lo=val(l.whole),hi=val(u.whole);
        auto a=l.panel(),v=u.panel();
        for(size_t i=0;i<v.size();i++)v[i]-=a[i];
        seen.panel(v,t);
        if(t%20000==0)cout<<"at "<<t<<" max/d "<<fmt(seen.upper/d,5)<<" log width bits "<<l.worst<<" "<<u.worst<<endl;
        if((t+TIME)%(TIME*BLOCK)==0){l.close_block();u.close_block();}
        if(t>=45000){
            Mark r(lo),s(hi);
            if(!r.ok||!s.ok)continue;
            I mark=maxup(mag(r.u-s.u),I(4)*mag(r.v-s.v));
            I dt=mag(r.t-s.t);
            I future=I(20)*mark+dec("3.18")*dt;
            cout<<"A pair at "<<t<<" mark/d "<<fmt(mark/d,6)
                <<" time diff/d "<<fmt(dt/d,6)<<" tail/d "<<fmt(future/d,5)<<endl;
            if(future.u>target.l)continue;
            I m=maxup(seen.upper,future);
            cout<<"lower witness t "<<seen.witness<<" max/d "<<fmt(I(seen.lower.l,m.u)/d,8)
                <<" ratio sup "<<fmt(scalar_exp(I(seen.lower.l,m.u)),12)<<endl;
            check(m.u<target.l&&scalar_exp(m).u<dec("1.001").l,"visibility");
            cout<<"PASS all-time root "<<k<<" n "<<n<<" through "<<t+TIME<<" plus tail"<<endl;
            return;
        }
    }
    throw runtime_error("no tail entrance");
}
}
int main(int argc,char**argv){
    try{
        check(argc==2||argc==4,"usage: quiet return.txt [root decade]");
        phase::Orbit o(argv[1]);
        if(argc==4){
            int k=std::stoi(argv[2]),n=std::stoi(argv[3]);
            check(k>=1&&k<=2&&n>=6&&n<=9,"range");quiet::test(o,k,n);
        }else for(int n=6;n<=9;n++)for(int k=1;k<=2;k++)quiet::test(o,k,n);
    }catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<std::endl;return 1;}
}
