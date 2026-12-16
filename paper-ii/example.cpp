// Two rational phase choices, fixed gap. Direct integrations in the original
// elapsed clock, with continuous exclusions and samples for the illustration.
#include "enclosure.hpp"
namespace example {
using namespace phase;
using tracking::State;
using tracking::Poly;
using tracking::AJ;
using tracking::TIME;
using tracking::BLOCK;
using tracking::point;
const I level=dec(".009950330853168082848215357544")+I(0,tiny(30).u);
const I one(0,I::scale);
I derivative(const Poly&p,I u,int degree){
    I v;
    for(int j=AJ;j>=degree;j--){
        int k=degree==1?j:j*(j-1);
        v=u*v+I(k)*p[j];
    }
    return v; // derivative with respect to normalized panel time
}
I gap(const Poly&p,I u){return point(p,u)-level;}
void hidden(const Poly&p,I u,int depth=0){
    if(mag(point(p,u)).u<level.l)return;
    check(depth<30,"prefix exclusion");
    auto m=midpoint(u);
    hidden(p,I(u.l,m.u),depth+1);hidden(p,I(m.l,u.u),depth+1);
}
I simple(const Poly&p,I arg,int sign,int t){
    I a=I(sign)*gap(p,I(arg.l,arg.l)),b=I(sign)*gap(p,I(arg.u,arg.u));
    check(a.u<0&&b.l>0,"endpoint signs");
    check((I(sign)*derivative(p,arg,1)).l>0,"orientation");
    for(int i=0;i<8;i++){
        I m=midpoint(arg);
        arg=intersect(arg,m-gap(p,m)/derivative(p,arg,1));
    }
    return I(t)+I(TIME)*arg;
}
struct Test{
    I first,peak,later,width;
    void run(const Orbit&o,int sign){
        I theta=dec("317.564423541165")+I(sign)*tiny(6);
        auto z=init<1>(o.s);
        for(int i=0;i<104;i++)z=step(z,theta/128/104,33);
        B b=val(z);I eps=tiny(6)*V0(b)/128;
        State a(b-eps*e(1)),p(b+eps*e(1));
        std::cout<<"phase side "<<sign<<" launch "<<fmt(theta,13)<<endl;
        bool saw=false,met=false;
        for(int t=0;t<9400;t+=TIME){
            auto r=p.panel(),q=a.panel();
            for(int j=0;j<=AJ;j++)r[j]-=q[j];
            // Absolute log ratio converted to percentage excess; plot guides.
            if(t>=6200)cout<<"curve "<<sign<<" "<<t<<" "<<fmt(I(100)*(scalar_exp(tracking::absI(point(r,I(0))))-I(1)),12)<<"\n";
            if(t==7500){
                check(point(r,one).l>0&&derivative(r,one,2).u<0,"positive pulse, strict concavity");
                check(gap(r,0).u<0&&gap(r,1).u<0,"ends hidden");
                check(derivative(r,0,1).l>0&&derivative(r,1,1).u<0,"unique peak");
                I loc=one;
                for(int i=0;i<8;i++){
                    I m=midpoint(loc);
                    loc=intersect(loc,m-derivative(r,m,1)/derivative(r,loc,2));
                }
                peak=gap(r,loc);
                check((I(sign)*peak).u<0,"height");
                cout<<"peak "<<sign<<" t "<<fmt(I(t)+I(TIME)*loc,12)<<" excess log "<<fmt(peak,18)<<endl;
                if(sign<0){
                    I lo=dec(".58")/TIME,c1=dec(".59")/TIME,c2=dec(".595")/TIME,hi=dec(".61")/TIME;
                    first=simple(r,I(lo.l,c1.u),1,t);
                    I leave=simple(r,I(c2.l,hi.u),-1,t);
                    width=leave-first;
                    inner(width,".0191",".0192","width");
                    cout<<"entry "<<fmt(first,12)<<" exit "<<fmt(leave,12)<<" duration "<<fmt(width,12)<<endl;
                }
                for(int i=-40;i<=40;i++){
                    I offset=(dec(".5928543")+I(i)*tiny(3)/2);
                    cout<<"zoom "<<sign<<" "<<i<<" "<<fmt(I(1000000)*I(1000000)*gap(r,offset/TIME),6)<<"\n";
                }
                saw=true;
            }else if(t==8820){
                check(point(r,one).l>0,"rising segment");
                later=simple(r,one,1,t);
                if(sign>0)first=later;
                cout<<"later "<<sign<<" "<<fmt(later,12)<<endl;
                met=true;
            }else if(t<8820)hidden(r,one);
            if((t+TIME)%(BLOCK*TIME)==0){p.close_block();a.close_block();}
        }
        check(saw&&met,"coverage");
        cout<<"PASS exact phase "<<sign<<" first "<<fmt(first,11)<<endl;
    }
};
void test(const Orbit&o){
    check(scalar_exp(I(level.l,level.l)).u<dec("1.01").l&&scalar_exp(I(level.u,level.u)).l>dec("1.01").u,"level");
    Test a,b;a.run(o,-1);b.run(o,1);
    inner(b.first-a.first,"1320","1322","jump");
    cout<<"PASS two starts: separation of first times "<<fmt(b.first-a.first,10)<<" fraction of turn between launches "<<fmt(I(2)*tiny(6)/(I(128)*o.L),17)<<endl;
}
}
int main(int argc,char**argv){
    try{check(argc==2,"usage: example return.txt");example::test(phase::Orbit(argv[1]));}
    catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<std::endl;return 1;}
}
