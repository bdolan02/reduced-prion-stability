// Limiting 1% phase lag at the attracting orbit. Uses the curvature
// and off-peak estimates in attractor.cpp.
#include "phase.hpp"
namespace lag {
using namespace phase;
void test(const Orbit&a){
    const I T=dec("1720.33805855")/128;
    auto z=init<1>(a.s);
    for(int i=0;i<576;i++)z=step(z,T/576,36);
    auto reg=symtube(z,dec(".002"));
    const I lo=dec(".40495360481236"),hi=dec(".40495360481237");
    for(int k=0;k<2;k++){
        I lag=(k?hi:lo)/128;
        B p=val(step(z,reg,lag/2,19)),m=val(step(z,reg,-lag/2,19));
        I g=p[2]-m[2],gp=rhs(p)[2]-rhs(m)[2];
        I gain=mag(gp)*mag(gp)/(I(4)*lag);
        I b=g+I(0,gain.u);
        I excess=scalar_exp(b)-dec("1.01");
        cout<<"lag "<<fmt(lag*I(128),15)<<" derivative "<<fmt(gp,17)<<" peak gain "<<fmt(gain,23)
            <<" peak ratio excess "<<fmt(excess,22)<<endl;
        check(k?excess.l>0:excess.u<0,"critical lag");
    }
    // From the shooting trace and determinant in aseed.out.
    I t(dec(".531656847991161").l,dec(".531656847991162").u);
    I d(dec(".045104748493584").l,dec(".045104748493585").u);
    I root=isqrt(t*t-I(4)*d),mu=(t+root)/2,nu=(t-root)/2;
    inner(mu,".42570338",".42570339","dominant");
    inner(nu,".10595346",".10595347","fast");
    cout<<"multipliers "<<fmt(mu,13)<<" "<<fmt(nu,13)<<endl;
    cout<<"PASS lag in [.40495360481236, .40495360481237] original units"<<endl;
}
}
int main(int argc,char**argv){
    try{check(argc==2,"usage: lag start.txt");lag::test(phase::Orbit(argv[1]));}
    catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<std::endl;return 1;}
}
