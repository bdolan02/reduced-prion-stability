// Derivative of the period, phase drift and total delay at the right fold.
// Adapted from fold-threshold/delay.cpp. Here Delta = r-r_f.
#include "validate.hpp"

I root(const I &x){
    check(x.l>0,"positive square root");
    mpz_class a=x.l*I::scale,b=x.u*I::scale,lo,hi;
    mpz_sqrt(lo.get_mpz_t(),a.get_mpz_t());
    mpz_sqrt(hi.get_mpz_t(),b.get_mpz_t());
    return I(lo,hi+1);
}

I arctan_inverse(int n){
    I x=I(1)/n,t=x,a;
    for(int i=0;i<21;++i){
        a+=t/(2*i+1);
        t=-t*x*x;
    }
    return a+I((t/43).l,0);
}

void compute(const Vec& box,int panels,int order){
    auto u=march<10>(box,panels,order);
    auto &J=u.jac;
    V<I> a,b,c,d;
    for(int i=0;i<3;++i){
        a[i]=J[i][0];b[i]=J[i][1];c[i]=J[i][2];d[i]=J[i][3];
    }
    I det=det3(b,c,d);
    I aug=-J[3][0]*det+J[3][1]*det3(a,c,d)-J[3][2]*det3(a,b,d)+J[3][3]*det3(a,b,c);
    check(det.l>0 && aug.u<0 && u.speed.u<0,"fold signs");
    check(u.det.l>0 && u.det.u<I::scale,"transverse multiplier");
    I kappa=-aug/(I(2)*det*det);
    I beta=-det/(u.speed*(I(1)-u.det));
    I A=beta*kappa;
    check(beta.l>I::decimal(".09516").u && beta.u<I::decimal(".09518").l,"beta check");
    check(kappa.l>I::decimal("4.2942").u && kappa.u<I::decimal("4.2943").l,"curvature check");
    I period=box[2]*I(128);
    I slope=I(128)*det3(a,b,d)/det;
    I drift=-slope/A;
    I pi=I(16)*arctan_inverse(5)-I(4)*arctan_inverse(239);
    I returns=pi/root(A*beta);
    I time=period*returns/I(80);
    check(slope.u<0 && drift.l>0,"period changes along the branch");
    std::cout<<"panels "<<panels<<" order "<<order<<"\n";
    for(auto [name, value]:std::initializer_list<std::pair<std::string,I>>{
        {"fold kappa",kappa},{"parameter coefficient",beta},{"quadratic coefficient",A},
        {"period derivative",slope},{"logarithmic drift",drift},
        {"scaled return count",returns},{"full delay",time},{"half delay",time/2}})
        std::cout<<name<<" "<<fmt(value,11)<<"\n";
}

int main(int argc,char**argv){
    try{
        check(argc==2,"supply the fold seed");
        std::ifstream input(argv[1]);
        Vec box;
        I r=I::decimal("0."+std::string(21,'0')+"1");
        for(int i=0;i<5;i++){
            std::string s;
            check(bool(input>>s),"fold seed");
            I v=I::decimal(s);
            if(i==3){check(v.l==0 && v.u==0,"nonzero p");continue;}
            box[i<3?i:3]=v+I(-r.u,r.u);
        }
        std::string extra;
        check(!(input>>extra),"seed end");
        compute(box,288,40);
        compute(box,320,42);
        std::cout<<"PASS period derivative, drift and delay\n";
    }catch(const std::exception& e){
        std::cerr<<"FAIL "<<e.what()<<"\n";
        return 1;
    }
}
