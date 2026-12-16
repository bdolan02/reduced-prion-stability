// Independent high-precision starts for the three smaller gaps.
// The last lines encode the polynomial states and derivative boxes in units 2^-224.
#include "prefix.hpp"
#include "angular.hpp"
namespace prefix {
using Direction=interior::Angular<Trajectory>;
Direction direction(const Trajectory&r,const Y0&start,int n,int k,int side,int sign){
    I arg=I(side)*(interior::trial(k,side,n)+ball(interior::dq));
    I gap=tiny(n),scale=I(k==1?3008:178)*gap/128;
    B x;
    for(int i=0;i<3;i++)x[i]=eval(start[i][0],arg);
    return Direction(r,arg,scale,interior::initialVector(x,sign,gap,scale));
}
void output(const Y0&z){
    for(const auto&row:z){
        for(const auto&a:row[0].c)cout<<a<<" ";
        cout<<row[0].e<<endl;
    }
}
void run(const Orbit&o,int n,int k){
    check(n>=7&&n<=9&&k>=1&&k<=2,"index");
    I gap=tiny(n);int end=14400*(n-6);
    auto y=launch(o,k,gap);
    Trajectory p(kick(y,1,gap)),m(kick(y,-1,gap));
    Direction w[4]={direction(p,y,n,k,-1,1),direction(m,y,n,k,-1,-1),
            direction(p,y,n,k,1,1),direction(m,y,n,k,1,-1)};
    auto signal=[&](){return mag((p.z[2][0]-m.z[2][0]).range())+p.lift[2]+m.lift[2];};
    I prev=signal(),upper;
    cout<<"begin "<<n<<" "<<k<<" "<<end<<endl;
    for(int t=0;t<end;t+=interior::TIME){
        B a=p.panel(),b=m.panel();
        for(auto&r:w)r.panel();
        I y=signal();
        I err=interior::h*interior::h*mag(interior::acc(a)-interior::acc(b))/8;
        upper=maxup(upper,maxup(y,prev)+err);prev=y;
        if((t+interior::TIME)%(interior::TIME*interior::BLOCK)==0){
            p.close();m.close();for(auto&r:w)r.close();
        }
        if((t+interior::TIME)%7200==0){
            cout<<"checked "<<t+interior::TIME<<" discrepancy "<<fmt(upper,13)<<" lift "<<show(p.lift,36)<<endl;
        }
    }
    check(end%(interior::TIME*interior::BLOCK)==0&&upper.u<interior::cutoff.l,"prefix coverage");
    cout<<"state224"<<endl;
    output(p.save());output(m.save());
    cout<<"direction224"<<endl;
    for(auto&r:w)for(auto&x:r.vel.full())cout<<x.l<<" "<<x.u<<endl;
    cout<<"PASS prefix "<<n<<" "<<k<<endl;
}
}
int main(int argc,char**argv){
    try{
        check(argc==4,"usage: prefix return.txt decade band");
        interior::thresholds();prefix::run(phase::Orbit(argv[1]),std::stoi(argv[2]),std::stoi(argv[3]));
    }catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<std::endl;return 1;}
}
