// Independent point tests on the original two folds, the maximum and the
// other point at the level of the second endpoint. No floating-point tests.
#include "enclose.hpp"
#include "special.hpp"
using namespace arc;
using Q=Input<I>;
using Square=Input<Q>;

Square inverse(const Square& M) {
    Square a{},c{};
    for(int i=0;i<5;++i){
        c[i][i]=1;
        for(int j=0;j<5;++j){
            mpz_class mid=(M[i][j].l+M[i][j].u)>>1;
            a[i][j]=I(mid,mid);
        }
    }
    for(int j=0;j<5;++j){
        int k=j;
        for(int i=j+1;i<5;++i)if(magnitude(a[i][j]).u>magnitude(a[k][j]).u)k=i;
        std::swap(a[k],a[j]);std::swap(c[k],c[j]);
        auto d=a[j][j];
        for(int i=0;i<5;++i){a[j][i]=a[j][i]/d;c[j][i]=c[j][i]/d;}
        for(int i=0;i<5;++i)if(i!=j){
            auto f=a[i][j];
            for(int k2=0;k2<5;++k2){a[i][k2]-=f*a[j][k2];c[i][k2]-=f*c[j][k2];}
        }
    }
    return c;
}
Q read(const string& file,Condition kind){
    std::ifstream in(file);
    Q q{};
    for(int i=0;i<5;++i){
        if(kind==Condition::lower && i==3)continue;
        if(kind==Condition::upper && i==4){q[i]=I(10);continue;}
        string s;check(bool(in>>s),"short seed "+file);
        q[i]=I::decimal(s);
    }
    string rest;check(!(in>>rest),"long seed "+file);
    return q;
}
Q certify(const string& label,const Q& q,Condition kind,const I& level=I(0)){
    int power=(kind==Condition::other || kind==Condition::right)?22:26;
    I rho=I::decimal("0."+string(power-1,'0')+"1");
    auto box=q;
    for(auto& x:box)x+=I(-rho.u,rho.u);
    auto point=evaluate<4>(q,320,42);
    auto full=evaluate<4>(box,320,42);
    auto residual=System<I>(point,q,kind,level).value;
    auto a=System<I>(full,box,kind,level).rows;
    auto c=inverse(a);
    std::cout<<label<<" radius 10^-"<<power<<std::endl;
    for(int i=0;i<5;++i){
        I shift,defect;
        for(int j=0;j<5;++j){
            shift+=c[i][j]*residual[j];
            I e(i==j);
            for(int k=0;k<5;++k)e-=c[i][k]*a[k][j];
            defect+=magnitude(e);
        }
        I ratio=magnitude(shift)/rho+defect;
        std::cout<<"  row "<<i+1<<" "<<fmt(ratio,12)<<std::endl;
        check(ratio.u<I::scale,"contraction");
    }
    if(kind==Condition::lower || kind==Condition::right)box[3]=I(0);
    if(kind==Condition::upper)box[4]=I(10);
    if(kind==Condition::other)box[3]=level;
    Tests<I> t(full);
    check(t.J.u<0 && t.Bs.l>0 && t.speed.u<0 && t.multiplier.l>0 && t.multiplier.u<I::scale,"fold signs");
    if(kind==Condition::peak)check(t.curvature.u<0,"peak curvature");
    if(kind==Condition::upper || kind==Condition::right)check(t.slope.u<0,"descending endpoint");
    if(kind==Condition::lower || kind==Condition::other)check(t.slope.l>0,"ascending point");
    std::cout<<"  r "<<fmt(box[4],21)<<" s "<<fmt(box[3],21)
             <<"\n  gamma "<<fmt(box[4]/6400,24)<<" p "<<fmt(box[3]/640,24)
             <<"\n  period "<<fmt(box[2]*I(128),16)<<" multiplier "<<fmt(t.multiplier,12)
             <<"\n  slope "<<fmt(t.slope,12)<<" curvature "<<fmt(t.curvature,12)<<"\n";
    return box;
}
int main(int argc,char** argv){
    try{
        if(argc==2 && string(argv[1])=="power"){
            auto z=certify("power",read("power.txt",Condition::power),Condition::power);
            I k=I(10)*z[3]/z[4];
            check(k.l>4*I::scale && k.u<5*I::scale,"maximum power");
            std::cout<<"power "<<fmt(k,23)<<"\nPASS power anchor\n";
            return 0;
        }
        if(argc==2 && string(argv[1])=="right"){
            auto z=certify("right",read("right.txt",Condition::right),Condition::right);
            check(z[4].l>13*I::scale && z[4].u<14*I::scale,"right endpoint");
            std::cout<<"PASS right anchor\n";
            return 0;
        }
        check(argc==1,"arguments");
        auto a=certify("lower",read("../periodic-fold/seeds/fold.txt",Condition::lower),Condition::lower);
        auto b=certify("upper",read("../fold-threshold/incidence/fold.txt",Condition::upper),Condition::upper);
        auto c=certify("peak",read("peak.txt",Condition::peak),Condition::peak);
        auto d=certify("other",read("other.txt",Condition::other),Condition::other,b[3]);
        check(a[4].u<d[4].l && d[4].u<c[4].l && c[4].u<b[4].l && b[3].u<c[3].l,"order");
        std::cout<<"peak excess in p "<<fmt((c[3]-b[3])/640,24)<<"\nPASS four anchors\n";
    }catch(const std::exception& e){std::cerr<<e.what()<<std::endl;return 1;}
}
