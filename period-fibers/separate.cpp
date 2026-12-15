// Four fixed-parameter shooting cubes near closely spaced resonances.
#include "surface/patch.hpp"
using namespace surface;
void membership(const Input<I>& q,const Patch& x){
    const I u=(q[4]*I(20000)-I(x.a+x.b))/(x.b-x.a);
    const I v=(q[0]*I(100000000)-I(x.c)-u*I(x.d))/int(x.e);
    check(magnitude(u).u<I::scale&&magnitude(v).u<I::scale,"tile");
    for(int k=1;k<=3;k++){
        I value;
        for(int d=0;d<=8;d++)for(int j=0;j<=d;j++){
            I term=I(x.w[k-1][Poly::n(d)+j])/I(unit);
            for(int i=0;i<d-j;i++)term*=u;
            for(int i=0;i<j;i++)term*=v;
            value+=term;
        }
        check(magnitude(value-q[k]).u<I::decimal("0.00000001").l,"predictor band");
    }
}

using V3=State<I>;

V3 correction3(const Map<I>& full,const Map<I>& center){
    auto column=[&](int i){return V3{full.col[i][0],full.col[i][1],full.col[i][2]};};
    auto a=column(0),b=column(1),c=column(2);
    auto d=det(a,b,c);
    check(d.l>0||d.u<0,"singular");
    V3 z{center.F[0],center.F[1],center.F[2]};
    return {det(z,b,c)/d,det(a,z,c)/d,det(a,b,z)/d};
}
constexpr const char* seed[4][3]={
    {"-6.2135468155105962658272036553", "-9.7573571010635985653194549859", "14.9237450128403685266602447451"},
    {"-5.1761046822403976502077928788", "-8.9895644169176482866013412093", "13.5727896354067209435914737717"},
    {"-6.0171111317796378431139694246", "-9.2793502907121220161574471900", "14.7531847402645596744183090031"},
    {"-6.0140338813760869167506133420", "-9.2770535382219606073667362040", "14.7490530547711217296519874028"}
};
int main(){
    try{
        for(int k=0;k<4;k++){
            Input<I> q{};
            const char* r=k<2?"12.396550842":"13.63484168218";
            q[4]=I::decimal(r);
            for(int j=0;j<3;j++)q[j]=I::decimal(seed[k][j]);
            I rad=I::decimal("0.0000000000000001");
            auto z=q;
            for(int j=0;j<3;j++)z[j]+=I(-rad.u,rad.u);
            check(z[0].u<0&&z[2].l>0,"domain");
            int flag;
            check(bool(std::cin>>flag)&&flag>=0&&flag<=3,"tile");
            Patch x;
            x.read(std::cin);
            membership(z,x);
            auto center=evaluate<0>(q,303,34);
            auto full=evaluate<2>(z,303,34);
            auto delta=correction3(full,center);
            check(full.speed.u<0,"orientation");
            for(const auto& x:delta)check(magnitude(x).u<rad.l,"correction "+fmt(x,22));
            std::cout<<k<<" r "<<r<<" T "<<fmt(z[2]*I(128),14)<<" D "<<fmt(full.F[3],9)<<" PASS\n"<<std::flush;
        }
        std::string rest;
        check(!(std::cin>>rest)&&std::cin.eof(),"trailing data");
    }catch(const std::exception& err){std::cerr<<err.what()<<'\n';return 1;}
}
