// Six regular solutions at exactly specified periods, s=0.
// See verify.py for the mode-3 derivative convention.
#include "surface/patch.hpp"
using namespace surface;

using Triple=State<I>;
Triple top(const Map<I>& m,int i){
    return {m.col[i][0],m.col[i][1],m.col[i][2]};
}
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
I example(int index,const Patch& x,int tile){
    constexpr int periods[6]={1500,1500,1700,1700,1900,1900};
    constexpr bool saddle[6]={true,true,false,true,false,false};
    int period,id;
    check(bool(std::cin>>period>>id)&&period==periods[index]&&id==tile,"seed");
    Input<I> q{};
    for(int k:{0,1,4}){
        std::string s;check(bool(std::cin>>s),"coordinates");
        q[k]=I::decimal(s);
    }
    q[2]=I(period)/128;
    q[3]=I(0);
    const I radius=I::decimal("0.0000000000000000000001");
    auto box=q;
    for(int k:{0,1,4})box[k]+=I(-radius.u,radius.u);
    check(box[0].u<0&&box[4].l>0,"marked point");
    membership(box,x);
    auto center=evaluate<3>(q,340,40);
    auto full=evaluate<3>(box,340,40);
    auto a=top(full,0), b=top(full,1), e=top(full,3);
    auto K=det(a,b,e);
    check(K.l>0||K.u<0,"regular inverse");
    Triple z{center.F[0],center.F[1],center.F[2]};
    I ratio;
    for(const I& co:{det(z,b,e),det(a,z,e),det(a,b,z)}){
        auto y=magnitude(co/K)/radius;
        check(y.u<I::scale,"correction "+fmt(y,8));
        ratio.u=std::max(ratio.u,y.u);
    }
    auto D=full.F[3];
    check(saddle[index]?D.l>0:D.u<0,"stability");
    check(full.speed.u<0&&D.l>(I(2)*box[0]).u,"crossing");
    auto gamma=box[4]/6400;
    std::cout<<period<<" "<<tile<<" "<<(saddle[index]?"saddle":"attracting")
             <<" gamma "<<fmt(gamma,24)<<" D "<<fmt(D,7)<<" K "<<fmt(K,7)
             <<" ratio "<<fmt(ratio,9)<<" PASS"<<std::endl;
    return gamma;
}
int main(){
    try{
        I prev;
        for(int i=0;i<6;i++){
            int id,flags;
            check(bool(std::cin>>id>>flags)&&id>=1&&id<=693&&flags>=0&&flags<=3,"tile row");
            Patch x;x.read(std::cin);
            auto g=example(i,x,id);
            if(i%2==1)check(prev.u<g.l,"distinct gamma");
            prev=g;
        }
        std::string s;
        check(!(std::cin>>s)&&std::cin.eof(),"trailing data");
    }catch(const std::exception&err){
        std::cerr<<err.what()<<std::endl;return 1;
    }
}
