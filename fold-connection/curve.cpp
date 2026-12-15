// One-dimensional continuation of R=(G,D)=0 with r free.
// Input is checked again with exact fractions by verify.py.
#include "enclose.hpp"
using namespace arc;
using Row=array<array<long,7>,4>;
static_assert(P::K==10);
constexpr long unit=100000000000000000L;
Input<P> predictor(int left,int right,const Row& row){
    Input<P> q;
    for(int i=0;i<5;++i){
        for(int k=0;k<=6;++k){
            I x=i==4 ? I(k==0?left+right:k==1?right-left:0)/20000 : I(row[i][k])/I(unit);
            P t(x);
            q[i].c[k]=t.c[0];
            q[i].e+=t.e;
        }
        q[i].guard();
    }
    return q;
}
void certify(int left,int right,const Row& row){
    bool extended=left>=100000;
    int panels=extended?192:184,order=extended?25:24;
    I rho=I::decimal(extended?"0.0000000004":"0.00000000008");
    auto q=predictor(left,right,row);
    auto center=evaluate<2>(q,panels,order);
    for(int i=0;i<4;++i)q[i]+=P(I(-rho.u,rho.u));
    auto full=evaluate<4>(q,panels,order);
    auto ratio=correction(full,center.F,rho);
    check(ratio.u<I::scale,"normalized correction "+fmt(ratio,7));
    Tests<P> t(full);
    auto test=[](I z,I l,I u,string name){
        check(z.l>l.u && z.u<u.l,name+" "+fmt(z,6));
    };
    test(t.speed,-10,-6,"crossing speed");
    test(t.multiplier,extended?I(1)/100:I(4)/100,I(1)/4,"other multiplier");
    test(t.J,-3,-1,"augmented determinant");
    test(t.Bs,I(3)/10,I(8)/10,"normal derivative");
    test(t.Hprime,-I(6)/10,-I(15)/100,"mark derivative");
    test(t.Lprime,I(27)/100,I(46)/100,"period derivative");
    if(right<=63000)test(t.slope,I(1),I(3)/2,"initial slope");
    if(left>=63000)check(t.curvature.u<0,"strict concavity");
    if(right<=99000)check(t.slope.l>0,"ascending part");
    if(!extended && left>=98000)test(t.curvature,-I(7)/10,-I(57)/100,"peak curvature");
    if(left>=99500)check(t.slope.u<0,"descending part");
    std::cout<<left<<" "<<right<<" ratio "<<fmt(ratio,7)
             <<" J "<<fmt(t.J,5)<<" Bs "<<fmt(t.Bs,5)
             <<" slope "<<fmt(t.slope,7)<<" curvature "<<fmt(t.curvature,6)
             <<" H' "<<fmt(t.Hprime,5)<<" L' "<<fmt(t.Lprime,5)
             <<" multiplier "<<fmt(t.multiplier,6)<<" PASS"<<std::endl;
}
int main(){
    try{
        int left,right,count=0;
        while(std::cin>>left>>right){
            check(left>=53000 && left<right && right<=137000,"segment");
            Row a;
            for(auto& z:a)for(long& v:z)check(bool(std::cin>>v),"incomplete segment");
            try{certify(left,right,a);}
            catch(const std::exception& e){throw runtime_error("segment "+std::to_string(left)+": "+e.what());}
            ++count;
        }
        check(count>0 && std::cin.eof(),"input");
    }catch(const std::exception& e){std::cerr<<e.what()<<std::endl;return 1;}
}
