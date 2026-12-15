// Second derivatives of s at fixed (L,r) on a band of possible tangencies.
#include "surface/patch.hpp"
using namespace surface;
using Triple=State<Poly>;

Triple column(const Map<Poly>& m,int i){
    return {m.col[i][0],m.col[i][1],m.col[i][2]};
}
Poly jacobian(const Map<Poly>& m,int X,int j){
    auto a=column(m,0),b=column(m,1),x=column(m,X);
    Four<Four<Poly>> cols;
    const int order[]={0,1,3,j};
    for(int u=0;u<4;++u){
        int i=order[u];
        const auto& d=m.dd[i];
        cols[u]=m.col[i];
        cols[u][3]=det(d[0],b,x)+det(a,d[1],x)+det(a,b,d[X]);
    }
    return jac(cols);
}
void verify(const Patch& tile){
    auto q=enlarge(tile.predictor<8>(),I::decimal("0.00000001"));
    auto m=evaluate<4>(q,180,23);
    auto delta=[&](int j){return det(column(m,0),column(m,1),column(m,j));};
    auto C=delta(3),D=delta(2),K=delta(4);
    auto U=K*jacobian(m,3,4)-C*jacobian(m,4,4);
    auto V=C*jacobian(m,4,2)-K*jacobian(m,3,2);
    auto W=q[4]*V-D*C*C;
    std::cout<<tile.a<<" "<<tile.b<<" "<<tile.c<<" "<<tile.d<<" "<<tile.e
             <<" C "<<fmt(C.range(),8)<<" K "<<fmt(K.range(),8)
             <<" U "<<fmt(U.range(),8)<<" V "<<fmt(V.range(),8)
             <<" W "<<fmt(W.range(),8);
    check(C.range().u<0,"period coordinate");
    check(U.range().l>0,"curvature");
    check(V.range().l>0,"intercept variation");
    check(W.range().l>0,"power variation");
    std::cout<<" PASS"<<std::endl;
}
int main(){
    try{
        int flags;Patch tile;
        check(bool(std::cin>>flags)&&flags>=0&&flags<=3,"flags");
        tile.read(std::cin);
        std::string rest;
        check(!(std::cin>>rest)&&std::cin.eof(),"trailing input");
        verify(tile);
    }catch(const std::exception& e){
        std::cerr<<e.what()<<std::endl;return 1;
    }
}
