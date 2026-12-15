// A level of the period is tangent to a level of the incidence exponent
// exactly where K vanishes. Differentiate K at fixed period to test the turn.
#include "surface/patch.hpp"
using namespace surface;
using Triple=State<Poly>;
using Matrix=Four<Four<Poly>>;

Triple column(const Map<Poly>& m,int i){
    return {m.col[i][0],m.col[i][1],m.col[i][2]};
}
Poly determinant(const Map<Poly>& m,int last){
    return det(column(m,0),column(m,1),column(m,last));
}
Poly jacobian(const Map<Poly>& m,int last){
    auto a=column(m,0), b=column(m,1), e=column(m,4);
    Matrix cols;
    const int order[4]={0,1,3,last}; // H0, y0, s, then r or L
    for(int i=0;i<4;i++){
        int j=order[i];
        cols[i]=m.col[j];
        const auto& d=m.dd[j];
        cols[i][3]=det(d[0],b,e)+det(a,d[1],e)+det(a,b,d[4]);
    }
    return jac(cols);
}
void verify(const Patch& x){
    auto q=enlarge(x.predictor<8>(),I::decimal("0.00000001"));
    // In mode 3 only, col[3] now contains G_r. See verify.py.
    auto first=evaluate<3>(q,180,23);
    auto K=determinant(first,3).range();
    std::cout<<x.a<<" "<<x.b<<" "<<x.c<<" "<<x.d<<" "<<x.e<<" K "<<fmt(K,8);
    if(K.l<=0&&K.u>=0){
        // Ordinary mode 4 with both parameters and the full second jet.
        auto second=evaluate<4>(q,180,23);
        auto S=determinant(second,3).range();
        auto K2=determinant(second,4).range();
        auto p=jacobian(second,4), h=jacobian(second,2);
        auto J=p.range(), A=h.range();
        auto low=(-h*Poly(2)-p).range(), high=(p*Poly(4)+h).range();
        check(S.u<0,"period coordinate "+fmt(S,8));
        check(K.l<=K2.u&&K2.l<=K.u,"incompatible first derivatives");
        std::cout<<" C "<<fmt(S,8)<<" J "<<fmt(J,8)<<" J_L "<<fmt(A,8)
                 <<" lower "<<fmt(low,8)<<" upper "<<fmt(high,8);
        check(J.l>0,"curvature "+fmt(J,8));
        check(A.u<0,"orientation "+fmt(A,8));
        check(low.l>0&&high.l>0,"slope "+fmt(low,8)+" "+fmt(high,8));
    }
    std::cout<<" PASS"<<std::endl;
}
int main(){
    try{
        int flags;Patch x;
        check(bool(std::cin>>flags)&&flags>=0&&flags<=3,"flags");
        x.read(std::cin);
        std::string rest;
        check(!(std::cin>>rest)&&std::cin.eof(),"trailing input");
        verify(x);
    }catch(const std::exception& err){
        std::cerr<<err.what()<<std::endl;return 1;
    }
}
