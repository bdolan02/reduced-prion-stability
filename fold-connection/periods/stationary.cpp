// Uniform derivative tests on two tiles and rigorous stationary point boxes.
// The point system uses s=0 exactly, in variables (H0,y0,L,r).
#include "../surface/patch.hpp"
#include "stationary.hpp"
using namespace surface;
using namespace periods;

void verify(bool shortest){
    int flags;
    check(bool(std::cin>>flags) && flags==(shortest?2:1),"tile flags");
    Patch patch;patch.read(std::cin);
    auto q=enlarge(patch.predictor<8>(),I::decimal("0.00000001"));
    auto m=evaluate<4>(q,180,23);
    auto D=m.F[3].range();
    Critical<Poly> turn(m);
    auto j=jac(turn.cols).range();
    check(shortest?(D.l>0 && j.u<0):(D.u<0 && j.l>0),"tile signs");
    std::cout<<(shortest?"Shortest":"Longest")<<" tile D "<<fmt(D,8)
             <<" J_T "<<fmt(j,8)<<std::endl;

    Input<I> center{};
    for(int k:{0,1,2,4}){
        string word;check(bool(std::cin>>word),"missing seed");
        center[k]=I::decimal(word);
    }
    auto cube=center;
    auto rho=I::decimal("0.0000000000000000000001");
    for(int k:{0,1,2,4})cube[k]+=I(-rho.u,rho.u);
    Critical<I> f(evaluate<4>(center,320,42));
    auto full=evaluate<4>(cube,320,42);
    Critical<I> g(full);
    auto J=jac(g.cols);
    check(shortest?(full.F[3].l>0 && J.u<0):(full.F[3].u<0 && J.l>0),"point signs");
    int row=0;
    for(auto& cofactor:minors(g.cols,f.value)){
        auto ratio=magnitude(cofactor/J)/rho;
        check(ratio.u<I::scale,"point correction "+fmt(ratio,12));
        std::cout<<"  row "<<++row<<" "<<fmt(ratio,12)<<std::endl;
    }
    std::cout<<"  gamma "<<fmt(cube[4]/6400,24)<<"\n  period "<<fmt(I(128)*cube[2],19)<<std::endl;
}

int main(){
    try{
        verify(true);
        verify(false);
        string rest;check(!(std::cin>>rest),"trailing data");
        std::cout<<"PASS two full tile signs and two stationary point enclosures"<<std::endl;
    }catch(const std::exception& err){
        std::cerr<<err.what()<<std::endl;return 1;
    }
}
