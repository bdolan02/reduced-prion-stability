// Uniform validation on a closed rectangle, with r and H0 free.
#include "patch.hpp"
using namespace surface;

I boundary(const Poly& p,int side){
    // Evaluate a full v-face on 64 closed intervals in u.
    array<Z128,9> c{};
    for(int d=0;d<=8;++d)for(int j=0;j<=d;++j)
        c[d-j]+=side<0 && j%2 ? -p.c[Poly::n(d)+j] : p.c[Poly::n(d)+j];
    I result;
    for(int i=-32;i<32;++i){
        I t=I(I(i).l,I(i+1).u)/32,x;
        for(int k=8;k>=0;--k){
            mpz_class z=wide(c[k])<<(I::P-80);
            x=I(z,z)+t*x;
        }
        mpz_class e=wide(p.e)<<(I::P-80);
        x+=I(-e,e);
        result=i==-32?x:I(std::min(result.l,x.l),std::max(result.u,x.u));
    }
    return result;
}

void certify(const Patch& x,int ends,bool cap){
    const I rho=I::decimal(cap?"0.0000000004":"0.00000001");
    auto q=x.predictor<8>(),wideq=enlarge(q,rho);
    auto full=cap ? evaluate<4>(wideq,184,24) : evaluate<3>(wideq,180,23);
    I ratio=cap ? correction3(full,evaluate<0>(q,184,24),rho)
                : correction3(full,evaluate<0>(x.predictor<10>(),180,23),rho);
    check(2*ratio.u<I::scale,"correction "+fmt(ratio,7));
    I b=full.Bs.range(),D=full.F[3].range();
    check(q[0].range().u<0 && full.speed.range().u<0,"mark");
    check((full.F[3]-Poly(2)*q[0]).range().l>0,"multiplier -1");
    // On G=0 solve for (y0,L,s) at fixed r. These are Bs times
    // the H0 derivatives of y0 and -L, respectively.
    auto top=[&](int k){return State<Poly>{full.col[k][0],full.col[k][1],full.col[k][2]};};
    auto yH=-det(top(0),top(2),top(3)),minusLH=det(top(1),top(0),top(3));
    auto positive=[](const Poly& p){return p.range().l>0;};
    check(positive(Poly(4)*yH-full.Bs) && positive(Poly(5)*full.Bs-Poly(4)*yH),
          "mark derivative");
    check(positive(Poly(4)*minusLH-Poly(3)*full.Bs) && positive(Poly(3)*full.Bs-Poly(2)*minusLH),
          "period derivative");
    std::ostringstream line;
    line<<x.a<<" "<<x.b<<" "<<x.c<<" "<<x.e<<" ratio "<<fmt(ratio,7)
        <<" Bs "<<fmt(b,5)<<" D "<<fmt(D,5);
    if(cap || (D.l<=0 && D.u>=0)){
        // Every actual zero is in the smaller cube by the mean value bound.
        I j;
        if(cap)j=jac(matrix(full)).range();
        else {
            auto inner=evaluate<4>(enlarge(q,ratio*rho),180,23);
            j=jac(matrix(inner)).range();
        }
        check(j.u<0,"J "+fmt(j,6));
        line<<" J "<<fmt(j,5);
    }
    I limit=cap?I::decimal("4.52144"):I(0);
    for(int sign:{-1,1})if(ends & (sign<0?1:2)){
        I turn=boundary(full.F[3],sign),level=boundary(wideq[3],sign);
        check(sign<0?turn.u<0:turn.l>0,"edge orientation "+fmt(turn,6));
        check(level.u<limit.l,"edge height "+fmt(level,7));
        line<<(sign<0?" low ":" high ")<<fmt(turn,5)<<" "<<fmt(level,7);
    }
    std::cout<<line.str()<<" PASS"<<std::endl;
}

int main(int argc,char** argv){
    bool cap=argc==2 && string(argv[1])=="cap";
    if(argc!=1 && !cap)return 2;
    int n=0;
    try{
        while((std::cin>>std::ws).peek()!=EOF){
            Patch x;int ends=3;
            if(!cap)check(bool(std::cin>>ends) && ends>=0 && ends<=3,"bad edge flags");
            x.read(std::cin);
            try{certify(x,ends,cap);}
            catch(const std::exception& e){
                std::cerr<<"tile "<<x.a<<" "<<x.b<<" "<<x.c<<" "<<x.d<<" "<<x.e<<" "<<e.what()<<std::endl;
                return 1;
            }
            ++n;
        }
        check(n>0 && (!cap || n==1),"input");
    }catch(const std::exception& e){std::cerr<<e.what()<<std::endl;return 1;}
}
