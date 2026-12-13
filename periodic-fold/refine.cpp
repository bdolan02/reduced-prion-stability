// Numerical seed refinement only. No interval claims.
#include <gmpxx.h>
#include <iomanip>
mpf_class scalar_exp(mpf_class x){
    x/=32;
    mpf_class r=1;
    for(int i=64;i>0;i--)r=1+x*r/i;
    for(int i=0;i<5;i++)r*=r;
    return r;
}
#include "flow.hpp"
using S=mpf_class;
template<int D> void solve(array<S,4> q,int steps,int N,int its){
    int n=D==10?4:3;
    for(int it=0;it<its;it++){
        auto u=initial<S,D>(q);
        auto g=parameter<S,D>(q);
        S h=q[2]/steps;
        for(int i=0;i<steps;i++)u=series(u,g,h,N,false);
        auto res=shooting(u,q);
        auto A=res.jac;auto b=res.v;
        std::cerr<<it<<" residual";for(int j=0;j<n;j++) std::cerr<<" "<<b[j];
        std::cerr<<"\n";
        for(int j=0;j<n;j++){
            int k=j;
            for(int i=j+1;i<n;i++)if(abs(A[i][j])>abs(A[k][j]))k=i;
            std::swap(A[k],A[j]);std::swap(b[k],b[j]);
            S s=A[j][j];if(abs(s)<1e-30)throw runtime_error("singular");
            b[j]/=s;for(auto &v:A[j])v/=s;
            for(int i=0;i<n;i++)if(i!=j){
                s=A[i][j];b[i]-=s*b[j];
                for(int m=0;m<n;m++)A[i][m]-=s*A[j][m];
            }
        }
        for(int i=0;i<n;i++)q[i]-=b[i];
        std::cerr<<std::setprecision(14)<<q[0]<<" "<<q[1]<<" "<<q[2]<<" "<<q[3]<<" T "<<128*q[2]<<" tr "<<res.tr<<" det "<<res.det<<"\n";
    }
    for(auto& s:q)std::cout<<std::setprecision(58)<<std::fixed<<s<<'\n';
}
int main(int argc,char**argv){
    mpf_set_default_prec(256);
    if(argc!=9)return 2;
    array<S,4>q;for(int i=0;i<4;i++)q[i]=S(argv[i+1]);
    int d=atoi(argv[5]),steps=atoi(argv[6]),N=atoi(argv[7]),its=atoi(argv[8]);
    if(d==4)solve<10>(q,steps,N,its);else solve<3>(q,steps,N,its);
}
