// Optional numerical interpolation data. No estimates enter the verifier.
#define main rk_main
#include "trace.cpp"
#undef main
int main(){
    Vec q;int idx;double x;
    while(scanf("%lf%lf%lf%d%lf",&q[0],&q[1],&q[2],&idx,&x)==5){
        Vec normal{};normal.at(idx)=1;q.at(idx)=x;
        auto a=solve(q,normal,0.18/128,8e-13);
        printf("%.16g %.16g %.16g %.16g\n",q[0],q[1],a.T/128,q[2]);
    }
    return 0;
}
