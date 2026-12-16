// Interval inputs for the distribution of late starting phases. The output
// bounds F/(j d) and its derivative with respect to phase as a fraction of P.
// Every panel is closed. Both signs and the entire range of d are included.
#include "cover.hpp"
using namespace phase;
int main(int argc,char**argv){
    try{
        check(argc==2,"seed");
        Test q(argv[1]);q.run();
        for(int i=0;i<N;i++){
            const auto& row=q.t[i];
            I V=V0(row.region);
            I u=row.signedH*V/128;
            I du=row.scaledSlope*V*q.o.L/128;
            cout<<"arc "<<i<<" "<<fmt(u,14)<<" "<<fmt(du,14)<<endl;
        }
    }catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<endl;return 1;}
}
