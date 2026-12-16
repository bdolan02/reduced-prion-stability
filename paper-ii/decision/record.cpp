// Synthetic records from the same exact saddle point as PHASE_PROOF.md.
// Every line refers to one instant in original time, not to an averaged output.
// Brandon R. Dolan / OpenAI Codex (GPT-6). Research for Paper II.
#include "../enclosure.hpp"
using namespace phase;
void emit(const Orbit& o, int sign, int stop){
    tracking::State s(o.s+(I(sign)*tiny(6)*V0(o.s)/128)*e(1));
    constexpr int step=tracking::TIME,block=step*tracking::BLOCK;
    static_assert(64%step==0);
    check(stop%64==0 && (sign==-1||sign==0||sign==1),"record parameters");
    for(int t=0;;t+=step){
        if(t%64==0)cout<<sign<<" "<<t<<" "<<fmt(s.whole[2][0],14)<<"\n";
        if(t==stop)break;
        s.panel();
        if((t+step)%block==0)s.close_block();
    }
}
int main(int argc,char**argv){
    check(argc==2,"return seed");
    Orbit o(argv[1]);
    emit(o,0,16384);
    emit(o,1,36992);
    emit(o,-1,36992);
}
