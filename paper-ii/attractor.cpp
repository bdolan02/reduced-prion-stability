// A flight. Fixed-time gradients, times to marked returns, and the
// variation in the rising speed along the slow direction of approach.
#include "phase.hpp"
#include "model3.hpp"
namespace attractor {
using namespace phase;
using M=passage::M;
using Jet=J<M,3>;
using Flow=V<Jet>;
Z<3> ranges(const Flow&x){
    Z<3> b;
    for(int i=0;i<3;i++)for(int j=0;j<3;j++)b[i][j]=x[i][j].range();
    return b;
}
struct Range{
    int n=0;I val;
    void push(I z){val=n?hull(z,val):z;++n;}
    void print(string s)const{cout<<s<<" "<<n<<" "<<fmt(val,11)<<endl;}
};
struct Study{
    Range Tu,Tv,Yu,Yv,F,peakU,away,mn,cubic,aligned;
    void tile(){
        M u=M::variable(0,dec(".0019")),v=M::variable(1,dec(".00004"));
        M slope(dec("1.308"));
        Flow z{Jet(-1),Jet(M(dec("-5.929316478"))+u),Jet(M(dec("-10.088796993"))+slope*u+v)};
        z[1][1]=M(1);z[2][1]=slope;z[2][2]=M(1);
        const Jet g=Jet(M(1)/640);
        auto neg=symtube(ranges(z),I(1)/128);
        F.push(rhs(val(neg))[2]);away.push(rhs(val(neg))[2]);
        for(int i=0;i<1844;){
            bool fine=i>=1660;
            int pieces=fine?8:1;
            I h=I(1)/(128*pieces);
            for(int j=0;j<pieces;j++){
                auto a=tube(ranges(z),gammaj<3>(),h);
                auto b=val(a);auto f=rhs(b);
                I dy=scalar_exp((b[0]-b[2])/640)/5;
                I ku=dy*(a[0][1]-a[2][1]),kv=dy*(a[0][2]-a[2][2]);
                I k=ku+ball(dec(".02")*kv);

                F.push(f[2]);Yu.push(a[2][1]);Yv.push(a[2][2]);
                if(i>=1700&&i<1740){
                    auto df=mul(linear(b),f);
                    I dd=dy*(f[0]-f[2]);
                    cubic.push(dy*(df[0]-df[2]+(f[0]-f[2])*(f[0]-f[2])/640));
                    aligned.push(k-dec("1.15")*dd);
                    mn.push(f[2]);
                }
                if(i>=1704&&i<1736){
                    peakU.push(a[2][1]);
                }else away.push(f[2]);
                if(i>=1838&&i<1842){
                    check(f[0].u<0,"return velocity");
                    Tu.push(-a[0][1]/f[0]);Tv.push(-a[0][2]/f[0]);
                }
                auto rem=series(a,gammaj<3>(),h,16,true);
                z=series(z,g,M(h),15,false);
                for(int l=0;l<3;l++)for(int k=0;k<3;k++)z[l][k]+=M(rem[l][k]);
            }
            ++i;
        }
    }
    void run(){
        tile();
        Tu.print("Tu");Tv.print("Tv");Yu.print("Yu");Yv.print("Yv");F.print("F");
        peakU.print("peakU");away.print("away");cubic.print("cubic");aligned.print("aligned");mn.print("wide F");
        check(Tu.n==32&&Tv.n==32&&Yu.n==3132&&Yv.n==3132&&F.n==3133&&peakU.n==256&&away.n==2877&&
              cubic.n==320&&aligned.n==320&&mn.n==320,"cover");
        inner(Tu.val,"-1.133","-1.126","duration u");small(Tv.val,".362","duration v");
        small(Yu.val,"4.234","output u");small(Yv.val,"2.31","output v");small(F.val,"3.15","velocity");
        inner(peakU.val,"4.16","4.234","peak sign");small(away.val,"3.123","off-peak");
        inner(cubic.val,"-5","-2","curvature of speed");
        inner(aligned.val,"-.20","-.08","speed at shifted time");
        inner(mn.val,"3.089","3.15","critical velocity");
        cout<<"PASS rising-speed comparison and complete outer flight"<<endl;
    }
};
}
int main(int argc,char**){
    try{check(argc==2,"usage: attractor return.txt");attractor::Study{}.run();}
    catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<std::endl;return 1;}
}
