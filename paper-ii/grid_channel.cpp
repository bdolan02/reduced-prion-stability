// Fixed-time ranges of log W across the two saddle flights. Nominal offsets
// need not coincide. The proof charges every pair within 42 original units.
#include "phase.hpp"
#include "model3.hpp"
#include <vector>
namespace comparison{
using namespace phase;
using M=passage::M;using Jet=J<M,1>;using Flow=V<Jet>;
constexpr int dt=2,N=1700/dt+1,tiles=12,delay=42;
struct Profile{
    std::vector<I> track;
    Profile():track(N){}
    void tile(int j){
        const I radius=dec(".069")/tiles;
        M u(M::variable(0,radius)+M(I(2*j+1-tiles)*radius));
        M v=M::variable(1,dec(".0013"));
        M k(dec(".403"));
        Flow z{Jet(-1),Jet(M(dec("-4.304472026"))+u),Jet(M(dec("-8.944704379"))+k*u+v)};
        for(int i=0;i<N;i++){
            Z<1> b;
            for(int r=0;r<3;r++)b[r][0]=z[r][0].range();
            I h=I(dt)/128;
            auto reg=tube(b,gammaj<1>(),h);
            B a=val(reg);
            check(a[0].u<5*I::scale&&a[1].l>-100*I::scale,"positive V");
            I d=a[0]-a[2];
            track[i]=j?hull(track[i],d):d;
            auto rem=series(reg,gammaj<1>(),h,18,true);
            z=series(z,Jet(M(1)/640),M(h),17,false);
            for(int r=0;r<3;r++)z[r][0]+=M(rem[r][0]);
        }
    }
    void run(){
        for(int j=0;j<tiles;j++)tile(j);
        for(int margin:{0,8,12,16,20,22,32,delay}){
            I worst;int left=-1,right=-1,count=0;
            for(int i=0;i<N;i++)for(int j=i;j<N&&dt*(j-i-1)<=margin;j++){
                ++count;
                I value=mag(track[i]-track[j]);
                if(value.u>worst.u){worst=value;left=i;right=j;}
            }
            cout<<"margin "<<margin<<" panel pairs "<<count<<" offsets "<<left*dt<<" "<<right*dt
                <<" max log W "<<fmt(worst/640,12)<<" max excess "<<fmt(scalar_exp(worst/640)-I(1),11)<<endl;
            if(margin==delay)check(scalar_exp(worst/640).u<dec("1.01").l,"threshold");
        }
        check(tiles>0&&N*dt>1700,"cover");
        cout<<"PASS rectangle .069 by .0013, tiles "<<tiles<<" time panels "<<N<<" through "<<dt*N<<" offset "<<delay<<endl;
    }
};
}
int main(){
    try{comparison::Profile().run();}
    catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<std::endl;return 1;}
}
