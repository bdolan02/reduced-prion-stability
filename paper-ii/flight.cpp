// Bounds for the common visible interval after a marked saddle return.
#include "phase.hpp"
#include "model3.hpp"
namespace window {
using namespace phase;
using M=passage::M;
using Jet=J<M,3>;
using Flow=V<Jet>;
Z<3> ranges(const Flow&x){
    Z<3> b;
    for(int i=0;i<3;i++)for(int j=0;j<3;j++)b[i][j]=x[i][j].range();
    return b;
}
struct Study{
    I Tu,Tv,Yu,Yv,F,pulseU,pulseV,pulseF;
    int nc=0,ns=0,nf=0,np=0,nr=0;
    void tile(int j,int den){
        I ru=dec(".040")/den,rv=dec(".0012");
        M u=M(I(j)*ru)+M::variable(0,ru),v=M::variable(1,rv);
        M slope(dec(".403"));
        Flow z{Jet(-1),Jet(M(dec("-4.304472026"))+u),Jet(M(dec("-8.944704379"))+slope*u+v)};
        z[1][1]=M(1);z[2][1]=slope;z[2][2]=M(1);
        const I h=I(1)/64;
        const Jet g=Jet(M(1)/640);
        for(int i=0;i<1616;i+=2){
            auto a=tube(ranges(z),gammaj<3>(),h);
            if(i>=984){
                B f=rhs(val(a));
                if(i>=1420&&i<1476){
                    pulseU=np?hull(pulseU,a[2][1]):a[2][1];pulseV=np?hull(pulseV,a[2][2]):a[2][2];++np;
                }
                if(i>=1420&&i<1508){pulseF=nr?hull(pulseF,f[2]):f[2];++nr;}
                if(i<1584){
                    Yu=ns?hull(Yu,a[2][1]):a[2][1];Yv=ns?hull(Yv,a[2][2]):a[2][2];++ns;
                }
                F=nf?hull(F,f[2]):f[2];++nf;
                // The imported marked return lies in (12.34,12.46)*128.
                if(i>=1576&&i<1596){
                    check(f[0].u<0,"marked speed");
                    I x=-a[0][1]/f[0],y=-a[0][2]/f[0];
                    Tu=nc?hull(Tu,x):x;Tv=nc?hull(Tv,y):y;++nc;
                }
            }
            auto v=series(a,gammaj<3>(),h,18,true);
            z=series(z,g,M(h),17,false);
            for(int i=0;i<3;i++)for(int k=0;k<3;k++)z[i][k]+=M(v[i][k]);
        }
    }
    void run(int den){
        for(int j=1-den;j<den;j+=2)tile(j,den);
        cout<<"flight tiles "<<den<<" panels return "<<nc<<" signal "<<ns<<" time "<<nf<<endl;
        cout<<"Tu "<<fmt(Tu,10)<<" Tv "<<fmt(Tv,10)<<endl;
        cout<<"Yu "<<fmt(Yu,10)<<" Yv "<<fmt(Yv,10)<<" speed "<<fmt(F,10)<<endl;
        cout<<"pulse 1420-1476 Yu "<<fmt(pulseU,10)<<" Yv "<<fmt(pulseV,10)<<" speed through 1508 "<<fmt(pulseF,10)<<endl;
        check(np==den*28&&nr==den*44,"short window coverage");
        check(nc==den*10&&ns==den*300&&nf==den*316,"panel coverage");
        inner(Tu,"-1.33","-1.15","period sensitivity");inner(Tv,".44",".61","T_v");
        inner(Yu,"1.75","5","sensitivity");small(Yv,"3","Y_v");
        inner(F,"0","3","growth");
        inner(pulseU,"4.13","5","pulse");inner(pulseF,"2.54","3","pulse speed");
        cout<<"PASS 984 to 1584 with strictly rising log-signal through 1616"<<endl;
    }
};
}
int main(int argc,char**argv){
    try{
        check(argc==2||argc==3,"usage: flight return.txt [tile count]");
        int m=argc==3?std::stoi(argv[2]):8;
        check(m>0&&m<=64,"tiles");
        window::Study{}.run(m);
    }catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<std::endl;return 1;}
}
