// Four explicit wrong outcomes for the complete prefix one sample earlier.
// The decimal states below are the exact inputs, not estimates of exact S.
#include "../enclosure.hpp"
#include "match.hpp"
using namespace fit;

void witness(const Orbit&o,const Data&d,int j,int m,const B&z){
    const int stop=m==2?9152:10816;
    const I tol=dec(".009950330853167")/m;
    check(V0(z).l>0,"positive start");
    tracking::State a(z);
    constexpr int h=tracking::TIME,block=tracking::BLOCK*h;
    static_assert(64%h==0 && 6348%h==0);
    I maxgap=0;int where=-1,marks=0,count=0;
    for(int t=0;;t+=h){
        if(t%64==0){
            I gap=mag(a.whole[2][0]-d.y(j,t));
            if(gap.u>maxgap.u){where=t;maxgap=gap;}
            ++count;
        }
        if(t==6348){
            auto base=init<1>(val(a.whole));
            const I size=dec(".016");
            auto reg=symtube(base,size);
            I speed=rhs(val(reg))[0],dt=ball(size);
            check(speed.u<0&&mag(base[0][0]+I(1)).u<(-speed*size).l,"descending crossing");
            for(int k=0;k<12;k++){
                auto c=midpoint(dt);
                I r=step(base,reg,c,18)[0][0]+I(1);
                dt=intersect(dt,c-r/speed);
            }
            B b=val(step(base,reg,dt,18));b[0]=I(-1);
            check(b[1].u<0&&V0(b).l>0,"positive descending mark");
            I u=b[1]+dec("4.304472026"),v=b[2]+dec("8.944704379")-shear*u;
            small(u,".001","section H");small(v,".0005","section v");
            I y=b[2]-o.s[2],q=hull(dec(".989"),dec("1.009"));
            small(y,".0008","graph");
            I signedgap=I(-j)*(b[1]-o.s[1]-q*y);
            cout<<"alternative "<<j<<" factor 1/"<<m<<" mark "<<fmt(I(t)+I(128)*dt,7)
                <<" wrong sign margin "<<fmt(signedgap,15)<<endl;
            check(signedgap.l>0,"wrong attractor");
            ++marks;
        }
        if(t==stop)break;
        a.panel();if((t+h)%block==0)a.close_block();
    }
    check(marks==1&&count==1+stop/64&&maxgap.u<tol.l,"strict fit throughout prefix");
    cout<<"PASS lower "<<j<<" factor 1/"<<m<<" through "<<stop<<" samples "<<count
        <<" max upper at "<<where<<" remaining slack at least "<<fmt(tol-maxgap,14)<<endl;
}
int main(int argc,char**argv){
    check(argc==3,"seed, readings");
    Orbit o(argv[1]);Data d(argv[2]);
    witness(o,d,1,2,lens("-.970203041641441","-4.301038153719908","-8.944645639841634"));
    witness(o,d,-1,2,lens("-1.029702277377266","-4.307860220786528","-8.944793281887258"));
    witness(o,d,1,1,lens("-1.030007762825166","-4.302049344828909","-8.938946618597878"));
    witness(o,d,-1,1,lens("-.970064097879098","-4.306854978137419","-8.950488263427913"));
}
