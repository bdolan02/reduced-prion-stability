// First all-phase input to the one-turn guarantee. 'cover.hpp' is the
// section of ../phase.cpp preceding main, written by the supplemental replay.
#include "cover.hpp"
using namespace phase;
I absolute(const I&v){
    if(v.l>=0)return v;
    if(v.u<=0)return -v;
    return I(0,mag(v).u);
}
int main(int argc,char**argv){
    try{
        check(argc==2,"input");
        Test q(argv[1]);q.run();
        I upper=0,all,period=I(128)*q.o.L;
        const I scale=hull(dec(".590"),dec(".602"));
        for(int i=0;i<N;i++){
            auto&a=q.t[i];
            const I speed=V0(a.region)/128;
            I d=absolute(a.signedH)*speed/scale;
            upper=maxup(upper,d);
            int zone=(205<=i&&i<216)?1:((480<=i&&i<481)?2:0);
            I ratio,dist(2);
            for(int k=1;k<=2;k++)for(int j=-1;j<=1;j++){
                I e=rootTime(k)+ball(I(k==1?3015:178)*tiny(6))+I(j)*period;
                I p=hull(I(i)/N,I(i+1)/N);
                I r=absolute(p-e/period);
                dist=I(std::min(dist.l,r.l),std::min(dist.u,r.u));
                if(zone&&j==0&&zone==k)small(r,".04","near edge");
                if(zone&&(k!=zone||j!=0))check(r.l>dec(".1").u,"unique nearest edge");
            }
            if(zone){
                I r=zone==1?hull(dec(".35"),dec(".41")):hull(I(3),dec("3.3"));
                // Speed bound is needed all the way to the edge, on the whole zone.
                ratio=period*hull(I(7500),I(8900))*r/I(16384)/scale;
            }else{
                check(dist.l>0&&d.l>0,"signed margin");
                ratio=d/dist;
            }
            // The path from either signed root to a nearby launch is a
            // subset of the inclusive panel union. Use a bound for the
            // average signed derivative before taking the absolute value.
            for(int k=1;k<=2;k++){
                int source=k==1?210:480;
                if(std::abs(source-i)>72)continue;
                I zero=rootTime(k)+ball(I(k==1?3015:178)*tiny(6));
                const I where=I(N)*zero/period;
                check(where.l>I(source).u&&where.u<I(source+1).l,"edge panel");
                for(int b=1;b<=2;b++)for(int j=-1;j<=1;j++){
                    I e=rootTime(b)+ball(I(b==1?3015:178)*tiny(6))+I(j)*period;
                    I p=hull(I(i)/N,I(i+1)/N);
                    I r=absolute(p-e/period);
                    if(k==b&&!j)small(r,".15","edge range");
                    else check(r.l>dec(".15").u,"nearest edge");
                }
                I derivative;
                int first=std::min(source,i);
                for(int p=first;p<=std::max(source,i);p++){
                    auto& row=q.t[p];
                    I val=row.scaledSlope*V0(row.region);
                    derivative=p==first?val:hull(derivative,val);
                }
                ratio=intersect(ratio,period*absolute(derivative)/I(16384)/scale);
            }
            all=i?hull(all,ratio):ratio;
        }
        cout<<"upper initial horizontal /d "<<fmt(upper,9)<<" global factor vs d*r "<<fmt(all,9)<<endl;
        check(upper.u<I(192).l,"initial displacement");
    }catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<endl;return 1;}
}
