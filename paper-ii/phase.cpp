#include "claims.hpp"
namespace phase {
constexpr int N=512,ord=44;
const I lim=dec(".000070");
struct Panel{
    B z,region,rad,excess,loss;
    A point,jump,delta,suffix;
    I signedH,scaledSlope;
};
struct Test{
    Orbit o;
    vector<Panel> t;
    I h;
    Test(const string&path):o(path),t(N+1),h(o.L/N){}
    void reference(){
        t[0].z=o.s;
        for(int i=0;i<N;i++){
            auto& a=t[i];
            const auto z=init<4>(a.z),reg=tube(z,gammaj<4>(),h);
            auto s=step(z,reg,h,ord);
            a.region=val(reg);a.point=jac(s);
            inner(a.region[0],"-24","3.5","x");inner(a.region[1],"-9","9","H");
            inner(a.region[2],"-18","-7","y");
            inner(V0(a.region),"7500","8900","launch scale");
            check((V0(a.region)*tiny(6)/128).u<lim.l,"shift");
            t[i+1].z=val(s);
            B p=a.region;p[1]+=ball(lim);
            a.jump=jac(step(init<4>(p),I(0,h.u),11));
        }
        t[N].suffix=eye();
        for(int i=N;i-->0;)t[i].suffix=mul(t[i+1].suffix,t[i].point);
        cout<<"Reference panels "<<N<<" order "<<ord<<" residual "<<show(t[N].z-o.s,26)<<endl;
        for(auto&z:t[N].z-o.s)check(z.l<=0&&z.u>=0,"reference replay");
    }
    void forward(){
        B maxr{};
        for(int k=0;k<=N;k++){
            B start{},extra{};
            A v=eye(); // nominal from node j+1 to node k
            for(int j=k;j-->0;){
                const auto& u=t[j];
                start=sup(start,ab(mul(v,column(u.jump,1))));
                extra=extra+mul(ab(v),u.excess);
                v=mul(v,u.point);
            }
            auto &a=t[k];a.rad=lim*start+extra;maxr=sup(maxr,a.rad);
            if(k<N){
                a.delta=err(jac(step(init<4>(a.z+box(a.rad)),h,11)),a.point);
                a.excess=mul(a.delta,a.rad);
            }
        }
        cout<<"Max node radii "<<show(maxr)<<" terminal "<<show(t[N].rad)<<endl;
    }
    B projection(const Linear&l){
        I dt;
        auto r=project(init<4>(o.s+box(t[N].rad)),dec(".00030"),&dt);
        B w=val(r),f=rhs(w);A j=jac(r);
        B drH=j[1]-(f[1]/f[0])*j[0],drY=j[2]-(f[2]/f[0])*j[0];
        I h=dot(ab(drH),t[N].rad);
        I y=dot(ab(drY),t[N].rad);
        I v=dot(ab(drY-dec(".403")*drH),t[N].rad);
        cout<<"Return offsets H, y, v "<<show({h,y,v})<<" time "<<fmt(dt,8)<<endl;
        small(h+tiny(9),".001","marked u");
        small(v+tiny(9),".0005","marked v");
        small(y,".0008","graph chart");
        I slope(dec(".989").l,dec("1.009").u);
        B n=drH-slope*drY;
        cout<<"Projected normal "<<show(n)<<endl;
        return ab(n-l.n);
    }
    void backward(const Linear&l,const B&r){
        t[N].loss=r;
        for(int i=N;i-->0;){
            auto& a=t[i];auto&b=t[i+1];
            B edge=mul(l.n,b.suffix);
            a.excess=mul(ab(edge)+b.loss,a.delta);
            A v=eye();B loss{};
            for(int j=i;j<N;j++){
                auto&u=t[j];
                loss=loss+mul(u.excess,ab(v));
                v=mul(u.point,v);
            }
            a.loss=loss+mul(r,ab(a.suffix));
            B q=mul(edge+box(b.loss),a.jump);
            a.signedH=q[1];
            auto f=rhs(a.region);
            I dv=I(64)*f[1]-scalar_exp(a.region[0])*f[0]/2;
            a.scaledSlope=-q[0]/D0(a.region)+(I(1)/128+dv/V0(a.region))*q[1];
        }
    }
    // Unit panel coordinate u=theta/h-j, theta in scaled time.
    std::pair<I,I> detail(const Linear&l,int j,const I&u,B*point=nullptr)const{
        check(u.l>=0&&u.u<=I::scale,"panel");
        B z=val(step(init<1>(t[j].z),u*h,ord));
        if(point)*point=z;
        A c=jac(step(init<4>(z),(I(1)-u)*h,ord));
        B v=mul(mul(l.n,t[j+1].suffix),c);
        return {v[1],h*(v[1]/128-v[0]/D0(z))};
    }
    void isolate(const Linear&l,int j)const{
        I u(0,I::scale);
        auto lo=detail(l,j,0).first,hi=detail(l,j,1).first;
        check((lo*hi).u<0,"bracket "+to_string(j));
        for(int k=0;k<9;k++){
            I m=midpoint(u);
            auto d=detail(l,j,u).second;
            u=intersect(u,m-detail(l,j,m).first/d);
            if(u.u-u.l<tiny(31).l)break;
        }
        B z;auto [a,p]=detail(l,j,u,&z);I t0=h*(I(j)+u);
        check(u.u-u.l<tiny(31).l&&a.l<=0&&a.u>=0,"root enclosure");
        subset(I(128)*t0,rootTime(j==210?1:2),"root linked");
        cout<<"root panel "<<j<<" time "<<fmt(I(128)*t0,33)<<" fraction "<<fmt(t0/o.L,33)
            <<" slope "<<fmt(p/h,17)<<" V/128 "<<fmt(V0(z)/128,17)<<" state "<<show(z,20)<<endl;
    }
    void report(const Linear&l){
        (void)l;int up=0,down=0,decreasing=0,increasing=0;I s1,s2;mpz_class minSlope=I::scale;
        cout<<"Auxiliary row errors at node zero (launch uses jump 0 and loss 1) "<<show(t[0].loss)<<endl;
        for(int j=0;j<N;j++){
            auto &a=t[j];
            if(j<205||j>=481){
                check(a.signedH.l>0,"plus "+to_string(j));++up;minSlope=std::min(minSlope,a.signedH.l);
            }else if(j>=216&&j<480){
                check(a.signedH.u<0,"minus "+to_string(j));++down;minSlope=std::min(minSlope,mpz_class(-a.signedH.u));
            }else if(j<216){
                inner(a.scaledSlope,"-.41","-.35","decreasing "+to_string(j));
                s1=decreasing++?hull(s1,a.scaledSlope):a.scaledSlope;
            }else{
                inner(a.scaledSlope,"3.0","3.3","increasing "+to_string(j));
                s2=increasing++?hull(s2,a.scaledSlope):a.scaledSlope;
            }
        }
        cout<<"PASS signs +"<<up<<" -"<<down<<" derivative -"<<decreasing<<" +"<<increasing
            <<" slope enclosures "<<fmt(s1,8)<<" "<<fmt(s2,8)<<endl;
        cout<<"outer derivative lower "<<fmt(I(minSlope,minSlope),11)<<endl;
        check(minSlope>dec(".0022").u,"outer margin");
        isolate(l,210);isolate(l,480);
        cout<<"PASS both time enclosures and section slope linked"<<endl;
    }
    void run(){
        reference();Linear l(o,t[0].suffix);l.print();subset(l.q,qCap(),"q linked");
        forward();B r=projection(l);backward(l,r);report(l);
    }
};
}
int main(int argc,char**argv){
    try{
        check(argc==2,"usage: phase return.txt");
        phase::Test(argv[1]).run();
    }catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<std::endl;return 1;}
}
