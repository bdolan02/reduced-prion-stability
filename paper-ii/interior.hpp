// Paired families inside the two narrow intervals. All times in physical units
// except h and the short projection to the attracting mark.
#pragma once
#include "claims.hpp"
#include "fine.hpp"
namespace interior {
using namespace phase;
using Y=V<J<P,1>>;
using Row=V<mpz_class>;
constexpr int TIME=4,BLOCK=12;
const I h=I(TIME)/128;
const I pos(0,I::scale);
const I cutoff=dec(".00995033085316808"),hit=dec(".00995033085316809");
const I aH=dec("-5.929316478"),ay=dec("-10.088796993"),ak=dec("1.308");

P var(const I&x){P p(x);std::swap(p.c[0],p.c[1]);return p;}
I eval(const P&p,const I&x){
    check(mag(x).u<=I::scale,"parameter");
    I r;for(int i=P::K;i>=0;i--)r=r*x+units(p.c[i]);
    return r+ball(units(p.e));
}
void divide(P&p,int m){
    check(m>=2&&m<=8,"scale change");
    int f=1;
    for(int j=1;j<=P::K;j++){
        f*=m;
        if(p.c[j]%f)++p.e;
        p.c[j]/=f;
    }
    p.guard();
}
Y advance(const Y&z,const Z<1>&reg,const P&duration,int order){
    auto r=series(z,J<P,1>(P(1)/640),duration,order-1,false);
    auto last=series(reg,gammaj<1>(),duration.range(),order,true);
    for(int i=0;i<3;i++)r[i][0]+=P(last[i][0]);
    return r;
}
// theta = theta_k + (s + r u) scale, -1 <= u <= 1.
Y launch(const Orbit&o,int k,I s,I r,I d){
    I scale=I(k==1?3008:178)*d;
    I theta=(rootTime(k)+s*scale)/128;
    auto z=init<1>(o.s);int n=k==1?212:484;
    for(int i=0;i<n;i++)z=step(z,theta/n,36);
    Y a;
    for(int i=0;i<3;i++)a[i][0]=P(z[i][0]);
    P t=var(scale*r/128);
    return advance(a,symtube(bounds(a),t.range()),t,13);
}
Y kick(Y a,int sign,I d){
    P v=P(8192)+P(64)*a[1][0]-scalar_exp(a[0][0])/2;
    a[1][0]+=P(I(sign)*d)*v/128;
    return a;
}
struct Bundle{
    Y z;
    B rad{},lift{};
    Z<4> jet;
    vector<Row> rows;
    bool at_reset=false;
    explicit Bundle(Y data):z(data){
        jet=init<4>(val(bounds(z)));close();
    }
    B full()const{return val(bounds(z))+box(lift);}
    I evalAt(int i,const I&where)const{return eval(z[i][0],where)+ball(lift[i]);}
    void begin(){
        lift=rad;jet=init<4>(full());at_reset=true;
    }
    void close(){
        A a=jac(jet),c;
        for(int i=0;i<3;i++)for(int j=0;j<3;j++)c[i][j]=midpoint(a[i][j]);
        B cost=mul(err(a,c),rad); Row r{};
        for(int i=0;i<3;i++){
            auto &p=z[i][0];p.guard();
            r[i]=cost[i].u+units(p.e).u+static_cast<unsigned long>(rows.size());
            p.e=0;rad[i]=I(r[i],r[i]);
        }
        for(auto&g:rows){
            Row b{};
            for(int i=0;i<3;i++){
                for(int j=0;j<3;j++)b[i]+=c[i][j].l*g[j];
                b[i]>>=I::P;
                mpz_class u=abs(b[i]);rad[i]+=I(u,u);
            }
            g=std::move(b);
        }
        for(int i=0;i<3;i++){Row g{};g[i]=r[i];rows.push_back(g);}
        begin();
    }
    void shrink(int m){
        check(at_reset,"model restriction requires reset");
        // The full uniform error is kept after shrinking the parameter.
        for(auto &a:z)divide(a[0],m);
        begin();
    }
    B panel(){
        at_reset=false;
        auto reg=tube(jet,gammaj<4>(),h);
        B region=val(reg);
        check(region[1].l> -100*I::scale&&region[0].u<5*I::scale,"physical domain");
        z=advance(z,init<1>(region),P(h),28);
        jet=step(jet,reg,h,12);
        lift=mul(ab(jac(jet)),rad);
        B dep=full();
        for(int i=0;i<3;i++)jet[i][0]=intersect(jet[i][0],dep[i]);
        return region;
    }
};
I absI(const I&v){return v.l>=0?v:(v.u<=0?-v:ball(v));}
I acc(const B&z){auto f=rhs(z);return scalar_exp((z[0]-z[2])/640)*(f[0]-f[2])/5;}
struct Pair{
    Bundle plus,minus;
    Pair(const Y&upper,const Y&lower):plus(upper),minus(lower){}
    explicit Pair(const Y&z,I d):plus(kick(z,1,d)),minus(kick(z,-1,d)){}
    I diff(I q)const{
        return eval(plus.z[2][0]-minus.z[2][0],q)+ball(plus.lift[2]+minus.lift[2]);
    }
    I panel(){
        B a=plus.panel(),b=minus.panel();
        return h*h*mag(acc(a)-acc(b))/8;
    }
    void close(){plus.close();minus.close();}
    void shrink(int m){plus.shrink(m);minus.shrink(m);}
};
void thresholds(){
    check(scalar_exp(cutoff).u<dec("1.01").l&&scalar_exp(hit).l>dec("1.01").u,"thresholds");
}
}
