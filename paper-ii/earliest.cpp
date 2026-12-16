// Local complement to horizon.cpp: settle the one possible earliest contact.
#include "critical.hpp"
namespace earliest {
using namespace phase;
using namespace first;
const I target=dec(".009950330853168082848215357544")+I(0,tiny(30).u);
const I maxd=tiny(decade);

B center(const Orbit&o){
    auto z=init<1>(o.s);
    for(int k=0;k<baseSteps;k++)z=step(z,c/128/baseSteps,32);
    return val(z);
}
B Hess(const Z<10>&z,const B&u){
    B b{};
    for(int i=0;i<3;i++){
        int k=4;
        for(int j=0;j<3;j++)for(int m=j;m<3;m++)
            b[i]+=z[i][k++]*u[j]*u[m]*I(j==m?1:2);
    }
    return b;
}
struct Vectors{
    using Row=V<mpz_class>;
    B p{},r{};
    vector<Row> rows;
    void put(const B&z,const A&j){
        A a;
        for(int i=0;i<3;i++)for(int k=0;k<3;k++)a[i][k]=midpoint(j[i][k]);
        B cost=mul(err(j,a),r);
        Row d{};
        for(int i=0;i<3;i++){
            p[i]=midpoint(z[i]);
            d[i]=(z[i].u-p[i].l)+cost[i].u+static_cast<unsigned long>(rows.size());
            r[i]=I(d[i],d[i]);
        }
        for(auto&g:rows){
            Row w{};
            for(int i=0;i<3;i++){
                for(int k=0;k<3;k++)w[i]+=a[i][k].l*g[k];
                w[i]>>=I::P;
                mpz_class x=abs(w[i]);r[i]+=I(x,x);
            }
            g=std::move(w);
        }
        for(int i=0;i<3;i++){Row g{};g[i]=d[i];rows.push_back(g);}
    }
    explicit Vectors(const B&b){put(b,eye());}
    B read()const{return p+box(r);}
};
struct Data{
    // Log output, elapsed and phase derivatives in original units and
    // derivative in the normalized gap v=d/10^-n.
    I y,yt,yp,ypt,ypp,yv;
    Data operator-(const Data&b)const{
        return {y-b.y,yt-b.yt,yp-b.yp,ypt-b.ypt,ypp-b.ypp,yv-b.yv};
    }
};
struct Initial{
    B z,u,w,q;
    Initial(const B&b,int sign,I rc,I dv){
        I ds=I(sign)*maxd/128,m=I(1)/128;
        z=b;z[1]+=ds*V0(b);
        I a=rc/128;
        auto ref=val(symtube(init<1>(b),a));
        auto f=rhs(ref),df=mul(linear(ref),f);
        I E=scalar_exp(ref[0]),D=D0(ref),V=V0(ref);
        I V1=I(64)*f[1]-E*f[0]/2,V2=I(64)*df[1]-E*(df[0]+f[0]*f[0])/2;
        I scale=ds*I(I::scale-dv.u,I::scale),h=scale*V,h1=scale*V1;
        B start=ref+h*e(1);
        B d{-h/D,h1+m*h,I(0)};
        B d1{-h1/D+h*(D-I(1))*f[2]/(D*D),scale*V2+m*h1,I(0)};
        auto x=init<10>(start);
        auto g=step(x,symtube(x,a),ball(a),14);
        auto j=jac(g);
        u=mul(j,d);w=mul(j,d1-mul(linear(start),d))+Hess(g,d);
        q=ds*V*column(j,1);
        z=z+ball(a)*u+I(-dv.u,0)*q;
    }
};
struct Flight{
    Vectors z,u,w,q;
    Flight(const Initial&v):z(v.z),u(v.u),w(v.w),q(v.q){}
    void advance(int n,int ord){
        I h=I(1)/32;
        auto j=init<10>(z.read());
        auto b=init<1>(z.p);
        for(int i=0;i<n;i++){
            auto a=tube(j,gammaj<10>(),h);
            b=step(b,init<1>(val(a)),h,ord+9);
            j=step(j,a,h,ord);
        }
        A a=jac(j);
        z.put(val(b),a);
        w.put(mul(a,w.p)+Hess(j,u.read()),a);u.put(mul(a,u.p),a);q.put(mul(a,q.p),a);
    }
    Data end(const I&time){
        auto j=step(init<10>(z.read()),time,19);
        auto x=val(j),f=rhs(x);
        auto a=jac(j);
        B d=mul(a,u.read()),v=mul(a,w.read())+Hess(j,u.read()),g=mul(a,q.read());
        auto D=linear(x);
        auto mix=mul(D,d+f);
        B acc=v+mul(D,d)+mix;
        return {x[2],f[2]/128,(d[2]+f[2])/128,mix[2]/16384,acc[2]/16384,g[2]};
    }
};
Data calculate(const B&z,I rc,I dt,I dv,int block,int ord){
    Flight a(Initial(z,-polarity,rc,dv)),p(Initial(z,polarity,rc,dv));
    for(int i=0;i<lastPanel;i+=block){
        int n=std::min(block,lastPanel-i);
        a.advance(n,ord);p.advance(n,ord);
    }
    I time=(t0-I(4*lastPanel)+ball(rc+dt))/128;
    check(time.l>0,"end offset");
    const int pieces=rc.u>tiny(4).u?32:1;
    auto slab=[&](int k){
        I x(time.l+(time.u-time.l)*k/pieces,time.l+(time.u-time.l)*(k+1)/pieces);
        return p.end(x)-a.end(x);
    };
    auto d=slab(0);
    for(int k=1;k<pieces;k++){
        auto r=slab(k);
        d={hull(d.y,r.y),hull(d.yt,r.yt),hull(d.yp,r.yp),hull(d.ypt,r.ypt),
          hull(d.ypp,r.ypp),hull(d.yv,r.yv)};
    }
    cout<<"phase radius "<<fmt(rc,9)<<" time radius "<<fmt(dt,9)<<" gap span "<<fmt(dv,9)<<" block "<<block<<" order "<<ord<<endl;
    cout<<"excess "<<fmt(d.y-target,25)<<" time slope "<<fmt(d.yt,18)<<" v slope "<<fmt(d.yv,12)<<endl;
    cout<<"phase slope "<<fmt(d.yp,22)<<" mixed "<<fmt(d.ypt,17)<<" curvature "<<fmt(d.ypp,18)<<endl;
    return d;
}
void run(const Orbit&o){
    check(scalar_exp(I(target.l,target.l)).u<dec("1.01").l&&scalar_exp(I(target.u,target.u)).l>dec("1.01").u,"log");
    first::check_interface();
    auto b=center(o);
    auto wide=calculate(b,radius,rt,rv,24,13);
    check(wide.y.l>0&&wide.yt.l>0&&wide.yv.l>0&&wide.ypp.u<0,"local signs");
    auto at=calculate(b,I(0),I(0),I(0),24,19);
    I h=maxup(mag(left),mag(right)),fp=mag(at.yp)+h*mag(wide.ypt);
    I width=fp/(-wide.ypp);
    check(width.u<radius.l,"stationary point");
    cout<<"residual "<<fmt(at.y-target,25)<<" phase displacement bound "<<fmt(width,21)<<endl;
    check((at.y+left*wide.yt+fp*fp/(-I(2)*wide.ypp)).u<target.l,"envelope lower time");
    check((at.y+right*wide.yt).l>target.u,"upper time");
    I theta=c+ball(width);
    I critical=t0+I(left.l,right.u);
    cout<<"PASS critical phase "<<fmt(theta,19)<<" fraction "<<fmt(theta/(o.L*I(128)),19)
        <<" critical time "<<fmt(critical,21)<<" curvature of first time "<<fmt(-wide.ypp/wide.yt,10)<<endl;
}
}
int main(int argc,char**argv){
    try{check(argc==2,"usage: earliest return.txt");earliest::run(phase::Orbit(argv[1]));}
    catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<std::endl;return 1;}
}
