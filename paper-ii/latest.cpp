// The two limits at the second interval. Tests fresh edge sign pairs
// before enclosing continuous observations from each corresponding start.
#define QUIET
#include "enclosure.hpp"
#include "claims.hpp"
#include <sstream>
namespace latest {
using namespace phase;
using tracking::State;
using tracking::Poly;
using tracking::point;
using tracking::TIME;
using tracking::AJ;
using tracking::BLOCK;
const I one(0,I::scale),target=dec(".009950330853168082848215357544")+I(0,tiny(30).u);
B launch(const Orbit&o,I theta){
    auto z=init<1>(o.s);
    for(int i=0;i<488;i++)z=step(z,theta/128/488,40);
    return val(z);
}
B flow(B z,I t){
    // t denotes a fixed positive scaled time above 37.
    State p(z);
    for(int i=0;i<37*BLOCK;i++){
        p.panel();if((i+1)%BLOCK==0)p.close_block();
    }
    auto a=init<1>(val(p.whole));
    inner(t-I(37),".8","1.1","end time");
    for(int i=0;i<40;i++)a=step(a,(t-I(37))/40,32);
    return val(a);
}
I verify(const Orbit&o,I theta,int sign,I d){
    B x=launch(o,theta);x[1]+=I(sign)*d*V0(x)/128;
    auto r=init<1>(flow(x,I(4)*o.L-theta/128));
    const I rad=dec(".00020");
    auto reg=symtube(r,rad);
    I speed=rhs(val(reg))[0],s=ball(rad);
    check(speed.u<0&&mag(r[0][0]+I(1)).u<(-speed*rad).l,"mark");
    for(int i=0;i<15;i++){
        I m=midpoint(s);
        s=intersect(s,m-(step(r,reg,m,14)[0][0]+I(1))/speed);
    }
    B p=val(step(r,reg,s,14));
    I y=p[2]-o.s[2];
    small(y,".00001","stable domain");small(p[1]-o.s[1],".00001","section");
    return p[1]-o.s[1]-qCap()*y-curvatureCap()*y*y/2;
}
B aligned(const B&z,int sign,I d,I rho){
    B a=z;a[1]+=I(sign)*d*V0(z)/128;
    B ref=val(symtube(init<1>(z),rho/128)),f=rhs(ref);
    I V=V0(ref),eps=I(sign)*d*V/128,V1=I(64)*f[1]-scalar_exp(ref[0])*f[0]/2;
    auto x=init<4>(ref+eps*e(1));
    auto J=jac(step(x,symtube(x,rho/128),ball(rho/128),9));
    B u=eps*mul(J,B{-I(1)/D0(ref),I(1)/128+V1/V,I(0)});
    a=a+ball(rho/128)*u;
    auto box=val(symtube(init<1>(a),rho/128));
    small(box[2]-z[2],".0001","early");
    return a;
}
I derivative(const Poly&p,const I&u){
    I a;
    for(int j=AJ;j>=1;j--)a=a*u+I(j)*p[j];
    return a/TIME;
}
void below(const Poly&p,I u,int depth=0){
    if(mag(point(p,u)).u<target.l)return;
    check(depth<24,"unresolved early signal");
    I m=midpoint(u);
    below(p,I(u.l,m.u),depth+1);below(p,I(m.l,u.u),depth+1);
}
I inspect(const Orbit&o,I theta,int sign,int n){
    I d=tiny(n),rho=d*tiny(6);
    small(theta-rootTime(2),".00020","phase near second root");
    I lo=verify(o,theta-rho,sign,d),hi=verify(o,theta+rho,sign,d);
    cout<<"edge "<<n<<" "<<sign<<" phase "<<fmt(theta+ball(rho),19)
        <<" margins / d^2 "<<fmt(-I(sign)*lo/(d*d),12)<<" "<<fmt(I(sign)*hi/(d*d),12)<<endl;
    check((I(sign)*lo).u<0&&(I(sign)*hi).l>0,"boundary");
    auto b=launch(o,theta);
    State a(aligned(b,-sign,d,rho)),p(aligned(b,sign,d,rho));
    int panel[4][2]={{44200,44196},{57044,57040},{71240,71240},{85452,85452}};
    int end=panel[n-6][sign>0];
    I earlier{};
    for(int t=0;t<=end;t+=TIME){
        auto r=p.panel(),q=a.panel();
        for(int i=0;i<=AJ;i++)r[i]-=q[i];
        if(t<end){
            below(r,one);
            if(t<end-400)earlier=maxup(earlier,mag(point(r,one)));
        }else{
            I slope=derivative(r,one);
            check(mag(point(r,I(0))).u<target.l&&point(r,I(1)).l>target.u&&slope.l>0,"terminal signs");
            I u=one;
            for(int j=0;j<8;j++){
                I m=midpoint(u);
                u=intersect(u,m-(point(r,m)-target)/(I(TIME)*derivative(r,u)));
            }
            I entry=I(t)+I(TIME)*u+ball(rho);
            cout<<"PASS first "<<n<<" "<<sign<<" "<<fmt(entry,11)<<" panel slope "<<fmt(slope,11)
                <<" older bound "<<fmt(earlier,10)<<" log radii "<<p.worst<<" "<<a.worst<<endl;
            return entry;
        }
        if((t+TIME)%(BLOCK*TIME)==0){p.close_block();a.close_block();}
    }
    throw runtime_error("no entry");
}
void run(const Orbit&o,const string&path,int selected){
    std::ifstream in(path);string line;
    check(scalar_exp(I(target.l,target.l)).u<dec("1.01").l&&scalar_exp(I(target.u,target.u)).l>dec("1.01").u,"threshold");
    check(bool(std::getline(in,line)),"missing header");
    for(int k=1;k<=2;k++)for(int n=6;n<=9;n++){
        check(bool(std::getline(in,line)),"line");
        std::istringstream row(line);string a,b,c,d;
        check(bool(std::getline(row,a,',')&&std::getline(row,b,',')&&std::getline(row,c,',')&&std::getline(row,d,',')),"csv");
        check(a==to_string(k)&&b==to_string(n),"index");
        if(k!=2||(selected&&n!=selected))continue;
        I lower=inspect(o,dec(d),-1,n);
        I upper=inspect(o,dec(c),1,n);
        check(lower.l>upper.u,"comparison");
        cout<<"PASS lower edge later "<<n<<" by "<<fmt(lower-upper,8)<<endl;
    }
}
}
int main(int argc,char**argv){
    try{
        check(argc==3||argc==4,"usage: latest return.txt edges.csv [decade]");
        int n=argc==4?std::stoi(argv[3]):0;
        check(n==0||(6<=n&&n<=9),"decade");
        latest::run(phase::Orbit(argv[1]),argv[2],n);
    }catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<std::endl;return 1;}
}
