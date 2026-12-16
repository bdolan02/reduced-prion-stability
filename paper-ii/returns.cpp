// Paper II. A second count on the product of the two cycles.
// Gabriel's equations, Taprooted's example, exact period boxes from Paper I.
// Original times t,u and shift w=u-t. Scaled velocities in f.
#include "phase.hpp"
#include <vector>
namespace back {
using namespace phase;
using std::vector;
constexpr int dt=4;
const I h=I(dt)/128;
const I b=dec(".0099503308531680828482153575442607416886796099400587978646095597668666642476389")+ball(tiny(57));
bool zero(const I&x){return x.l<=0&&x.u>=0;}
struct Panel{
    B node,en;
    I y,d;
    Panel(const B&b,const B&c):node(b),en(c),y(c[2]),d(c[0]-c[2]){}
};
struct Profile {
    Orbit orb;
    const char*name;
    vector<Panel> base;
    Profile(const char*label,const string&path):orb(path),name(label){
        Z<1> state=init<1>(orb.s);
        for(int t=0;I(t).l<(orb.L*I(128)).u;t+=dt){
            auto tbox=tube(state,gammaj<1>(),h);
            base.emplace_back(val(state),val(tbox));
            state=step(state,tbox,h,36);
        }
        cout<<name<<" tiles "<<base.size()<<" period "<<fmt(orb.L*I(128),42)<<endl;
    }
    const Panel& panel(int t)const{
        check(t>=0 && t%dt==0,"index");
        return base.at(t/dt);
    }
    B at(const I&t)const{
        check(t.l>=0,"positive time");
        mpz_class index=t.l/(I::scale*dt);
        check(index<base.size(),"time in cover");
        size_t k=index.get_ui();
        const Panel&v=base.at(k);
        I tau=(t-I(k*dt))/128;
        check(tau.l>=0&&tau.u<=h.l,"single panel");
        return val(step(init<1>(v.node),init<1>(v.en),tau,36));
    }
    B bound(const I&range)const{
        check(range.l>=0&&range.u<=I(base.size()*dt).l,"time range");
        mpz_class low=range.l/(I::scale*dt),high=range.u/(I::scale*dt);
        if(low==high)return at(range);
        B z=base.at(low.get_ui()).en;
        for(size_t j=low.get_ui()+1;j<=high.get_ui()&&j<base.size();j++){
            if(I(j*dt).l>=range.u)break;
            for(int i=0;i<3;i++)z[i]=hull(z[i],base[j].en[i]);
        }
        return z;
    }
};
struct Rect {
    I t,u;
    int n=0;
    void add(long i,long j){
        I x=hull(I(i),I(i+dt)),y=hull(I(j),I(j+dt));
        t=n?hull(t,x):x;u=n?hull(u,y):y;++n;
    }
    I shift()const{return u-t;}
    void print(string label,int digits)const{
        cout<<label<<" t "<<fmt(t,digits)<<" u "<<fmt(u,digits)<<" offset "<<fmt(shift(),digits)<<endl;
    }
};
void identify(const Profile&S,const Profile&A,Rect&fall,Rect&rise){
    const I a=I(128)*A.orb.L,p=I(128)*S.orb.L;
    inner(p,"1587","1588","S length");inner(a,"1839","1840","A length");
    check(S.orb.s[2].l>dec("-8.95").u,"S cut");
    for(const auto&v:A.base)check(v.y.u<dec("-9.0").l,"A upper");
    check(S.panel(964).node[2].u<dec("-16.60").l&&A.panel(132).node[2].l>dec("-9.20").u,"low witness");
    // 0<=t<=P. Both profiles start at their own x=-1, H<0 mark.
    for(int i=0;i<1588;i+=dt)
        check((S.panel(i).y-A.panel(i+100).y).l>b.u,"no hit w=100 at "+to_string(i));
    for(size_t i=0;i<S.base.size();i++)for(size_t j=0;j<A.base.size();j++){
        auto&s=S.base[i];auto&a0=A.base[j];
        if(!zero(s.y-a0.y+ball(b))||!zero(s.d-a0.d))continue;
        (i*dt<1000?fall:rise).add(i*dt,j*dt);
    }
    inner(fall.t,"392","444","fall t");inner(fall.u,"400","450","fall u");
    inner(rise.t,"1442","1480","rise t");inner(rise.u,"1750","1790","rise u");
    check(fall.n && rise.n,"empty cover");
    cout<<"PASS all level curves |c| <= log(1.01), candidates "<<fall.n<<" "<<rise.n<<endl;
    fall.print("fall",2);rise.print("rise",2);
}
Rect reduce(const Profile&S,const Profile&A,Rect z,const I&c,int n){
    for(int j=0;j<n;j++){
        const I p=midpoint(z.t),q=midpoint(z.u);
        B s=S.at(p),a=A.at(q);
        I y=s[2]-a[2],g=y-c,k=s[0]-a[0]-y;
        auto f=rhs(S.bound(z.t)),e=rhs(A.bound(z.u));
        const I l=f[2],m=-e[2],o=f[0]-f[2],r=e[2]-e[0],det=l*r-m*o;
        check(!zero(det)&&!zero(m),"singular interval Jacobian "+fmt(det,8));
        I t=p-I(128)*(r*g-m*k)/det;
        I u=q-I(128)*(l*k-o*g)/det;
        z.t=intersect(z.t,t);z.u=intersect(z.u,u);
        if(n==1)cout<<"Jacobian determinant "<<fmt(det,6)<<" minus A velocity "<<fmt(m,6)<<endl;
    }
    return z;
}
void test(const Profile&S,const Profile&A){
    check(scalar_exp(I(b.l,b.l)).u<dec("1.01").l&&scalar_exp(I(b.u,b.u)).l>dec("1.01").u,"log bounds");
    Rect f,r;identify(S,A,f,r);
    f=reduce(S,A,f,ball(b),1);r=reduce(S,A,r,ball(b),1);
    f.print("uniform falling",8);r.print("uniform rising",8);
    I sum;
    for(int k:{-1,0,1}){
        Rect l=reduce(S,A,f,k*b,10),u=reduce(S,A,r,k*b,10);
        cout<<"level "<<k<<endl;
        l.print("fall",27);u.print("rise",27);
        I len=I(1)+(l.shift()-u.shift())/(A.orb.L*I(128));
        cout<<"turn fraction "<<fmt(len,26)<<endl;
        if(k)sum+=len;
        inner(len,".83",".84","fraction");
    }
    cout<<"sum "<<fmt(sum,26)<<endl;
    cout<<"PASS product cover and diagonal folds"<<endl;
}
}
int main(int argc,char**argv){
    try{
        check(argc==3,"usage returns return.txt start.txt");
        const back::Profile s("S",argv[1]),a("A",argv[2]);
        back::test(s,a);
    }catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<std::endl;return 1;}
}
