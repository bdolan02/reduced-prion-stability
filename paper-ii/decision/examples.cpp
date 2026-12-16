// Examples of the multiplier rule, d=10^-6,...,10^-9.
// Mark zero is at theta=P in the original saddle reference clock.
// See UNIVERSAL.md and EXAMPLES.md for hypotheses and the graph bounds.
#include "../claims.hpp"
namespace {
using namespace phase;
const I Lambda=hull(dec("1.7039641251746908242"),dec("1.7039641251746908243"));
const I shear=dec(".403"),slope=qCap()/(I(1)-shear*qCap());
constexpr int points=128;
B arc(const B&state,const I&duration,int n){
    check(n>=1&&duration.l>=0,"time");
    auto a=init<1>(state);
    for(int i=0;i<n;i++)a=step(a,duration/n,27);
    return val(a);
}
// Interval Newton on the same descending projection as the phase proof.
B projection(const B&state){
    auto a=init<1>(state);
    I radius=dec(".00030");
    auto r=symtube(a,radius);
    I vel=rhs(val(r))[0],t=ball(radius);
    check(vel.u<0&&mag(state[0]+I(1)).u<(-vel*radius).l,"bracket");
    for(int i=0;i<14;i++){
        I p=midpoint(t);
        t=intersect(t,p-(step(a,r,p,15)[0][0]+I(1))/vel);
    }
    auto v=val(step(a,r,t,15));v[0]=I(-1);
    return v;
}
I absI(I d){
    check(d.u<0||d.l>0,"ambiguous side");
    return d.u<0?-d:d;
}
I graph(I v){
    small(v,".000499","graph v");
    I u=intersect(hull(dec("1.646"),dec("1.70"))*v,
                  slope*v+ball(I(7)*mag(v)*mag(v)));
    for(int i=0;i<4;i++){
        I y=v+shear*u;
        if(mag(y).u>tiny(5).l)break;
        u=intersect(u,slope*v+curvatureCap()*y*y/(I(2)*(I(1)-shear*qCap())));
    }
    return u;
}
string bounds(const I&x,int n){
    auto s=fmt(x,n);
    auto i=s.find(", ");
    check(i!=string::npos,"format");
    return s.substr(1,i-1)+","+s.substr(i+2,s.size()-i-3);
}
void example(const Orbit&o,string label,const I&theta,const B&state,int steps){
    I scale=V0(state)/128,period=I(128)*o.L;
    for(int n=6;n<=9;n++)for(int j:{1,-1}){
        B x=state;
        x[1]+=I(j)*scale*tiny(n);
        auto r=projection(arc(x,o.L-theta/128,steps));
        I u=r[1]-o.s[1],v=r[2]-o.s[2]-shear*u;
        I du=u-graph(v),d=absI(du);
        check(d.u<(I(192)*tiny(n)).l,"initial size");
        for(int m=1;m<=2;m++){
            I z=I(1000)*d/m;int k=0;
            while(z.u<dec("1.02").l&&k<110){z*=Lambda;++k;}
            check(k<110&&z.l>=dec("1.02").u&&z.u<dec("1.752").l,"index straddle "+label+" "+fmt(z,11));
            I b[5]={dec("1.02"),dec("1.13"),dec("1.31"),dec("1.41"),dec("1.752")};
            int l[4]={1335,1215,1165,1065},h[4]={2850,2790,2725,1495};
            int a=0,c=0;
            while(a<3&&z.l>=b[a+1].u)++a;
            while(c<3&&z.u>=b[c+1].l)++c;
            I t=I(k+1)*period-theta;
            I win=I((t+I(l[c])).l,(t+I(h[a])).u);
            cout<<label<<","<<n<<","<<j<<","<<(du.l>0?"e":"A")<<","<<m<<","<<bounds(theta,12)<<","
                <<bounds(d,25)<<","<<k<<","<<bounds(z,10)<<","<<a+1<<","<<c+1<<","<<bounds(win,6)<<"\n";
        }
    }
}
}
int main(int argc,char**argv){
    try{
        check(argc==2,"seed");
        Orbit o(argv[1]);
        cout<<"start,exponent,sign,label,m,phase_lo,phase_hi,D0_lo,D0_hi,index,z_lo,z_hi,row_lo,row_hi,time_lo,time_hi\n";
        for(int k=1;k<=2;k++){
            I t=rootTime(k);
            int n=k==1?160:360;
            example(o,"root"+to_string(k),t,arc(o.s,t/128,n),400-n);
            cout.flush();
        }
        B z=o.s;
        for(int k=0;k<points;k++){
            if(k)z=arc(z,o.L/points,3);
            example(o,to_string(k)+"/"+to_string(points),I(128*k)*o.L/points,z,(points-k)*3);
            if(k%8==0)cout.flush();
        }
    }catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<endl;return 1;}
}
