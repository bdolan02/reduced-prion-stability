// Reconstruct each stationary candidate and its trajectory using fixed-point integers.
#include "rules.hpp"
#include <string>
using namespace rules;

struct Interval {
    Z a,b;
    Z mid() const {
        ensure(a<b&&(b-a)%2==0,"grid");
        return (a+b)/2;
    }
    Poly model(int i) const {
        Poly x=Poly::at(mid());
        x.c[i]=(b-a)/2;
        x.check();
        return x;
    }
};
using Cell=array<Interval,3>;
Cell half_cell(Cell a,int k,int side){
    ensure(k>=0&&k<3&&(side==0||side==1),"half");
    auto b=a[k];
    a[k]=side?Interval{b.mid(),b.b}:Interval{b.a,b.mid()};
    return a;
}
template<class T>T read_value(){
    T x;
    ensure(fread(&x,sizeof(x),1,stdin)==1,"truncated");
    return x;
}
Z hint(){return Z(read_value<int64_t>())*(one>>44);}
Poly duration(){
    ensure(read_value<uint8_t>()==0,"duration format");
    Poly a;
    for(int i:{0,1,2,10})a.c[i]=Z(read_value<int64_t>())*8192;
    ensure(a.norm()<=4*one,"duration");
    return a;
}
Poly inverse_positive(const Poly& a){
    ensure(a.lo()>0,"positive denominator");
    Z d=one;
    while(mul(a.c[0],d)<=one/2){
        d*=2;ensure(d<lim,"inverse scale");
    }
    return reciprocal(a.scaled(d)).scaled(d);
}
Poly log_ratio(const Poly& A,const Poly& B,Z proposal){
    ensure(proposal>=-20*one && proposal<0,"log center");
    Poly p=atom(proposal)*32768*B;
    Poly z=(A-p)*inverse_positive(p);
    Z d=z.norm();ensure(d<lower(45,100),"log variation");
    Poly y=Poly::at(proposal)+z*(Poly(1)-z*(Poly::at(one/2)-z/3));
    Z sq=up(d,d);
    y.grow(ceil_div(46*up(sq,sq),100));
    return y;
}
Poly energy(const Poly& x,const Poly& h){
    Poly t=Poly(1)-exponential(x);
    return (h*h).scaled(one/2)-t-x-(t*t).scaled(one/32768);
}
Z ratio_up(Z a,Z b){
    ensure(a>=0&&a<(Z(1)<<82)&&b>0&&b<lim,"ratio input");
    Z c=((a<<44)+b-1)/b;
    ensure(c>=0&&c<(lim>>28),"ratio output");
    return c*(one>>44);
}
bool enters(const State& s){
    Z j=(s.x-s.y).norm();
    if(j>6*one)return false;
    Poly X=s.H-exponential(s.x).scaled(m);
    Z u=min(one, floor_div(((Poly(1)+X.scaled(m))*257).lo(),513));
    if(u<5*one/8)return false;
    Poly K=exponential(s.y)*32768;
    Z Q=((K-X).scaled(m)*reciprocal(Poly(1)+K.scaled(m))).norm();
    if(Q>lower(19,100))return false;
    Z R=u-upper(501,1000),r=R-up(upper(501,1000),Q);
    if(r<=0)return false;
    Z th=ratio_up(up(upper(62,1000000),one-u),R)+upper(1,4000000);
    Z v=ratio_up(up(u,up(Q,Q)),2*mul(r,one-Q))+up(th,j)+upper(1,10000)
        +ratio_up(2*up(th,th),lower(61,1000000));
    Z bound=ratio_up(v,lower(155,100000))+up(upper(504,1000),up(j,j))
        +ratio_up(up(j,Q),4*r);
    return bound<lower(84,5);
}
Bounds limits(Z M,Z b,Z Y,const Poly& W){
    ensure(2*one<=M && M<=273*one/32,"upper peak");
    ensure(M==273*one/32 || energy(Poly::at(M),Poly(0)).lo()>W.hi(),"peak witness");
    constexpr int row[]={3,5,6,8,10,13,17,21,27,33,42,52,63,76,76};
    int i=0;
    while(M>2*one+i*one/2)++i;
    ensure(i<=14,"row");
    Bounds j{M,row[i]*one,b,Y};
    height(j,false,M,W);
    return j;
}
bool barrier(const State& s,const Bounds& j,const Poly& gamma){
    if(s.H.lo()>128*one||s.H.hi()<=-j.Lx||s.x.lo()>j.M||s.y.lo()>=ceiling)return true;
    if(reached(s,ceiling,j,gamma))return true;
    auto ok=[&](const Bounds& a){
        return speed(s,a,gamma)&&reached(s,a.Y,a,gamma);
    };
    if(ok(j))return true;
    for(Z t=one>>24;t<=one/64;t*=2){
        Bounds a=j;
        a.b+=t;
        if(ok(a))return true;
        a.Y+=2*t;
        if(ok(a))return true;
    }
    return false;
}
U steps=0,leaves=0,mass=0;
array<U,17> counts{};
int max_depth=0;
// Convert nonnegative billionths to an enclosure, including the discarded residue.
Poly units(int64_t n){
    ensure(n>=0 && n<=11000000000LL,"decimal");
    Poly x=Poly::at(Z(n)*one/1000000000);x.grow(1);
    return x;
}
Poly bend(const Poly& u){
    return ((u*u*19)/200)*inverse_positive(Poly(1)+(u*3)/10);
}
bool section(const State& s,int code,int side,const Poly& start,const Poly& W){
    Z d=(s.x+Poly(1)).norm();
    if(d>=lower(1,100)||s.H.lo()<=-7*one||s.H.hi()>=-upper(1,100)
       ||s.y.lo()<=upper(-117,10)||s.y.hi()>=lower(-74,10))return false;
    if(s.H.hi()>=-5*one/2&&s.y.lo()<=-37*one/4)return false;
    Poly H=s.H,y=s.y;
    H.grow(d);y.grow(d);
    if(code==12){
        Poly a=H+units(5929316478LL),b=y+units(10088796993LL)-(a*327)/250;
        return side<=0&&a.norm()<lower(24,100)&&b.norm()<lower(3,100);
    }
    Poly u=H+units(4304472026LL),v=y+units(8944704379LL)-(u*403)/1000;
    if(code==13)return !side&&W.hi()<=43*one/2&&u.norm()<lower(4,100)&&v.norm()<lower(4,1000);
    if(code==14&&side<=0&&u.lo()>-2*one&&u.hi()<-5*one/128){
        Poly z=v+bend(u);
        if(z.norm()>=one/16||z.norm()>=one/512+(-u.hi())/16)return false;
        if(!side)return true;
        Poly h0=start+Poly::at(13*one/8),h1=u+Poly::at(13*one/8);
        Poly a=h1-h0,b=h1+h0;
        return (a.hi()<0&&b.lo()>0)||(a.lo()>0&&b.hi()<0);
    }
    if(code==15&&side>=0&&u.lo()>5*one/128&&u.hi()<17*one/4){
        Poly z=v+bend(u);
        if(z.norm()>=5*one/64||z.norm()>=one/512+u.lo()/16)return false;
        return side?(u-start).lo()>0:W.hi()<=43*one/2;
    }
    return false;
}
int family=-1;
bool arc(const Cell& cell,int code,uint32_t n,const Poly& gamma){
    ensure(code>=12&&code<=16,"arc code");
    const int side=family<2?-1:1;
    Poly u=cell[0].model(1),z=cell[1].model(2);
    Poly width=family==0?Poly::at(one/16):(family==3?Poly::at(5*one/64)
             :Poly::at(one/512)+(u*side).scaled(one/16));
    State s{Poly(-1),u-units(4304472026LL),-units(8944704379LL)+(u*403)/1000-bend(u)+width*z};
    for(uint32_t i=0;i<n;i++)run(s,gamma,duration());
    steps+=n;
    if(code==16)return side==1&&energy(s.x,s.H-Poly::at(m)).lo()>43*one/2;
    return section(s,code,side,u,Poly(0));
}

bool witness(Cell cell,int code){
    Z M=hint(),v=hint(),b=hint(),Y=hint();
    uint32_t n=read_value<uint32_t>();
    ensure(n<=2000 && (code>=12 || (code>=6&&code<=10?n>0:n==0)),"length");
    Poly x=cell[0].model(1),h=cell[1].model(2),gamma=cell[2].model(10)/40000;
    ensure(gamma.lo()>upper(155,100000)&&gamma.hi()<lower(1575,1000000),"exponent");
    if(family>=0)return arc(cell,code,n,gamma);
    Poly W=energy(x,h);
    if(code==1)return W.hi()<=79*one/8;
    Poly E=exponential(x),t=Poly(1)-E,P=Poly(1)-E.scaled(m/128);
    Poly A=((P+h.scaled(m))*t*t+h*h).scaled(m);
    Poly B=t*(P+h.scaled(L/128))-(h*h).scaled(m/128);
    if(code==2&&(B.hi()<=0||(B*365-A).hi()<0))return true;
    Poly At=((t*t).scaled(m/128)+(P+h.scaled(m))*t*2).scaled(m);
    Poly Ah=((t*t).scaled(m)+h*2).scaled(m);
    Poly Bt=P+t.scaled(m/128)+h.scaled(L/128);
    Poly Bh=t.scaled(L/128)-h.scaled(2*m/128);
    Poly hd=t.scaled(L)-h.scaled(m),X=h+t.scaled(m),d=B+A.scaled(m);
    if(code==11){
        Poly z=A*B*d*(x+Poly::at(9*one/2))*gamma*128
               +(A*Bt-B*At)*E*(A-X*B)+(A*Bh-B*Ah)*hd*d;
        return z.lo()>0;
    }
    ensure(B.lo()>0&&A.lo()>0,"log domain");
    Poly y=log_ratio(A,B,v);
    if(code==2)return y.lo()>ceiling||y.hi()<-31*one/2;
    State s{x,h+Poly::at(m),y};
    if(code==3)return enters(s);
    if(code==4){
        Poly K=A*inverse_positive(B),td=E*(K-X)*reciprocal(Poly(1)+K.scaled(m));
        return (K*(B*force((x-y)*gamma)+Bt*td+Bh*hd)-At*td-Ah*hd).lo()>0;
    }
    auto j=limits(M,b,Y,W);
    for(uint32_t i=0;i<n;i++)run(s,gamma,duration());
    steps+=n;
    if(code==5||code==6||code==8)return barrier(s,j,gamma);
    if(code==7)return (energy(s.x,s.H-Poly::at(m))-W).lo()>0;
    if(code==9)return enters(s);
    if(code==10)return (s.y+W).hi()<-upper(1001,1000);
    if(code>=12&&code<=15)return section(s,code,0,Poly(0),W);
    return false;
}
void visit(Cell a,int depth){
    ensure(depth<=56,"depth");
    int k=read_value<uint8_t>();
    if(k>='0'&&k<='2'){
        for(int j:{0,1})visit(half_cell(a,k-'0',j),depth+1);
        return;
    }
    int code=k-'A'+1;
    ensure(code>=1&&code<=16,"code");
    try {
        ensure(witness(a,code),"witness");
    }catch(const exception& e){
        cerr<<"leaf "<<leaves<<" code "<<code<<" depth "<<depth<<'\n';throw;
    }
    max_depth=max(max_depth,depth);
    ensure(leaves<5000000,"leaf limit");
    ++leaves;++counts[code];
    mass+=U(1)<<(56-depth);
}
int main(int argc,char**argv){
    try {
        ensure(argc==3,"arguments");
        string r=argv[1],path=argv[2];
        family=r.size()==1&&r[0]>='0'&&r[0]<='3'?r[0]-'0':-1;
        ensure((family>=0||r=="N"||r=="P")&&path.size()<=56,"root");
        Cell a={Interval{-112*one,0},r=="N"?Interval{-77*one,0}:Interval{0,128*one},
                Interval{125*one/2-one/512,125*one/2+one/512}};
        if(family>=0){
            constexpr int edges[][2]={{-256,-124},{-124,-5},{5,156},{156,544}};
            a[0]=Interval{edges[family][0]*one/128,edges[family][1]*one/128};
            a[1]=Interval{-one,one};
        }
        for(char c:path){
            ensure(c>='a'&&c<='f',"prefix");
            a=half_cell(a,(c-'a')/2,(c-'a')%2);
        }
        visit(a,int(path.size()));
        ensure(mass==(U(1)<<(56-path.size())),"volume");
        ensure(getchar()==EOF&&!ferror(stdin),"trailing data");
        cout<<"PASS "<<r<<" "<<(path.empty()?"-":path)<<" leaves "<<leaves
            <<" steps "<<steps<<" depth "<<max_depth<<" codes";
        for(int k=1;k<=16;k++)cout<<" "<<counts[k];
        cout<<'\n';
        return 0;
    }catch(const exception& e){
        if(argc==3)cerr<<argv[1]<<" "<<argv[2]<<" ";
        cerr<<"REJECT "<<e.what()<<'\n';
        return 1;
    }
}
