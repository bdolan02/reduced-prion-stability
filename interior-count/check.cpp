// Reconstruct each stationary candidate and its trajectory using fixed-point integers.
#include "rules.hpp"
#include <string>
#include <fstream>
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
    Z bound=ratio_up(v,lower(825,1000000))+up(upper(504,1000),up(j,j))
        +ratio_up(up(j,Q),4*r);
    return bound<16*one;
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
array<U,21> counts{};
int max_depth=0;
// Exact decimal parameters. Values are integers in billionths.
Poly dec(int64_t k){
    ensure(k>=-100000000000LL && k<=100000000000LL,"decimal range");
    Poly x=Poly::at((Z(k)*one)/1000000000);
    x.grow(1);
    return x;
}
Poly frac(int n,int d){return Poly(n)/d;}
struct Window{
    Poly C,k,l,j;
    explicit Window(const Poly& q){
        Poly t=(q-Poly(60))/32;
        C=frac(-9519,1000)+t*(frac(1026,1000)+t*(frac(419,1000)-t*146/1000));
        k=frac(695,1000)+t*(frac(125,1000)+t*(frac(-87,1000)+t*15/1000));
        l=frac(-5028,1000)+t*(frac(-1163,1000)+t*(frac(-57,1000)-t*78/1000));
        j=frac(734,1000)+t*(frac(-588,1000)+t*(frac(-1035,1000)+t*797/1000));
    }
    Poly defect(const Poly& H)const{return (H-l)*(H-l)-j;}
    Poly curve(const Poly& H)const{return C+k*(H+Poly(5))-defect(H)/5;}
    bool contains(const Poly& H,const Poly& y)const{
        return H.lo()>=-53*one/8&&H.hi()<=-13*one/4&&defect(H).norm()<=lower(42,100)
            &&(y-curve(H)).norm()<=lower(75,1000);
    }
};
Poly border(const Poly& q){
    Poly t=q-Poly(41);
    return frac(-268,100)-t*(frac(32,1000)+t*46/100000);
}
Poly ray(const Poly& H,const Poly& q){
    Poly t=(q-Poly(60))/32,s=H+Poly(2);
    return frac(-8367,1000)+s*(frac(186,1000)+s*(frac(-259,10000)+s*38/10000))
        +t*(frac(4676,10000)+s*(frac(-632,10000)+s*86/10000)
            +t*(frac(-4,100)+s*61/10000+t*13/10000));
}
bool outer(const Poly& H,const Poly& y,const Poly& q){
    return (H-border(q)).lo()>=0 && H.hi()<=0 && (y-ray(H,q)).norm()<=one/16;
}
void project(State& s){
    Z d=(s.x+Poly(1)).norm();
    ensure(d<lower(1,100)&&s.H.lo()>-7*one&&s.H.hi()<-upper(1,100)
        &&s.y.lo()>upper(-117,10)&&s.y.hi()<lower(-74,10),"projection box");
    ensure(s.H.hi()<lower(-21,10)||s.y.lo()>upper(-94,10),"projection speed");
    s.H.grow(d);s.y.grow(2*d);s.x=Poly(-1);
}
enum class Region{maximum,outer,central,low,high};
Region region;
int kind=-1;
array<Poly,24> row;
array<Poly,9> strip;
void load_row(int index){
    ensure(0<=index&&index<245,"row");
    ifstream f("rows.txt"),g("strips.txt");
    int64_t value;
    for(int j=0;j<=index;j++){
        for(Poly& x:row){ensure(bool(f>>value),"rows");x=dec(value);}
        for(Poly& x:strip){ensure(bool(g>>value),"strips");x=dec(value);}
    }
}
Poly compose(const Poly& t,const Poly& left,const Poly& right){
    return ((right+left)+t*(right-left))/2;
}
Poly parameter(const Poly& t){
    switch(region){
        case Region::central:return compose(t,row[0],row[1]);
        case Region::low:return compose(t,Poly::at(67897*one/2048),Poly::at(133*one/4));
        case Region::high:return compose(t,Poly::at(2717*one/32),Poly::at(10907*one/128));
        default:return t;
    }
}
struct Chart{
    Poly A,Y_A,k_A,hA,vA,S,Y,k,hS,vS,gap,a,b,r,w0,we,wm,ps,span,stop;
    Chart(const Poly& q,const Poly& t,Region source=region){
        stop=border(q)+frac(1,20);
        if(source==Region::central){
            auto lin=[&](int j){return row[j]+t*row[j+1];};
            auto quad=[&](int j){return row[j]+t*lin(j+1);};
            A=quad(2);Y_A=quad(5);k_A=lin(8);hA=row[10];vA=row[11];
            S=quad(12);Y=quad(15);k=lin(18);hS=row[20];vS=row[21];
            gap=S-A;
            a=strip[0]+t*strip[1];b=strip[2]+t*strip[3];
            r=strip[4];w0=strip[5];we=strip[6];wm=strip[7];ps=strip[8];
            span=gap+hA*33/100-r;
            return;
        }
        ensure(source==Region::low||source==Region::high,"seam");
        bool hi=source==Region::high;
        Poly delta=hi?dec(13634851848LL)-q*4/25:q*4/25-dec(5304101705LL);
        S=dec(hi?-6015575206LL:-4044335326LL);
        Y=dec(hi?-9278201085LL:-9499549895LL)+delta*(frac(hi?-214:158,1000)-delta/100);
        k=dec(hi?746365180:520121000)+delta*frac(hi?123:-53,1000);
        gap=frac(1,10);a=frac(hi?283:143,1000);b=frac(385,1000);
        hS=frac(18,100);vS=frac(hi?250:75,100000);r=frac(178,1000);
        w0=frac(44,100000);ps=frac(hi?42:16,1000);
    }
    Poly bend(const Poly& u)const{return u*u*a*inverse_positive(Poly(1)+u*b);}
    Poly center(const Poly& u)const{return Y+k*u-bend(u);}
    Poly neg(const Poly& d)const{return w0+d*(we-w0+(Poly(1)-d)*wm);}
    Poly pos(const Poly& d)const{return w0+d*ps;}
    bool local(const Poly& u,const Poly& v)const{
        if(u.norm()>=hS.lo())return false;
        if(region==Region::central)return v.norm()<vS.lo();
        Poly z=v+a*u*u-u*u*u*frac(region==Region::high?111:55,1000);
        return z.norm()<vS.lo();
    }
    // Strict decrease of |z| + (3/25) max(-h,0).
    bool decrease(const Poly& u,const Poly& v,const Poly& u0,const Poly& v0)const{
        Poly h=u+gap,h0=u0+gap;
        Poly z=v+bend(u),z0=v0+bend(u0);
        for(int i:{-1,1})for(int j:{0,-3}){
            Poly lhs=z*i+h*j/25;
            if((lhs+z0).hi()<0||(lhs-z0).hi()<0
               ||(lhs+z0+h0*3/25).hi()<0||(lhs-z0+h0*3/25).hi()<0)continue;
            return false;
        }
        return true;
    }
};
// The code O test from a maximum has no prescribed central row.
// Verify the positive strip for every applicable row, including both sides
// of any shared endpoint. The parameter stays fixed during each transfer.
struct StripData{
    array<array<Poly,24>,245> rows;
    array<array<Poly,9>,245> strips;
    StripData(){
        ifstream f("rows.txt"),g("strips.txt");
        int64_t n;
        for(auto& a:rows)for(auto& x:a){
            ensure(bool(f>>n),"all rows");x=dec(n);
        }
        for(auto& b:strips)for(auto& y:b){
            ensure(bool(g>>n),"all strips");y=dec(n);
        }
    }
};
bool positive(const State& s,const Poly& q){
    auto inside=[&](const Chart& p){
        Poly u=s.H-p.S;
        return (u-p.r).lo()>0&&(s.H-p.stop).hi()<0
            &&(s.y-p.center(u)).norm()<p.pos(u-p.r).lo();
    };
    bool tested=false;
    if(q.lo()<=133*one/4){
        if(!inside(Chart(q,Poly(0),Region::low)))return false;
        tested=true;
    }
    if(q.hi()>=2717*one/32){
        if(!inside(Chart(q,Poly(0),Region::high)))return false;
        tested=true;
    }
    static const StripData data;
    for(size_t i=0;i<data.rows.size();i++){
        const auto& a=data.rows[i];
        if(a[1].hi()<q.lo()||a[0].lo()>q.hi())continue;
        row=a;strip=data.strips[i];
        Poly t=(q*2-row[0]-row[1])*inverse_positive(row[1]-row[0]);
        if(!inside(Chart(q,t,Region::central)))return false;
        tested=true;
    }
    return tested;
}


bool arc(const Poly& a,const Poly& z,const Poly& t,int code,uint32_t n,
         const Poly& q,const Poly& gamma){
    if(region==Region::outer){
        Poly H0=border(q)*a;
        State s{Poly(-1),H0,ray(H0,q)+z/16};
        for(uint32_t i=0;i<n;i++)run(s,gamma,duration());
        steps+=n;
        if(code==16)return energy(s.x,s.H-Poly::at(m)).lo()>30*one;
        if(code!=13)return false;
        project(s);
        return outer(s.H,s.y,q)&&(s.H-H0).lo()>0;
    }
    Chart p(q,t);
    Window M(q);
    Poly H0,u0,y0;
    if(kind==0){
        ensure(region==Region::central,"negative side");
        u0=-p.r-a*p.span;H0=p.S+u0;y0=p.center(u0)+p.neg(a)*z;
    }else if(kind==1){
        u0=p.r+a*(p.stop-p.S-p.r);H0=p.S+u0;y0=p.center(u0)+p.pos(u0-p.r)*z;
    }else{
        ensure(kind==2,"window");
        H0=M.l+(a-Poly::at(one/2))*5/2;
        if(code==19){
            Poly D=M.defect(H0);
            return n==0&&(H0.hi()<-53*one/8||H0.lo()>-13*one/4
                ||D.lo()>upper(42,100)||D.hi()<lower(-42,100));
        }
        u0=H0-p.S;y0=M.curve(H0)+z*3/40;
    }
    Poly v0=y0-p.Y-p.k*u0;
    State s{Poly(-1),H0,y0};
    for(uint32_t i=0;i<n;i++)run(s,gamma,duration());
    steps+=n;
    if(code==16)return energy(s.x,s.H-Poly::at(m)).lo()>30*one;
    project(s);
    if(code==13)return kind!=0&&outer(s.H,s.y,q);
    if(code==17)return region==Region::central&&kind!=1&&(s.H-p.A).norm()<p.hA.lo()
        &&(s.y-p.Y_A-p.k_A*(s.H-p.A)).norm()<p.vA.lo();
    Poly u=s.H-p.S,v=s.y-p.Y-p.k*u;
    if(code==18)return kind==2&&p.local(u,v);
    if(code==20)return kind==2&&M.contains(s.H,s.y)&&p.decrease(u,v,u0,v0);
    if(code==14&&kind!=1&&region==Region::central&&(u+p.r).hi()<0&&(u+p.span+p.r).lo()>0){
        Poly d=(-u-p.r)*inverse_positive(p.span);
        if((v+p.bend(u)).norm()>=p.neg(d).lo())return false;
        if(kind==2)return true;
        Poly h0=u0+p.gap,h1=u+p.gap;
        Poly diff=h1-h0,sum=h1+h0;
        return (diff.hi()<0&&sum.lo()>0)||(diff.lo()>0&&sum.hi()<0);
    }
    if(code==15&&kind!=0&&(u-p.r).lo()>0&&(s.H-p.stop).hi()<0){
        if((v+p.bend(u)).norm()>=p.pos(u-p.r).lo())return false;
        return kind==2||(u-u0).lo()>0;
    }
    return false;
}


bool witness(Cell cell,int code){
    Z M=hint(),v=hint(),b=hint(),Y=hint();
    uint32_t n=read_value<uint32_t>();
    ensure(n<=2000 && (code>=12 || (code>=6&&code<=10?n>0:n==0)),"length");
    Poly x=cell[0].model(1),h=cell[1].model(2),t0=cell[2].model(10);
    Poly q=parameter(t0),gamma=q/40000;
    ensure(gamma.lo()>upper(825,1000000)&&gamma.hi()<lower(214,100000),"exponent");
    if(region!=Region::maximum)return arc(x,h,t0,code,n,q,gamma);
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
    if(code==12||code==13||code==15){
        project(s);
        if(W.hi()>30*one)return false;
        if(code==12)return Window(q).contains(s.H,s.y);
        if(code==13)return outer(s.H,s.y,q);
        return positive(s,q);
    }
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
    ensure(code>=1&&code<=20,"code");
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
        ensure(!r.empty()&&r.size()<=4&&path.size()<=56,"root");
        Interval Q{265*one/8,2727*one/32};
        Cell a={Interval{0,one},Interval{-one,one},Interval{-one,one}};
        if(r=="N"||r=="P"){
            region=Region::maximum;
            a={Interval{-160*one,0},r=="N"?Interval{-77*one,0}:Interval{0,128*one},Q};
        }else if(r=="B"){
            region=Region::outer;
            a[2]=Q;
        }else if(r=="L1"||r=="L2"||r=="U1"||r=="U2"){
            region=r[0]=='L'?Region::low:Region::high;
            kind=r[1]-'0';
        }else{
            region=Region::central;
            kind=r[0]-'0';
            ensure(kind>=0&&kind<=2&&r.size()>=2,"central domain");
            int j=stoi(r.substr(1));
            ensure(to_string(j)==r.substr(1),"row name");
            load_row(j);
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
        for(int k=1;k<=20;k++)cout<<" "<<counts[k];
        cout<<'\n';
        return 0;
    }catch(const exception& e){
        if(argc==3)cerr<<argv[1]<<" "<<argv[2]<<" ";
        cerr<<"REJECT "<<e.what()<<'\n';
        return 1;
    }
}
