// Untrusted search. All arguments, times and outcomes are rechecked with integers.
#include "hints.hpp"
// The upper x bound can just straddle a change in the integer tube width.
// Propose two shorter legs near those changes. Keep their exact dyadic sum.
// Use the wider margin on both stationary domains. On the positive
// half try the direct transfer to the right strip even below q=60.
bool positive_half=false,wide_margin=false;
void suggest_time(const T& h,const Box& w){
    hints::record(h);
    if(h.norm()<=.025)return;
    for(double edge:{-166.,-94.,-50.,-27.,-15.,-7.}){
        double gap=w.x.hi()-edge;
        if(gap>0&&gap<(wide_margin?.125:.001)){
            auto second=hints::path.back();
            for(int j:{0,1,2,10}){
                second.a[j]/=2;
                hints::path.back().a[j]-=second.a[j];
            }
            hints::path.push_back(second);
            return;
        }
    }
}
#include "dynamic.hpp"
#include <iostream>
#include <array>
#include <vector>
using namespace std;
T recip(T u) {
    double d=1./u.c[0];
    ck(d>=1e-12 && d <= 1e12);
    return inv(u*d)*d;
}
T ratioLog(T A,T B){
    double v=log(A.c[0]/(32768*B.c[0]));
    ck(v>=-20&&v<0);hints::cutoff=v;
    T denom=ex0(v)*32768.*B,du=(A-denom)*recip(denom);
    double t=du.norm();
    ck(t<.45);
    T y=T(v)+du*(T(1)-du*(T(.5)-du.div(3)));
    y.inflate(.46*t*t*t*t);return y;
}
T energy(T x,T h) {
    T t=T(1)-ex(x);return h*h*.5-t-x-t*t*(.5*m*m);
}
bool trap(Box v){
    if(v.H.lo()<32.5)return false;
    double j=(v.x-v.y).norm(); if(j>=6)return false;
    T w=(T(1)+(v.H-ex(v.x)*m)*m)*257.;
    if(w.lo()<=.625*513)return false;
    T E=ex(v.x),K=ex(v.y)*32768.;
    T q=(K-v.H+E*m)*m*inv(T(1)+K*m);
    double t=q.norm(); if(t>.1899)return false;
    double u=min(1.,w.lo()/513),R=u-.501,r=R-.501*t;
    double th=.000062*(1-u)/R+.00000025;
    double V0=u*t*t/(2*r*(1-t))+th*j+.0001+2*th*th/.000061;
    return V0/.000825+.504*j*j+j*t/(4*r)<15.99;
}
double capM(double W) {
    double u=8.53125;
    for(int j=0;j<7;j++){
        double next=log(W+1+u+.5*m*m*pow(exp(u)-1,2))+.0001;
        if(next>u)break;
        if((energy(T(next),T(0))-T(W)).lo()<=0)break;
        u=next;
    }
    return max(2.,u);
}
// Stationary candidates, a common outer strip and moving local charts.
T border(T q){
    T t=q-T(41);
    return T(-2.68)-t*(T(.032)+t*.00046);
}
T ray(T H,T q){
    T t=(q-T(60))*(1./32),s=H+T(2);
    return T(-8.367)+s*(T(.186)+s*(T(-.0259)+s*.0038))
        +t*(T(.4676)+s*(T(-.0632)+s*.0086)+t*(T(-.04)+s*.0061+t*.0013));
}
constexpr double widthB=.0625;
bool project_mark(Box& w){
    double d=(w.x+T(1)).norm();
    if(d>.0099||w.H.lo()<=-7||w.H.hi()>=-.01||w.y.lo()<=-11.7||w.y.hi()>=-7.4)return false;
    if(w.H.hi()>=-2.1&&w.y.lo()<=-9.4)return false;
    w.H.inflate(d);w.y.inflate(2*d);
    return true;
}
bool outerInside(Box w){
    return (w.H-border(parameter)).lo()>.00002&&w.H.hi()<-.00002
        &&(w.y-ray(w.H,parameter)).norm()<widthB-.00002;
}
struct Window{
    T C,k,l,j;
    Window(T q){
        T t=(q-T(60))*(1./32);
        C=T(-9.519)+t*(T(1.026)+t*(T(.419)-t*.146));
        k=T(.695)+t*(T(.125)+t*(T(-.087)+t*.015));
        l=T(-5.028)+t*(T(-1.163)+t*(T(-.057)-t*.078));
        j=T(.734)+t*(T(-.588)+t*(T(-1.035)+t*.797));
    }
    T defect(T H){return (H-l)*(H-l)-j;}
    T curve(T H){return C+k*(H+T(5))-defect(H)*.2;}
};
#include <fstream>
bool stationary=false,bulk=false,seam=false;
int idx=-1;
int kind=-1;
double row[24],param[9];
void readrow(int i){
    idx=i;
    ifstream f("rows.txt"),g("strips.txt");
    for(int j=0;j<=idx;j++){
        for(double& x:row){if(!(f>>x))throw runtime_error("row");x*=1.e-9;}
        for(double& x:param){if(!(g>>x))throw runtime_error("param");x*=1.e-9;}
    }
}
struct Chart{
    T A,B0,kA,S,Y,k,gap,a,b,stop,span;
    double ha,va,hs,vs,r,w0,we,wm,ps;
    Chart()=default;
    Chart(T t,bool use_seam=seam,int end=idx){
        if(use_seam){
            T delta=end?T(13.634851848)-parameter*.16:parameter*.16-T(5.304101705);
            S=T(end?-6.015575206:-4.044335326);
            Y=T(end?-9.278201085:-9.499549895)+delta*(T(end?-.214:.158)-delta*.01);
            k=T(end?.74636518:.520121)+delta*(end?.123:-.053);
            gap=T(.1);a=T(end?.283:.143);b=T(.385);
            hs=.18;vs=end?.0025:.00075;r=.178;w0=.00044;ps=end?.042:.016;
            stop=border(parameter)+T(.05);
            return;
        }
        auto lin=[&](int j){return T(row[j])+t*row[j+1];};
        auto quad=[&](int j){return T(row[j])+t*lin(j+1);};
        A=quad(2);B0=quad(5);kA=lin(8);ha=row[10];va=row[11];
        S=quad(12);Y=quad(15);k=lin(18);hs=row[20];vs=row[21];
        gap=S-A;
        a=T(param[0])+t*param[1];b=T(param[2])+t*param[3];
        r=param[4];w0=param[5];we=param[6];wm=param[7];ps=param[8];
        span=gap+T(.33*ha-r);
        stop=border(parameter)+T(.05);
    }
    T bend(T u)const{return u*u*a*recip(T(1)+u*b);}
    T center(T u)const{return Y+k*u-bend(u);}
    T neg(T d)const{return T(w0)+d*(T(we-w0)+(T(1)-d)*wm);}
    T pos(T d)const{return T(w0)+d*ps;}
};
Chart p;
T u0,v0;
bool gain(T u,T v){
    T h=u+p.gap,h0=u0+p.gap;
    T z=v+p.bend(u),z0=v0+p.bend(u0);
    Window M(parameter);
    T H=p.S+u,y=p.Y+p.k*u+v;
    if(H.lo()<=-6.62499||H.hi()>=-3.25001||M.defect(H).norm()>.41999||(y-M.curve(H)).norm()>.07499)return false;
    // |z|+.12 max(-h,0) < |z0|+.12 max(-h0,0)
    for(double a:{-1.,1.})for(double b:{0.,-.12}){
        T L=z*a+h*b;
        if((L+z0).hi()<-.000001||(L-z0).hi()<-.000001
           ||(L+z0+h0*.12).hi()<-.000001||(L-z0+h0*.12).hi()<-.000001)continue;
        return false;
    }
    return true;
}
// Optional destination of a stationary maximum once its energy is capped.
// Check all overlapping right strips. The tail uses the high fold chart.
struct Table{
    double a[245][24],b[245][9];
    Table(){
        ifstream f("rows.txt"),g("strips.txt");
        for(int j=0;j<245;j++){
            for(double& x:a[j]){if(!(f>>x))throw runtime_error("row");x*=1.e-9;}
            for(double& x:b[j]){if(!(g>>x))throw runtime_error("param");x*=1.e-9;}
        }
    }
};
bool positive_mark(const Box& w){
    if((!positive_half&&parameter.lo()<60.001)||parameter.rad()>.85||
        (w.H-border(parameter)).hi()>.04999||w.H.hi()<-6.02)return false;
    static Table tr;
    auto match=[&](T t,int end=-1){
        Chart c(t,end>=0,end);
        T u=w.H-c.S;
        if(u.lo()<=c.r+.000001)return false;
        return (w.y-c.center(u)).norm()+.000002<c.pos(u-T(c.r)).lo();
    };
    if(parameter.hi()>=84.90624999){
        if(!match(T(0),1))return false;
    }
    if(parameter.lo()<=33.25000001){
        if(!match(T(0),0))return false;
    }
    for(int i=244;i>=0;i--){
        double a=tr.a[i][0],b=tr.a[i][1];
        if(b+1e-8<parameter.lo())break;
        if(a-1e-8>parameter.hi())continue;
        copy_n(tr.a[i],24,row);
        copy_n(tr.b[i],9,param);
        if(!match((parameter-T((a+b)*.5))*(2./(b-a))))return false;
    }
    return true;
}


int entrance(Box w,const T& W){
    double d=(w.x+T(1)).norm();
    if(d>.0099||w.H.lo()-d<=-6.6249||w.H.hi()+d>=-3.2501||w.y.lo()<=-11.7||w.y.hi()>=-7.4||W.hi()>=29.999)return 0;
    Window A(parameter);
    w.H.inflate(d);
    w.y.inflate(2*d);
    if(A.defect(w.H).norm()>.41999||(w.y-A.curve(w.H)).norm()>.07499)return 0;
    return 12;
}

int contact(Box w,const T& W,int dir,const T& initial){
    if(stationary){
        if(int code=entrance(w,W))return code;
        if(W.hi()>=29.999||!project_mark(w))return 0;
        if(outerInside(w))return 13;
        return positive_mark(w)?15:0;
    }
    if(!project_mark(w))return 0;
    if(bulk)return outerInside(w)&&(w.H-initial).lo()>.0001?13:0;
    if(dir>=0&&outerInside(w))return 13;
    if(seam){
        T u=w.H-p.S,v=w.y-p.Y-p.k*u;
        if(dir==0&&u.norm()<p.hs-.0000003&&(v+p.a*u*u-u*u*u*(idx?.111:.055)).norm()<p.vs-.0000003)return 18;
        if(dir>=0&&u.lo()>p.r+.0000003&&(w.H-p.stop).hi()<-.0000003){
            T z=v+p.bend(u);
            if(z.norm()+.0000004<p.pos(u-T(p.r)).lo()&&(!dir||(u-initial).lo()>.000002))return 15;
        }
        if(!dir&&gain(u,v))return 20;
        return 0;
    }
    T a=w.H-p.A,b=w.y-p.B0-p.kA*a;
    if(dir<=0&&a.norm()<p.ha-.0000003&&b.norm()<p.va-.0000003)return 17;
    T u=w.H-p.S,v=w.y-p.Y-p.k*u;
    if(dir==0&&u.norm()<p.hs-.0000003&&v.norm()<p.vs-.0000003)return 18;
    if(dir<=0&&u.hi()<-p.r-.0000003&&(u+p.span).lo()>-p.r+.0000003){
        T d=(-u-T(p.r))*recip(p.span);
        T z=v+p.bend(u);
        if(z.norm()+.0000004<p.neg(d).lo()){
            if(dir==0)return 14;
            T h0=initial+p.gap,h1=u+p.gap;
            if((h1-h0).hi()<-.000002&&(h1+h0).lo()>.000002)return 14;
            if((h1-h0).lo()>.000002&&(h1+h0).hi()<-.000002)return 14;
        }
    }
    if(dir>=0&&u.lo()>p.r+.0000003&&(w.H-p.stop).hi()<-.0000003){
        T z=v+p.bend(u);
        if(z.norm()+.0000004<p.pos(u-T(p.r)).lo()&&(!dir||(u-initial).lo()>.000002))return 15;
    }
    if(!dir&&gain(u,v))return 20;
    return 0;
}
int project(Box w,const T& W,int direction=0,T initial=T()){
    if(w.x.c[0]<-1.48||w.x.c[0]>-.52||w.H.c[0]>.25||
       w.H.c[0]<-6.7||w.y.c[0]<-11.8||w.y.c[0]>-7.2)return 0;
    auto start=hints::path.size();
    try{
        for(int i=0;i<5;i++){
            if(int t=contact(w,W,direction,initial))return t;
            T K=ex(w.y)*32768.;
            T f=(K-w.H+ex(w.x)*m)*inv(T(1)+K*m);
            T p=-(w.x+T(1))*recip(f);
            T dt;
            for(int j:{0,1,2,10})dt.c[j]=p.c[j];
            if(dt.norm()>.032)dt=dt*(.032/dt.norm());
            if(dt.norm()<1.e-10)break;
            step(w,.33,1,&dt);
        }
    }catch(Bad &){}
    hints::path.resize(start);
    return 0;
}
double elapsed=0;
long long attempts=0;
constexpr long long capSteps=1800000000;
int maximum_test(T x,T h,T q,int& axis){
    parameter=q;precise=(x.c[0]>=-29&&x.c[0]<=-18&&h.c[0]>-5&&(h.c[0]<-1||(h.c[0]<0&&x.rad()<.004&&h.rad()<.004)));
    T E=ex(x),t=T(1)-E,P=T(1)-E*(m*m);
    T W=energy(x,h);

    if(W.hi()<=9.875)return 1;
    T A=((P+h*m)*t*t+h*h)*m;
    T B=t*(P+h*(m*l))-h*h*(m*m);
    if(B.hi()<=0||(B*365-A).hi()<0)return 2;
    if(x.hi()<-11)axis=1;
    if(B.hi()<.1 && abs(B.c[2])<abs(B.c[1]))axis=0;
    T At=(t*t*(m*m)+(P+h*m)*t*2)*m,Ah=(t*t*m+h*2)*m;
    T Bt=P+t*(m*m)+h*(m*l),Bh=t*(m*l)-h*(2*m*m);
    T hd=t*l-h*m;
    T dd=B+A*m;
    T early=A*B*dd*(x+T(4.5))*exponent()*128+(A*Bt-B*At)*E*(A-(h+t*m)*B)+(A*Bh-B*Ah)*hd*dd;
    if(early.lo()>0)return 11;
    if(B.lo()<=0 || A.lo()<=0)return 0;
    T y=ratioLog(A,B); y.check();
    if(y.lo()>-4.5||y.hi()<-15.5)return 2;
    Box w{x,h+T(m),y};

    if(trap(w))return 3;
    double M=capM(W.hi());hints::maximum=M;
    Criteria c(M);
    if(int u=c.barrier(w))return 5;
    T K=A*recip(B),td=E*(K-h-t*m)*inv(T(1)+K*m);
    T v=K*(B*force(x-y)+Bt*td+Bh*hd)-At*td-Ah*hd;
    if(v.lo()>0)return 4;
    bool band=x.c[0]>-28&&x.c[0]<-15&&abs(h.c[0])<4;
    if(band||h.lo()>=13||(h.c[0]>0&&(x.c[0]<-3||(h.c[0]<16&&x.c[0]>-2))&&x.c[0]>-45)){
        Box z=w;
        try {
            reset_clock();
            for(int i=0;i<(band?520:140);i++){
                if(++attempts>capSteps) throw runtime_error("budget");
                step(z,.33,-1);
                if(z.H.lo()>128||z.x.lo()>M||z.y.lo()>-4.5)return 6;
                if((energy(z.x,z.H-T(m))-W).lo()>0)return 7;
                if(int u=project(z,W))return u;
                if(i%3==2 && trap(z))return 9;
                if(z.y.r>.14||z.x.r>.6||z.H.r>1.2)break;
            }
        }catch(Bad &){}
    }
    if(h.c[0]>0 && x.c[0]<-4 && x.c[0]>-24 && h.c[0]<=9
           && x.rad()<.008 && h.rad()<.008)precise=true;
    hints::path.clear();
    reset_clock();
    elapsed=0;
    for(int i=0;i<2000;i++){

        if(++attempts>capSteps) throw runtime_error("budget");
        elapsed+=step(w,.33);

        if(w.H.lo()>128||w.H.hi()<-76 || w.x.lo()>M || w.y.lo()>-4.5)return 6;
        if((w.y+W+T(1.001)).hi()<0)return 10;
        if((energy(w.x,w.H-T(m))-W).lo()>0)return 7;
        if(int u=project(w,W))return u;
        if(int u=c.barrier(w))return 8;
        if(i%4==1 && trap(w))return 9;
        if(elapsed>48 || w.y.r>.7 || w.x.r>max(.35,-w.x.c[0]*.2)||w.H.r>4.)return 0;
        if(i%2==0){
            auto score=[&](int j){return abs(w.x.c[j])+.25*abs(w.H.c[j])+abs(w.y.c[j]);};
            double a=score(1),b=score(2),c=score(10);
            if(a+b+c>.04) axis=(c>max(a,b)?2:(a>b?0:1));
        }
    }
    return 0;
}

int outer_test(T a,T z,T q,int& axis){
    T H=border(q)*a;
    T y=ray(H,q)+z*widthB;
    parameter=q;
    Box w{T(-1),H,y};
    precise=true;reset_clock();
    elapsed=0;
    for(int i=0;i<1400;i++){
        if(++attempts>capSteps) throw runtime_error("budget");
        elapsed-=step(w,.33,-1);
        if((energy(w.x,w.H-T(m))).lo()>30.001)return 16;
        if(elapsed>5.){
            if(int k=project(w,T(0),1,H))return k;
        }
        if(elapsed>34||w.y.r>.4||w.x.r>max(.45,-w.x.c[0]*.15)||w.H.r>3.)return 0;
        if(i%2==0){
            auto score=[&](int j){return abs(w.x.c[j])+.45*abs(w.H.c[j])+abs(w.y.c[j]);};
            double a=score(1),b=score(2),c=score(10);
            if(a+b+c>.03) axis=(c>max(a,b)?2:(a>b?0:1));
        }
    }
    return 0;
}
int evaluate(T a,T z,T t,int& axis){
    if(stationary)return maximum_test(a,z,t,axis);
    if(bulk)return outer_test(a,z,t,axis);
    parameter=T(.5*(row[0]+row[1]))+t*(.5*(row[1]-row[0]));
    p=Chart(t);
    int direction=kind==0?-1:kind==1?1:0;
    T u,y,H;
    if(direction<0){
        u=T(-p.r)-a*p.span;
        H=p.S+u;
        y=p.center(u)+p.neg(a)*z;
    }else if(direction>0){
        u=T(p.r)+a*(p.stop-p.S-T(p.r));
        H=p.S+u;
        y=p.center(u)+p.pos(u-T(p.r))*z;
    }else{
        Window M(parameter);
        H=M.l+(a-T(.5))*2.5;
        if(H.hi()<-6.6251||H.lo()>-3.2499||M.defect(H).lo()>.42001||M.defect(H).hi()<-.42001)return 19;
        u=H-p.S;
        y=M.curve(H)+z*.075;
    }
    u0=u;v0=y-p.Y-p.k*u;
    Box w{T(-1),H,y};
    precise=true;reset_clock();
    if(!direction||direction<0)if(int k=contact(w,T(0),direction,u))return k;
    elapsed=0;
    for(int i=0;i<1800;i++){
        if(++attempts>capSteps)throw runtime_error("budget");
        elapsed-=step(w,.33,-1);
        if((energy(w.x,w.H-T(m))).lo()>30.001)return 16;
        if(elapsed>5.){
            if(int k=project(w,T(0),direction,u))return k;
        }
        if(elapsed>(direction?20:34)||w.y.r>.3||w.x.r>max(.35,-w.x.c[0]*.15)||w.H.r>2.5)return 0;
        if(i%2==0){
            auto score=[&](int j){return abs(w.x.c[j])+.45*abs(w.H.c[j])+abs(w.y.c[j]);};
            double a=score(1),b=score(2),c=score(10);
            if(a+b+c>.0002) axis=(c>max(a,b)?2:(a>b?0:1));
        }
    }
    return 0;
}

using Cell=array<double,6>;
Cell halve(Cell b,int k,int side){
    if(k<0||k>=3||(side!=0&&side!=1))throw runtime_error("half");
    b[k+3]*=.5;
    b[k]+=side?b[k+3]:-b[k+3];
    return b;
}
void visit(Cell in,int depth,bool replay) {
    if(depth>56){for(double v:in)cerr<<v<<" ";cerr<<"\n";throw runtime_error("depth");}
    auto [a,b,g,dx,dh,dg]=in;
    int tok=replay?getchar():0;
    // One additional x bisection at the dyadic N cell whose coarse
    // G proposal failed integer verification. This only affects search.
    // On replay the checker always verifies both children independently.
    if(!replay&&stationary&&!positive_half&&depth==17
       &&in==Cell{-17.8125,-1.353515625,72.1953125,.3125,.150390625,13.0234375})
        tok='0';
    bool branch=tok>='0'&&tok<='2';
    int axis=(dx>=2*dh)?0:1,code=0;
    if(!branch){
        T x(a),h(b),q(g);
        x.c[1]=dx;h.c[2]=dh;q.c[10]=dg;
        if((dx<=2||a+dx< -10)&&dh<=4){
            hints::start();
            try{ code=evaluate(x,h,q,axis); }catch(Bad &) {code=0;}
        }
        if(replay && (!code||code+'A'-1!=tok))throw runtime_error("proposal");
        if(code){
            if(replay)hints::terminal(code);
            else hints::emit(uint8_t('A'+code-1));
            return;
        }
        if(bulk){
            if(dx>dh*.18)axis=0;
            if(dx<dh*.001)axis=1;
            if(dx<.0005*dg&&dh<.02*dg)axis=2;
        }else if(!stationary){
            if(dx>dh*.4)axis=0;
            if(dx<dh*.00001)axis=1;
            if(dx<.00001*dg&&dh<.005*dg)axis=2;
            if(kind==2){
                if(dx<.0006*dg&&dh<.02*dg)axis=2;
                if(dh<.003*dg)axis=2;
                if(dx<dh*.002)axis=1;
            }
        }else{
            if(dx>dh*512)axis=0;
            if(dh>dx*32)axis=1;
            if(dx<.02*dg&&dh<.008*dg)axis=2;
        }
    }else axis=tok-'0';
    hints::emit(uint8_t('0'+axis));
    for(int side:{0,1})visit(halve(in,axis,side),depth+1,replay);
}

int main(int argc,char**argv){
    try {
        if((argc!=2&&argc!=3)||fesetround(FE_TONEAREST))return 2;
        bool replay=argc==3;
        string root=argv[1],path=argc==3?argv[2]:"";
        if(root.empty()||root.size()>4||path.size()>56)return 2;
        positive_half=root=="P";
        stationary=root=="N"||positive_half;
        wide_margin=stationary;
        bulk=root=="B";
        seam=root=="L1"||root=="L2"||root=="U1"||root=="U2";
        Cell a{.5,0,0,.5,1,1};
        if(stationary||bulk){
            a[2]=(33.125+85.21875)/2;
            a[5]=(85.21875-33.125)/2;
            if(stationary){
                double w=root=="N"?-38.5:64.;
                a[0]=-80;a[3]=80;a[1]=w;a[4]=abs(w);
            }
        }else if(seam){
            idx=root[0]=='U';kind=root[1]-'0';
            row[0]=idx?84.90625:67897./2048;
            row[1]=idx?10907./128:33.25;
        }else{
            kind=root[0]-'0';
            if(kind<0||kind>2)return 2;
            int j=stoi(root.substr(1));
            if(j<0||j>=245||to_string(j)!=root.substr(1))return 2;
            readrow(j);
        }
        for(char c:path){
            if(c<'a'||c>'f')return 2;
            a=halve(a,(c-'a')/2,(c-'a')%2);
        }
        hints::stream=stdout;
        visit(a,int(path.size()),replay);
        if(replay&&(getchar()!=EOF||ferror(stdin)))return 2;
        if(fflush(stdout)||ferror(stdout))return 2;
    }catch(const exception& e){
        cerr<<"Proposal error "<<e.what()<<'\n';return 1;
    }
    return 0;
}
