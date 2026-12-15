// Untrusted search. All arguments, times and outcomes are rechecked with integers.
#include "hints.hpp"
// The upper x bound can just straddle a change in the integer tube width.
// Propose two shorter legs near those changes. Keep their exact dyadic sum.
void suggest_time(const T& h,const Box& w){
    hints::record(h);
    if(h.norm()<=.025)return;
    for(double edge:{-166.,-94.,-50.,-27.,-15.,-7.}){
        double gap=w.x.hi()-edge;
        if(gap>0&&gap<.001){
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
    return V0/.00155+.504*j*j+j*t/(4*r)<16.79;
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
// Candidate contacts on the section. A and S are the two local certificates.
// direction=0 at a maximum, -1 on the exterior arc, +1 on the interior arc.
T shape(const T& u){return u*u*.095*recip(T(1)+u*.3);}
int contact(Box w,const T& W,int direction,const T& initial){
    double d=(w.x+T(1)).norm();
    if(d>.0099||w.H.lo()<=-7||w.H.hi()>=-.01||w.y.lo()<=-11.7||w.y.hi()>=-7.4)return 0;
    if(w.H.hi()>=-2.5&&w.y.lo()<=-9.25)return 0;
    T a=w.H+T(5.929316478),b=w.y+T(10.088796993)-a*1.308;
    if(direction<=0&&a.norm()+d<.2399&&b.norm()+2.31*d<.02998)return 12;
    T u=w.H+T(4.304472026),v=w.y+T(8.944704379)-u*.403;
    if(direction==0&&W.hi()<21.499&&u.norm()+d<.03999&&v.norm()+1.41*d<.00399)return 13;
    if(direction<0&&a.norm()+d>1.66)return 0;
    if(u.lo()<-2.001||u.hi()>4.251)return 0;
    if((direction<=0&&u.hi()+d<-.03907&&u.lo()-d>-1.99999)||
       (direction>=0&&W.hi()<21.499&&u.lo()-d>.03907&&u.hi()+d<4.24999)){
        u.inflate(d);v.inflate(1.41*d);
        T z=v+shape(u);
        if(u.hi()<0&&z.norm()<min(.062499,.0019531-u.hi()*.0625)){
            if(!direction)return 14;
            T h0=initial+T(1.625),h1=u+T(1.625);
            if((h1-h0).hi()<-.0021&&(h1+h0).lo()>.0021)return 14;
            if((h1-h0).lo()>.0021&&(h1+h0).hi()<-.0021)return 14;
        }
        if(u.lo()>0&&z.norm()<min(.078124,.0019531+u.lo()*.0625)){
            if(!direction||(u-initial).lo()>.0021)return 15;
        }
    }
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
constexpr long long capSteps=360000000;
int evaluate(T x,T h,T q,int& axis){
    parameter=q;precise=(x.c[0]>=-29&&x.c[0]<=-18&&h.c[0]>-5&&h.c[0]<-1);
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
    T K=A*recip(B),td=E*(K-h-t*m)*inv(T(1)+K*m);
    T v=K*(B*force(x-y)+Bt*td+Bh*hd)-At*td-Ah*hd;
    if(v.lo()>0)return 4;
    double M=capM(W.hi());hints::maximum=M;
    Criteria c(M);
    if(int u=c.barrier(w))return 5;
    bool band=x.c[0]>-28&&x.c[0]<-15&&abs(h.c[0])<4;
    if(band||h.lo()>=13||(h.c[0]>0&&(x.c[0]<-3||(h.c[0]<16&&x.c[0]>-2))&&x.c[0]>-45)){
        Box z=w;
        double dt=0;
        try {
            reset_clock();
            for(int i=0;i<(band?520:140) && dt<(band?11:3.5);i++){
                if(++attempts>capSteps) throw runtime_error("budget");
                dt+=step(z,.33,-1);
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

int progression(T u,T z,T q,int family,int& axis){
    int direction=family<2?-1:1;
    T width=family==0?T(.0625):(family==3?T(.078125):T(.001953125)+u*(direction*.0625));
    T H=u-T(4.304472026),y=T(-8.944704379)+u*.403-shape(u)+width*z;
    parameter=q;
    T W(0); // only used as a flag to allow the positive arc
    Box w{T(-1),H,y};
    if(direction<0){
        if(contact(w,W,direction,u)==12)return 12;
    }
    precise=true;
    elapsed=0;
    for(int i=0;i<1500;i++){
        if(++attempts>capSteps) throw runtime_error("budget");
        elapsed-=step(w,.33,-1);
        if(direction>0&&(energy(w.x,w.H-T(m))).lo()>21.501)return 16;
        if(elapsed>6.){
            if(int k=project(w,W,direction,u))return k;
        }
        if(elapsed>24||w.y.r>.3||w.x.r>max(.35,-w.x.c[0]*.15)||w.H.r>2.5)return 0;
        if(i%2==0){
            auto score=[&](int j){return abs(w.x.c[j])+.45*abs(w.H.c[j])+abs(w.y.c[j]);};
            double a=score(1),b=score(2),c=score(10);
            if(a+b+c>.03) axis=(c>max(a,b)?2:(a>b?0:1));
        }
    }
    return 0;
}
int familyNo=-1;

using Cell=array<double,6>;
Cell halve(Cell b,int k,int side){
    if(k<0||k>=3||(side!=0&&side!=1))throw runtime_error("half");
    b[k+3]*=.5;
    b[k]+=side?b[k+3]:-b[k+3];
    return b;
}
void visit(Cell in,int depth,bool replay) {
    if(depth>56)throw runtime_error("depth");
    auto [a,b,g,dx,dh,dg]=in;
    int tok=replay?getchar():0;
    bool branch=tok>='0'&&tok<='2';
    int axis=(dx>=2*dh)?0:1,code=0;
    if(!branch){
        T x(a),h(b),q(g);
        x.c[1]=dx;h.c[2]=dh;q.c[10]=dg;
        if((dx<=2||a+dx< -10)&&dh<=4){
            hints::start();
            try{ code=familyNo<0?evaluate(x,h,q,axis):progression(x,h,q,familyNo,axis); }catch(Bad &) {code=0;}
        }
        if(replay && (!code||code+'A'-1!=tok))throw runtime_error("proposal");
        if(code){
            if(replay)hints::terminal(code);
            else hints::emit(uint8_t('A'+code-1));
            return;
        }
        if(familyNo>=0){
            if(dx>dh*.5)axis=0;
            if(dx<dh*.001)axis=1;
            if(dx<.00001*dg&&dh<.0001*dg)axis=2;
        }else{
            if(dx>dh*512)axis=0;
            if(dh>dx*32)axis=1;
            if(dx<.02*dg&&dh<.002*dg)axis=2;
        }
    }else axis=tok-'0';
    hints::emit(uint8_t('0'+axis));
    for(int side:{0,1})visit(halve(in,axis,side),depth+1,replay);
}

int main(int argc,char**argv){
    try {
        if((argc!=2&&argc!=3)||fesetround(FE_TONEAREST))return 2;
        bool replay=argc==3;
        string root=argv[1],path=replay?argv[2]:"";
        familyNo=root.size()==1&&root[0]>='0'&&root[0]<='3'?root[0]-'0':-1;
        if((familyNo<0&&root!="N"&&root!="P")||path.size()>56)return 2;
        double w=root=="N"?-38.5:64.;
        Cell a{-56,w,62.5,56,abs(w),0x1p-9};
        if(familyNo>=0){
            constexpr double points[4][2]={{-2,-.96875},{-.96875,-.0390625},{.0390625,1.21875},{1.21875,4.25}};
            double x=points[familyNo][0],y=points[familyNo][1];
            a={(x+y)/2,0,62.5,(y-x)/2,1,0x1p-9};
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
