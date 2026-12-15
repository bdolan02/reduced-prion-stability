// The integer checker independently recomputes every exclusion.
#include "hints.hpp"
#include "proposal-bounds.hpp"
#include <iostream>
#include <array>
#include <string>
using namespace std;
double positive,peak_cap,maximum_lag,fraction,level;
void output(int code){
    hints::terminal(code,{positive,peak_cap,maximum_lag,fraction,level});
}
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
    double j=(v.x-v.y).norm(); if(j>=row.j)return false;
    T w=(T(1)+(v.H-ex(v.x)*m)*m)*257.;
    if(w.lo()<=row.w*513)return false;
    T E=ex(v.x),K=ex(v.y)*32768.;
    T q=(K-v.H+E*m)*m*inv(T(1)+K*m);
    double t=q.norm(); if(t>row.q)return false;
    double u=min(1.,w.lo()/513),R=u-.501,r=R-.501*t;
    double th=.000062*(1-u)/R+.00000025;
    double V0=u*t*t*(1/R+2/((1+t)*r))/6+th*j+.0001+2*th*th/.000061;
    return V0/row.g+row.o*.5*j*j+j*t*(1/R+1/r)/8<row.lvl-.01;
}
double capM(double W) {
    double u=8.53125;
    for(int j=0;j<7;j++){
        double next=log(W+1+u)+.0001;
        if(next>u)break;
        if((ex0(next)-T(1+next)-T(W)).lo()<=0)break;
        u=next;
    }
    return max(2.,u);
}
double elapsed=0;
long long attempts=0;
constexpr long long capSteps=600000000;
int evaluate(T x,T h,T q,int& axis){
    parameter=q;precise=false;
    positive=peak_cap=maximum_lag=fraction=level=0;
    T E=ex(x),t=T(1)-E,P=T(1)-E*(m*m);
    T W=energy(x,h);
    if(W.hi()<=9.875)return 1;
    double uy=sqrt(2*W.hi())+m+.0001;
    double lag=log1p(uy*m)/exponent().lo()+.0001;
    double peak=log(uy/32768)+lag+.0001;
    positive=uy;peak_cap=peak;maximum_lag=lag;
    if(uy<127 && 128*l*(1-exp(peak))>uy+.0001)return 1;
    T A=((P+h*m)*t*t+h*h)*m;
    T B=t*(P+h*(m*l))-h*h*(m*m);
    if(B.hi()<=0||(B*130-A).hi()<0)return 2;
    if(x.hi()<-11)axis=1;
    if(B.hi()<.1 && abs(B.c[2])<abs(B.c[1]))axis=0;
    T At=(t*t*(m*m)+(P+h*m)*t*2)*m,Ah=(t*t*m+h*2)*m;
    T Bt=P+t*(m*m)+h*(m*l),Bh=t*(m*l)-h*(2*m*m);
    T hd=t*l-h*m;
    T dd=B+A*m;
    T early=A*B*dd*(x+T(5.52))*exponent()*128+(A*Bt-B*At)*E*(A-(h+t*m)*B)+(A*Bh-B*Ah)*hd*dd;
    if(early.lo()>0)return 11;
    if(B.lo()<=0 || A.lo()<=0)return 0;
    T y=ratioLog(A,B); y.check();
    if(y.lo()>-5.52||y.hi()<-15.5)return 2;
    Box w{x,h+T(m),y};
    if(trap(w))return 3;
    T K=A*recip(B),td=E*(K-h-t*m)*inv(T(1)+K*m);
    T v=K*(B*force(x-y)+Bt*td+Bh*hd)-At*td-Ah*hd;
    if(v.lo()>0)return 4;
    double M=capM(W.hi());
    M=max(2.,min(M,peak));
    Criteria c(M,W.hi());
    hints::maximum=M;fraction=c.z;level=c.floorY;
    if(int u=c.barrier(w))return 5;
    if(h.c[0]>0){
        Box z=w;
        double dt=0;
        try {
            reset_clock();
            for(int i=0;i<140 && dt<3.5;i++){
                if(++attempts>capSteps) throw runtime_error("budget");
                dt+=step(z,.33,-1);
                if(z.H.lo()>128||z.x.lo()>M||z.y.lo()>row.top||(z.x-z.y).lo()>lag)return 6;
                if((energy(z.x,z.H-T(m))-W).lo()>0)return 7;
                if(i%3==2 && trap(z))return 9;
                if(z.y.r>.14||z.x.r>.6||z.H.r>1.2)break;
            }
        }catch(Bad &){}
    }
    hints::path.clear();reset_clock();
    elapsed=0;
    for(int i=0;i<2000;i++){
        if(++attempts>capSteps) throw runtime_error("budget");
        elapsed+=step(w,.33);
        if(w.H.lo()>128||w.H.hi()<-76 || w.x.lo()>M || w.y.lo()>row.top)return 6;
        if((w.y+W+T(1.001)).hi()<0)return 10;
        if((energy(w.x,w.H-T(m))-W).lo()>0)return 7;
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
            try{ code=evaluate(x,h,q,axis); }catch(Bad &) {code=0;}
        }
        if(replay && (!code||code+'A'-1!=tok))throw runtime_error("proposal");
        if(code){
            if(replay)output(code);
            else hints::emit(uint8_t('A'+code-1));
            return;
        }
        if(dx>dh*512)axis=0;
        if(dh>dx*32)axis=1;
        if(dx<2*dg/g&&dh<.2*dg/g)axis=2;
    }else axis=tok-'0';
    hints::emit(uint8_t('0'+axis));
    for(int side:{0,1})visit(halve(in,axis,side),depth+1,replay);
}
int main(int argc,char**argv){
    try {
        if((argc!=2&&argc!=3)||fesetround(FE_TONEAREST))return 2;
        bool replay=argc==3;
        string root=argv[1],path=replay?argv[2]:"";
        if(root.size()!=2||(root[0]!='N'&&root[0]!='P')||root[1]<'1'||root[1]>'4'||path.size()>56)return 2;
        double w=root[0]=='N'?-14.:64.;
        band=root[1]-'1';row=listB[band];
        constexpr int Q[]={100,200,400,800,2000};
        Cell a{-55.,w,(Q[band]+Q[band+1])*.5,55.,abs(w),(Q[band+1]-Q[band])*.5};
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
