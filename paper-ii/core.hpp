#pragma once
#include "interior.hpp"
namespace interior {
const I sizeQ=dec(".0005"),coreQ=dec(".00038"),dq=dec(".00000005");
const I slope=dec(".02"),d0=tiny(6);
I trial(int k,int sign,int n=6){
    check((k==1||k==2)&&(sign==1||sign==-1)&&6<=n&&n<=9,"phase center");
    const char* a[4][2][2]={
        {{".00041109258",".00044317877"},{".00042791888",".00042451837"}},
        {{".00042553136",".00042873998"},{".00042638865",".00042604860"}},
        {{".00042697524",".00042729611"},{".00042623563",".00042620162"}},
        {{".00042711963",".00042715172"},{".00042622032",".00042621692"}}
    };
    return dec(a[n-6][k-1][sign==1]);
}
int terminalTime(int n,int k){
    check((k==1||k==2)&&6<=n&&n<=9,"terminal time");
    int t[4][2]={{81052,81720},{95428,96096},{107964,110472},{122340,123008}};
    return t[n-6][k-1];
}
I span(I l,I r){check(l.u<=r.l,"span");return I(l.l,r.u);}
I signs(int k,int side){return I((k==1?-1:1)*side);}
struct Mark{
    P time,u,v;
    Mark(const Bundle&b,const Orbit&A0){
        Y a=b.z;
        for(int i=0;i<3;i++)a[i][0]+=P(ball(b.lift[i]));
        auto reg=symtube(bounds(a),dec(".026"));
        I speed=rhs(val(reg))[0];
        check(speed.u<0&&mag(a[0][0].range()+I(1)).u<(-speed*dec(".026")).l,"mark bracket");
        P tau;
        for(int m=0;m<13;m++){
            small(tau.range(),".026","iterate");
            auto z=advance(a,reg,tau,24);
            tau-=(z[0][0]+P(1))*P(midpoint(speed).inv());
            tau.e=0; // any candidate is allowed, use its full residual below
        }
        small(tau.range(),".026","predictor");
        auto x=advance(a,reg,tau,24);
        I r=(x[0][0]+P(1)).range()/speed;
        time=tau-P(r);
        small(time.range(),".026","exact mark time");
        auto z=advance(a,reg,time,24);
        u=z[1][0]-P(A0.s[1]);v=z[2][0]-P(A0.s[2])-P(ak)*u;
        cout<<"A mark "<<fmt(u.range(),13)<<" "<<fmt(v.range(),13)<<" time "<<fmt(time.range(),13)<<" x time error "<<fmt(r,14)<<endl;
        inner(u.range(),".0001",".00185","near A");
        check(mag(v.range()).u<(slope*u.range()).l,"individual cone");
    }
};
struct Terminal{
    Mark plus,minus;
    Terminal(const Pair&p,const Orbit&a):plus(p.plus,a),minus(p.minus,a){}
    void test(int k,int side,int n=6){
        I s=signs(k,side);
        P du=P(s)*(plus.u-minus.u),dv=P(s)*(plus.v-minus.v),dt=P(s)*(minus.time-plus.time);
        I q=I(side)*span(coreQ,sizeQ)/sizeQ;
        q=intersect(q,ball(1));
        I w=eval(du,q),z=eval(dv,q),lag=eval(dt,q);
        cout<<"edge region "<<k<<" "<<side<<" w "<<fmt(w,13)<<" v "<<fmt(z,13)<<" lag "<<fmt(I(128)*lag,10)<<endl;
        inner(w,".0000001",".000005","section difference");
        check(mag(z).u<(slope*w).l,"cone pair");
        inner(I(128)*lag,".30",".49","finite lag");
        // The lag tail is bounded by [1.85,2.09] times the difference in u.
        I q1=I(side)*span(coreQ,trial(k,side,n)-dq)/sizeQ;
        I q2=intersect(I(side)*span(trial(k,side,n)+dq,sizeQ)/sizeQ,ball(1));
        I low=I(128)*eval(dt+P(dec("2.09"))*du,q1);
        I high=I(128)*eval(dt+P(dec("1.85"))*du,q2);
        cout<<"lag bracket "<<k<<" "<<side<<" below "<<fmt(low,12)<<" above "<<fmt(high,12)<<endl;
        check(low.u<dec(".40495360").l&&high.l>dec(".40495361").u,"strict exterior tests");
    }
    void deep(){
        I q=ball(coreQ/sizeQ);
        I a=mag(eval(plus.time-minus.time,q)),b=maxup(mag(eval(plus.u-minus.u,q)),I(4)*mag(eval(plus.v-minus.v,q)));
        cout<<"deep tail "<<fmt(dec("3.18")*a+I(20)*b,13)<<endl;
        check((dec("3.18")*a+I(20)*b).u<cutoff.l,"core tail");
    }
};
Y enclose(const Bundle&b){
    Y x=b.z;
    for(int j=0;j<3;j++)x[j][0]+=P(ball(b.lift[j]));
    return x;
}
I refined(const Pair&p,I q,I lo,I hi,I charge){
    // Evaluate seven interior nodes, independently backward from the
    // full terminal enclosure. Whole-panel curvature is valid on each eighth.
    auto a=enclose(p.plus),b=enclose(p.minus);
    auto ta=symtube(bounds(a),h),tb=symtube(bounds(b),h);
    I cap=maxup(lo,hi);
    for(int j=1;j<8;j++){
        P t(-h*I(j)/8);
        auto x=advance(a,ta,t,18),y=advance(b,tb,t,18);
        cap=maxup(cap,mag(eval(x[2][0]-y[2][0],q)));
    }
    return cap+charge/64;
}
}
