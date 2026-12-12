// Independent high comparison on 1 <= t <= 5.
// See replay_high.md for the proof, build command and output labels.
// Compile with assertions and signed integer overflow and undefined behavior traps.
#ifdef NDEBUG
#error Assertions required
#endif
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <unordered_map>
#include <vector>
using namespace std;
using I=long long;
using W=__int128_t;
static_assert(sizeof(I)==8);
constexpr I S=100000000LL;
constexpr I LOG=10000000000000LL;
constexpr W SS=W(S)*S;
constexpr W S3=SS*S;
static I safe(W a){
    assert(-W(INT64_MAX)<=a && a<=INT64_MAX);
    return I(a);
}
static I lo(W a,W b){
    assert(b>0);
    return safe(a/b-(a<0 && a%b));
}
static I hi(W a,W b){
    assert(b>0);
    return safe(a/b+(a>0 && a%b));
}
static I ml(I a,I b){return lo(W(a)*b,S);}
static I mh(I a,I b){return hi(W(a)*b,S);}
static I dl(I a,I b){return lo(W(a)*S,b);}
static I dh(I a,I b){return hi(W(a)*S,b);}
static I root(W n){
    assert(n>=0);
    if(!n)return 0;
    I h=1;
    while(W(h)*h<n)h*=2;
    I l=h/2;
    while(h-l>1){
        I m=(l+h)/2;
        if(W(m)*m<n)l=m;else h=m;
    }
    return h;
}
struct Range{I l,r;};
struct Box{Range X,w,t,g;};
struct Profile{
    I c,L,U,m;
    I t0,t1,p0,p1;
    // Linear interpolation of a nonnegative psi on this interval.
    I psi(I t,bool up) const {
        assert(t>=t0 && t<=t1);
        W a=W(t-t0)*(p1-p0);
        return p0+(up?hi(a,t1-t0):lo(a,t1-t0));
    }
};
struct Ints{I a,b;};
static Ints chord(I X,I w,int n){
    assert(0<=X && X<S && 0<=w && w<=S && n<=512);
    static unordered_map<uint64_t,Ints> memo;
    uint64_t key=(uint64_t(X)<<37)+(uint64_t(w)<<10)+n;
    if(auto it=memo.find(key);it!=memo.end())return it->second;
    if(memo.size()>240000)memo.clear();
    I x=S-X,u=S-w;
    I cap=root(W(x)*S);
    I A=0,B=0;
    if(!u){
        for(int i=0;i<=n;i++)A+=(i==0||i==n?1:2)*hi(W(x)*S*n,S*n-X*i);
        return memo[key]={min(cap,hi(A,2*n)),0};
    }
    for(int i=0;i<=n;i++){
        I m=i==0?1:i==n?3*n-1:6*i;
        I d=u*n+w*i;
        I a=hi(SS*x*n*n,W(S*n-X*i)*d);
        A+=m*a;
        B+=m*hi(W(a)*u*n,d);
    }
    return memo[key]={min(cap,hi(A,6*n*n)),min({cap,root(W(S)*u),hi(B,6*n*n)})};
}
static Ints derivatives(I X,I w){
    // Lower bounds for partial_x I1 and partial_(x(1-w)) I2.
    // Jensen against v(1-v) dv on eight equal panels.
    static unordered_map<uint64_t,Ints> memo;
    uint64_t key=(uint64_t(X)<<28)+w;
    if(auto it=memo.find(key);it!=memo.end())return it->second;
    if(memo.size()>240000)memo.clear();
    I r=S-mh(S-X,S-w);
    constexpr int n=8;
    I d1=0,d2=0;
    for(int i=0;i<n;i++){
        I mass=3*n*(2*i+1)-2*(3*i*i+3*i+1);
        I p=4*n*(3*i*i+3*i+1)-3*(4*i*i*i+6*i*i+4*i+1);
        I q=2*n*mass;
        I a=S-X*p/q,b=S-w*(q-p)/q,c=S-r*p/q;
        d1+=mass*lo(SS*S*S,W(a)*a*b);
        d2+=mass*lo(S3,W(c)*c);
    }
    return memo[key]={d1/(6*n*n*n),d2/(6*n*n*n)};
}
static Range logarithm(I t){
    // Outward atanh series for 1<=t<=5. v<=2/3.
    assert(t>=S && t<=5*S);
    I v=lo(W(t-S)*LOG,t+S),V=hi(W(t-S)*LOG,t+S);
    I q=lo(W(v)*v,LOG),Q=hi(W(V)*V,LOG);
    I l=0,r=0;
    for(int i=1;i<=81;i+=2){
        l+=2*v/i;
        r+=hi(2*V,i);
        v=lo(W(v)*q,LOG);
        V=hi(W(V)*Q,LOG);
    }
    return {l,r+1};
}
static I phi_lower(I t){
    // Sum of v^k/(k+1)! through k=4.
    assert(t>=0);
    I a=S;
    for(int j=5;j>=2;--j)a=S+lo(W(a)*t,S*j);
    return a;
}
static I phi_upper(I t){
    assert(t>=0 && t<7*S);
    // Reciprocal of the [3/3] Pade lower bound for exp(-t).
    if(t<2*S){
        I d=120*S-60*t+12*ml(t,t)-mh(t,mh(t,t));
        return dh(120*S+2*mh(t,t),d);
    }
    I a=hi(7*SS,7*S-t);
    for(int j=6;j>=2;--j)a=S+hi(W(a)*t,S*j);
    return a;
}
struct End{
    I y,Y,F,f,eta,P,g,G,gy,Gy,s,u;
};
static End endpoint(I t,Profile p){
    // f is upper F. s,u bound log(y). g,G are lower log(t)/(y-1), F log(t).
    I y=S,Y=S;
    for(int i=0;i<13;i++){y=ml(y,t);Y=mh(Y,t);}
    I F=ml(p.c,t),f=mh(p.c,t);
    I eta=S;
    if(t==S)return {S,S,F,f,eta,13*S/2,S/13,0,F/13,hi(f,13),0,0};
    auto [l,h]=logarithm(t);
    I s=lo(W(13)*S*l,LOG),u=hi(W(13)*S*h,LOG);
    I P=min(13*S,hi(W(13)*S*y,y-S)-lo(W(S)*LOG,h));
    I g=lo(SS*l,W(LOG)*(Y-S));
    I G=lo(W(F)*l,LOG);
    I gy=lo(W(lo(W(F)*l,100000))*y,W(LOG/100000)*(Y-S));
    I Gy=hi(W(hi(W(f)*h,100000))*Y,W(LOG/100000)*(y-S));
    return {y,Y,F,f,eta,P,g,G,gy,Gy,s,u};
}
struct Pair{End a,b;};
static Pair points(Range t,Profile p){
    static unordered_map<uint64_t,Pair> memo;
    static I prev=-1;
    if(prev!=p.c){
        memo.clear();
        prev=p.c;
    }
    uint64_t key=(uint64_t(t.l)<<30)+t.r;
    if(auto it=memo.find(key);it!=memo.end())return it->second;
    return memo[key]={endpoint(t.l,p),endpoint(t.r,p)};
}

static I bonus(I L,I E,I a){
    // Minimum of E[L/(4E+L)]^3 is at one of the two endpoints.
    I t=dl(L,4*E+L);
    return lo(W(7)*min(a,S/5)*ml(E,ml(t,ml(t,t))),2*S);
}
static bool cubic(I x,I u,I P,I p,I G,I Q,I gain){
    I l=p+S+G,h=P+S+G;
    p-=ml(x,gain); P-=ml(u,gain);
    W d0=W(Q)*S+W(S-x)*l,d1=W(Q)*S+W(S-u)*h;
    if(p*d0>=W(x)*Q*l || P*d1>=W(u)*Q*h)return false;
    W both=2*W(Q)*S+W(S-x)*h+W(S-u)*l;
    W m=W(Q)*(W(x)*h+W(u)*l);
    return P*d0+p*both<W(x)*Q*l+m && p*d1+P*both<W(u)*Q*h+m;
}
static I d1limit(I C,I E,I v,I a){
    // Nonnegative drift forces r=1/D1 <= v/C.
    I Z=dl(C,v);
    if(C<=v)return Z;
    for(int i=0;i<3;++i){
        I f=E;
        if(i){
            I u=lo(W(2)*a*(Z-S),Z+S);
            f=ml(E,phi_lower(u));
        }
        // r<1. Use the cubic log tangent at r=1/2.
        I c=81*C-10*f,e=81*f,z=81*v-6*f;
        I b=z+4*e-c,d=c+2*e;
        assert(d>0);
        W delta=W(b)*b-4*W(d)*(2*e-z);
        if(delta<0)return -1;
        I r=b+root(delta);
        if(r<=0)return -1;
        Z=max(Z,dl(2*d,r));
    }
    return Z;
}
struct State{
    I gyl,gyh,y,Y,upperlog;
    I D,Z,w,V,l,L;
};

static int test(Box box,Profile profile,State &out){
    auto [xx,ww,tt,ga]=box;
    assert(0<=ga.l && ga.l<ga.r && ga.r<=S);
    auto [X,U]=xx;auto [w,V]=ww;auto [a,b]=ga;
    auto [l,r]=points(tt,profile);
    I y=l.y,Y=r.Y,eta=max(l.eta,r.eta);
    I P=r.P-lo(W(13)*a,2)-lo(W(65)*a*a*l.s,60*SS+W(mh(a,r.u))*mh(a,r.u));
    P=max(eta,P);
    I F=l.F;
    I z=ml(ml(b<=S/4?r.F:F,r.g),phi_lower(ml(a,r.s)));
    I m=phi_lower(ml(a,l.s));
    I G=ml(l.G,m),gyl=ml(l.gy,m);
    I x=S-U,u=S-X;
    // Bound g. In bands at or below 1/4, g decreases with t.
    I gmax=hi(r.f,13);
    if(b<=S/4)gmax=min(gmax,dh(mh(r.Gy,phi_upper(mh(b,r.u))),y));
    if(l.y>S && mh(b,l.u)<7*S){
        I up=hi(W(b<=S/4?l.f:r.f)*logarithm(tt.l).r*S,W(LOG)*(l.y-S));
        gmax=min(gmax,mh(up,phi_upper(mh(b,l.u))));
    }
    if(profile.U){
        I cap=mh(profile.U,U);
        if(13*(S+cap)<=y)return 4;
        I hmax=mh(cap,gmax);
        V=min(V,dh(hmax,S+hmax));
    }
    I hmin=ml(max(ml(profile.L,X),y/13-S),z);
    w=max(w,dl(hmin,S+hmin));
    if(w>V)return 7;
    if(!V)return 0;
    // Subtract x*loss from A. Only G uses the other tilt penalty.
    I Goriginal=G,loss=0;
    if(profile.p0 || profile.p1){
        assert(profile.L>0 && profile.m>0 && (U<=profile.m || X>=profile.m));
        I m=profile.m;
        I dp=profile.p1-profile.p0;
        I q=lo(W(dp)*(dp>=0?tt.l:tt.r),13*(profile.t1-profile.t0));
        if(X>=m){
            if(!w)return 0;
            I coef=q>=0?lo(W(F)*SS,W(13)*V*U):hi(W(r.f)*SS,W(13)*w*X);
            loss=ml(coef,q);
        }else{
            if(!z)return 0;
            I P0=min(profile.psi(tt.l,false),profile.psi(tt.r,false));
            I P1=max(profile.psi(tt.l,true),profile.psi(tt.r,true));
            I R=dh(S,profile.L),r0=profile.U?dl(S,profile.U):0;
            r0=max(r0,lo(W(X)*z*(S-V),W(V)*S));
            if(y>13*S)R=min(R,dh(13*U,y-13*S));
            if(w)R=min(R,hi(W(U)*gmax*(S-w),W(w)*S));
            if(r0>R)return 7;
            // X/w = X + 1/(lambda*g) also bounds boxes touching X=0.
            I a=lo(W(S)*X,V),b1=U+dh(R,z);
            a=max(a,X+dl(r0,gmax));
            if(w)b1=min(b1,dh(U,w));
            I denl=ml(m,ml(m,m)),denh=mh(m,mh(m,m));
            I tl=dl(ml(F,a),13*denh),th=dh(mh(r.f,b1),13*denl);
            I n=ml(q>=0?X:U,q)+lo(W(3)*P0*(X+r0),13*S);
            loss=ml(n>=0?tl:th,n);
            I cost=hi(W(P1)*max(I(0),mh(Y-S,R)-X),4*S);
            G-=mh(u,mh(th,cost));
            if(G<=-S)return 0;
        }
    }

    I width=max({U-X,V-w,tt.r-tt.l});
    int n=width>S/32?16:width>S/120?32:width>S/300?64:width>S/700?128:256;
    I i1=chord(X,V,n).a;
    auto [i10,i2]=chord(X,w,n);
    auto [d1,d2]=derivatives(X,w);
    // p and p0 are upper bounds on A-1 at the upper and lower x endpoints.
    I p=hi(W(eta)*i1+W(P-eta)*i2,S)-lo(W(z)*(S-V),V)-S;
    // Use interpolation of I1 in w and concavity of I2 in x(1-w).
    I left=ml(eta,i1-i10)+lo(W(z)*(V-w)*S,W(V)*V);
    I right=ml(ml(ml(P-eta,d2),x),V-w);
    p-=min(left,right);
    I slope=ml(eta,d1)+ml(ml(P-eta,d2),S-w);
    I p0=p-ml(slope,U-X)-ml(x,loss);
    p-=ml(u,loss);
    if(max(p,p0)<=0)return 1;
    p=max(I(0),p); p0=max(I(0),p0);
    I L=S+min(p0,p)+G;
    I E=lo(W(F)*SS,W(13)*U*V);
    I gain=X?min(bonus(L,E,a),bonus(L,hi(W(F)*SS,W(13)*X*V),a)):0;
    I Q=lo(W(4)*F*S,13*V);
    if(cubic(x,u,p,p0,G,Q,gain))return 2;
    if(!x || !E)return 0;
    // Bound (A-1)/x from both endpoints of the affine interpolant.
    I v=max(dh(p0,x),dh(p,u));
    // Increase (A-1)/x to v before moving the xu term across.
    L=max(L,S+G+ml(x,v));
    I B=lo(W(Goriginal)*SS,W(U)*V);
    I ypow=dh(Y,S+ml(ml(a,l.s),phi_lower(ml(a,l.s))));
    I C=B<L?B+dl(L-B,ypow):L;
    I D=dl(L,v);
    if(v<L){
        W disc=W(v)*(4*E+L)-W(4)*E*L;
        if(disc<0)return 2;
        I T=dl(4*E+L,4*E+root(disc));
        D=max(D,ml(T,T));
    }
    I Z=d1limit(C,E,v,a);
    if(Z<0)return 3;
    // If B>L, the necessary lower bound D on the actual denominator
    // also bounds the negative contribution (L-B)/D_actual from below.
    if(B>L && D>S){
        I t=d1limit(B,E,v+dh(B-L,D),a);
        if(t<0)return 3;
        Z=max(Z,t);
    }
    // On narrow boxes a second D1 bound splits d into eight intervals.
    if(B<L && b<=S/4 && Z>S/3 && Z<4*S && width<S/400){
        I all=-1;
        constexpr int n=8;
        for(int i=0;i<n;i++){
            I d=max(a,S*i/n),e=S*(i+1)/n;
            if(d>=e)continue;
            I ps=dh(Y,S+ml(ml(d,l.s),phi_lower(ml(d,l.s))));
            I c=B+dl(L-B,ps);
            I q=d1limit(c,dl(E,e),v,dl(a,e));
            if(q>=0 && (all<0 || q<all))all=q;
        }
        if(all<0)return 3;
        Z=max(Z,all);
    }
    D=max(D,Z);
    if(!w || V>=S || !X || !gyl || b>S/4 || !Z)return 0;
    I e=phi_upper(mh(b,r.u));
    I gyh=mh(r.Gy,e);
    out={gyl,gyh,y,Y,r.u,D,Z,w,V,profile.L,profile.U};
    return 8;
}

static I loglow(I t){
    static I log_two=lo(W(logarithm(2*S).l)*S,LOG);
    assert(t>=S);
    I h=0;
    while(t>=2*S){t/=2;h+=log_two;}
    I z=dl(t-S,t+S),q=ml(z,z);
    // Lower series for 2 atanh(z) through odd power 13.
    I a=S/13;
    for(int j=11;j>=1;j-=2)a=S/j+ml(q,a);
    return h+2*ml(a,z);
}
static I logupper(I t){
    static I log_two=hi(W(logarithm(2*S).r)*S,LOG);
    assert(t>=S);
    I h=0;
    while(t>=2*S){t=hi(t,2);h+=log_two;}
    I z=dh(t-S,t+S),q=mh(z,z);
    I a=hi(SS,7*(S-q));
    for(int j=5;j>=1;j-=2)a=hi(S,j)+mh(q,a);
    return h+2*mh(a,z);
}
static I expm1lower(I x){
    assert(x>=0);
    return ml(x,phi_lower(x));
}
static I expupper(I v){
    assert(v>=0 && v<7*S);
    return S+mh(v,phi_upper(v));
}
static I factor(I s,I b,I g){
    // Lower bound on exp(s)(1-g*b)^(1/g) for b>=s.
    I u=mh(g,b);
    if(u>=S)return 0;
    // Short atanh bound for the logarithm and a [3/3] Pade lower bound.
    I a=S+hi(W(u)*u,12*(S-u));
    I l=hi(2*W(b)*a,2*S-u)-s;
    assert(l>=0);
    if(l>=5*S)return 0;
    I t=120*S+12*ml(l,l),r=60*l+mh(l,mh(l,l));
    return t<=r?0:dl(t-r,t+r);
}
struct Den{
    I q,Q,g,D,Z,Y,Yg;
    bool strong;
    // The strong mode certifies y_s>=y, the weak mode y_s>=1.
    I operator()(I s,I w,I W) const {
        if(s>24*S)return 0;
        I b=ml(strong&&Z>=S?D:Z,max(factor(s,mh(q,s),g),factor(0,w,g)));
        if(Z>=S && (!strong || Q>=q))return b;
        I u=mh(g,s),e=S+expm1lower(ml(g,s));
        if(Z<S)b=min(b,ml(e,max(I(0),Z-mh(u,max(Z,Yg)))));
        if(!strong)return b;
        I c=D-mh(u,max(Y,D));
        if(c<=0)return b;
        // Endpoints of the concave perspective at d=gamma and d=1.
        I m=ml(c,e);
        return max(b,min(m,ml(D,max(factor(s,mh(Q,s),g),factor(0,W,g)))));
    }
};
static I ratioQ(I Ylog,I D,I b){
    if(D>=S)return expupper(mh(b,max(I(0),Ylog-loglow(D))));
    if(D>=S/4){
        I c=hi(W(logarithm(dh(S,D)).r)*S,LOG);
        return expupper(mh(b,Ylog+c));
    }
    return dh(expupper(mh(b,Ylog)),D);
}
struct Mass{
    I X,U,y,Y,r,R,u,h0,lower;
    Den E;
    // r,R enclose (lambda/y) X. The exact 1/H_0 has upper bound u.
    I growth(I v) const {
        I d=ml(lower,v);
        return expm1lower(loglow(S+d)/12);
    }
    // Upper bound on x_s at J. Replace exp(as) by 1+delta first.
    I mx(I delta,I J) const {
        I a=mh(S+delta,J);
        I b=a-delta;
        I d=dh(b,b>=0?y:Y)-ml(S+delta,J)/13;
        I t=b+dh(d,d>=0?r:R);
        return S+mh((t<S?X:U),t-S);
    }
    I slope(I delta) const {
        I a=dh(S,y)-S/13;
        return max(I(0),mh(U,mh(S+delta,S+dh(a,a>0?r:R))));
    }
    // The lower envelope for Y_s is log-concave over the step.
    bool valid(I e,I v,I J) const {
        if(v>=J)return true;
        I part=S-mh(u,J-v);
        if(part<=0)return false;
        I m=ml(S+e,part);
        return E.strong ? m>S : ml(y,m)>S;
    }
    // Propagate an upper bound for the filter deficit.
    I advance(I v,I q,I f,I b) const {
        I a=mh(q,f);
        return v+mh(b,max(mh(E.g,v)+a-S,mh(E.g,a)));
    }
    bool run(I N) const {
        I sv=0,J=0,delta=0;
        I w=0,W0=0;
        I step=S/N;
        assert(step*N==S);
        I prev=S;
        for(I i=0;i<N;i++){
            I v=i*step;
            I M=mx(delta,J);
            if(M<=0)return true;
            I B=slope(delta);
            I h=h0+v-J;
            if(h<=0)return false;
            I next=growth(v+step);
            // Trial lag enclosure. Show by affine comparison that the lag
            // increment stays inside the enclosure. Only a strict test accepts.
            I trial=1+hi(W(prev)*(N+2),N*N);
            bool ok=false;
            for(int count=0;count<8;count++){
                I e=h+step-trial;
                if(e<=0)return false;
                I ds=1+hi(W(12)*SS*(h+e),W(22)*N*h*e);
                if(sv+ds>24*S)return false;
                // Enclose both filter deficits in strong mode. Weak mode
                // only uses the comparison based on the D1 bound.
                I Hmin=min(h,e);
                I rstep=hi(12*SS,11*N*Hmin);
                I f=mh(E.g,rstep);
                if(f>=7*S)return false;
                I A=mh(rstep,phi_upper(f));
                I log=logupper(max(S,mh(u,Hmin)));
                I L=expupper(mh(E.g,log+hi(sv+ds,12)));
                I wn=advance(w,E.q,L,A);
                I WN=E.strong?advance(W0,E.Q,L,A):0;
                I bound=E(sv+ds,wn,WN);
                if(bound<=0)return false;
                I den=11*N*bound;
                I z=dh(12*B,den);
                if(z>=3*S)return false;
                // Comparison solution at step end for J-J_start.
                I d=hi(W(12)*M*S*(6*S+z),W(den)*(6*S-2*z));
                I H=h+step-d;
                if(H<=0 || !valid(next,v+step,J+d))return false;
                I need=hi(W(12)*SS*(h+H),W(22)*N*h*H);
                if(d<trial){
                    assert(need<ds);
                    w=wn; W0=WN;
                    sv+=need;
                    J+=d;
                    delta=next;
                    prev=mh(d,N*S);
                    ok=true;
                    break;
                }
                trial=d+1+max(I(1),(d-trial)/3);
            }
            if(!ok)return false;
        }
        return true;
    }
};
static int history(Box box,const State& p,I N){
    auto [X,U]=box.X;I w=p.w,V=p.V;
    I b=box.g.r;
    I r=lo(SS*w,W(S-w)*p.gyh);
    I R=hi(SS*V,W(S-V)*p.gyl);
    r=max(r,dl(ml(p.l,X),p.Y));
    if(p.L)R=min(R,dh(mh(p.L,U),p.y));
    if(r>R)return 7;
    I K=R+dh(S,p.y),k=r+dl(S,p.Y);
    if(13*K<=S)return 4;
    if(r<S/10000 || K>100*S || p.Z<=S/10000 || p.D>80*S)return 0;
    I u=13*K-S;
    I h0=dl(S,u);
    I lower=max(I(0),(k>=S?13:12)*k-S);
    Den E{ratioQ(p.upperlog,p.Z,b),ratioQ(p.upperlog,p.D,b),b,p.D,p.Z,p.Y,expupper(mh(b,p.upperlog)),true};
    Mass m{X,U,p.y,p.Y,r,R,u,h0,lower,E};
    if(m.run(N))return 5;
    if(p.D>p.Z && p.y>S){
        m.E.strong=false;
        if(m.run(N))return 6;
    }
    return 0;
}

constexpr I SCALE=S/10000;
struct Row{
    // Exponent endpoints per 1000. Ordinary lambda bounds, 0 above means
    // infinity. c, m0 and the consecutive psi values use scale 10000.
    I alpha,gamma,l,L,c,m;
    vector<I> psi;
};
static const Row rows[]={
    {0,25,0,5,45000,6000,{0}},
    {0,25,5,8,46000,6000,{0}},
    {0,25,8,12,43000,6000,{0,0,0,0,0,0,0,0,0,0,0,126,258,432,605,712,733,670,483,152,0}},
    {0,25,12,17,42000,6000,{0,0,0,0,0,0,0,0,0,0,0,126,302,563,822,1079,1312,1480,1584,1522,1379,1095,672,113,0}},
    {0,25,17,25,41000,6000,{0,0,0,0,0,0,0,0,0,0,0,126,280,606,973,1336,1696,2011,2261,2447,2529,2529,2428,2188,1831,1320,677,0}},
    {0,25,25,40,40000,6000,{0,0,0,0,0,0,0,0,0,0,0,0,124,363,773,1222,1667,2066,2420,2689,2894,3036,3117,3117,3038,2841,2549,2143,1606,939,145,0}},
    {0,25,40,70,40000,6000,{0,0,0,0,0,0,0,0,0,0,0,0,0,0,122,272,463,652,839,1025,1209,1311,1351,1351,1272,1134,920,610,226,0}},
    {0,25,70,120,40000,6000,{0}},
    {0,25,120,0,39000,6000,{0}},
    {25,45,0,5,50000,6000,{0}},
    {25,45,5,8,52000,6000,{0,0,0,0,0,0,0,0,0,0,97,200,302,382,375,240,63,0}},
    {25,45,8,12,49000,6000,{0,0,0,0,0,0,0,0,0,128,374,684,1013,1339,1663,1920,2132,2195,2195,2154,2072,1950,1769,1549,1252,918,470,0}},
    {25,45,12,17,48000,6000,{0,0,0,0,0,0,0,0,0,128,374,706,1079,1471,1838,2180,2477,2729,2916,3019,3060,3040,3000,2900,2781,2584,2350,2021,1637,1142,575,0}},
    {25,45,17,25,46000,6000,{0,0,0,0,0,0,0,0,0,128,329,661,990,1382,1770,2155,2537,2852,3144,3371,3535,3637,3697,3737,3757,3757,3737,3660,3487,3278,2976,2601,2136,1582,904,122,0}},
    {25,45,25,40,46000,6000,{0,0,0,0,0,0,0,0,0,0,0,126,368,629,888,1145,1399,1630,1838,2003,2146,2268,2349,2409,2449,2449,2429,2390,2313,2218,2086,1917,1675,1398,1013,576,16,0}},
    {25,45,40,70,45000,6000,{0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,121,248,395,562,727,891,1033,1174,1294,1413,1511,1570,1609,1609,1571,1514,1420,1308,1160,977,759,488,183,0}},
    {25,45,70,120,45000,6000,{0}},
    {25,45,120,0,44000,6000,{0}},
    {45,65,0,5,54000,6000,{0}},
    {45,65,5,8,56000,6000,{0,0,0,0,0,0,0,0,0,98,225,351,453,555,634,712,769,825,839,853,785,697,529,323,39,0}},
    {45,65,8,12,54000,6000,{0,0,0,0,0,0,0,130,267,448,694,960,1224,1485,1722,1957,2169,2379,2587,2794,2958,3100,3181,3241,3221,3162,2986,2754,2389,1951,1346,652,0}},
    {45,65,12,17,52000,6000,{0,0,0,0,0,0,132,270,452,678,946,1278,1607,1933,2257,2556,2853,3147,3418,3707,3973,4237,4499,4719,4917,5055,5152,5152,5114,4962,4754,4398,3951,3379,2664,1754,689,0}},
    {45,65,17,25,51000,6000,{0,0,0,0,0,0,0,0,129,264,465,731,1082,1452,1819,2161,2500,2815,3127,3437,3744,4049,4351,4631,4908,5183,5436,5629,5802,5897,5973,5946,5865,5705,5480,5165,4749,4246,3593,2830,1895,1671,591,0}},
    {45,65,25,40,50000,6000,{0,0,0,0,0,0,0,0,0,0,0,126,324,607,931,1252,1570,1885,2218,2549,2877,3202,3524,3844,4161,4456,4748,5019,5269,5498,5706,5894,6024,6135,6172,6159,6068,5939,5696,5404,4987,4498,3851,3109,2189,1728,648,0}},
    {45,65,40,70,49000,6000,{0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,120,267,475,702,927,1171,1433,1713,2010,2305,2578,2849,3118,3385,3650,3894,4099,4284,4449,4576,4684,4756,4774,4756,4668,4511,4286,3960,3534,2975,2286,1435,407,0}},
    {45,65,70,120,49000,6000,{0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,109,223,336,486,616,745,855,964,1054,1126,1162,1180,1162,1127,1058,955,819,616,381,64,0}},
    {45,65,120,0,48000,6000,{0}},
    {65,85,0,5,58000,6000,{0}},
    {65,85,5,8,59000,6000,{0,0,0,0,0,0,0,0,99,204,353,523,691,858,1023,1208,1392,1574,1734,1872,1968,2042,2055,2028,1902,1719,1439,1046,521,0}},
    {65,85,8,12,59000,6000,{0,0,0,0,0,0,0,0,129,264,443,642,862,1080,1296,1531,1764,1995,2224,2451,2676,2879,3060,3220,3319,3378,3358,3281,3108,2841,2425,1900,1193,344,0}},
    {65,85,12,17,57000,6000,{0,0,0,0,0,0,0,0,0,128,285,484,726,987,1246,1524,1800,2094,2386,2675,2962,3246,3528,3808,4066,4282,4477,4632,4728,4766,4728,4578,4336,3948,3435,2744,1877,766,0}},
    {65,85,17,25,55000,6000,{0,0,0,0,0,0,0,0,0,0,0,126,324,585,844,1122,1398,1692,2004,2355,2703,3048,3411,3771,4108,4442,4754,5044,5313,5561,5769,5938,6031,6068,6015,5897,5676,5379,4943,4409,3677,2812,1828,1698,618,0}},
    {65,85,25,40,54000,6000,{0,0,0,0,0,0,0,0,0,0,0,0,0,123,252,402,593,803,1053,1301,1567,1851,2133,2453,2790,3124,3456,3785,4111,4416,4699,4961,5203,5406,5571,5698,5770,5788,5717,5558,5295,4912,4359,3655,2718,1584,256,0}},
    {65,85,40,70,53000,6000,{0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,115,236,396,594,810,1044,1295,1564,1831,2114,2395,2655,2895,3133,3333,3514,3657,3782,3870,3940,3957,3922,3836,3666,3412,3042,2541,1894,1071,57,0}},
    {65,85,70,120,53000,6000,{0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,103,211,319,426,514,567,602,602,585,534,449,348,198,0}},
    {65,85,120,0,51000,6000,{0}},
    {85,110,0,5,62000,6000,{0}},
    {85,110,5,8,62000,6000,{0,0,0,0,0,0,0,0,0,0,97,200,324,469,613,777,961,1143,1324,1503,1660,1816,1930,2023,2036,2010,1887,1668,1355,873,243,0}},
    {85,110,8,12,62000,6000,{0,0,0,0,0,0,0,0,0,0,127,260,414,588,761,953,1165,1396,1625,1852,2077,2321,2543,2763,2961,3138,3255,3332,3332,3256,3067,2786,2377,1768,998,0}},
    {85,110,12,17,61000,6000,{0,0,0,0,0,0,0,0,0,0,0,126,258,410,561,732,923,1133,1362,1610,1876,2140,2402,2662,2920,3156,3390,3603,3776,3928,4022,4041,4004,3856,3599,3162,2584,1760,728,0}},
    {85,110,17,25,59000,6000,{0,0,0,0,0,0,0,0,0,0,0,0,0,123,252,402,572,761,969,1196,1442,1726,2008,2288,2585,2880,3172,3462,3731,3979,4206,4412,4579,4727,4782,4800,4722,4593,4337,4007,3502,2863,1980,1345,265,0}},
    {85,110,25,40,57000,6000,{0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,118,263,427,610,832,1052,1310,1585,1878,2188,2495,2800,3083,3364,3624,3864,4084,4284,4446,4571,4678,4731,4696,4592,4350,4007,3462,2768,1776,557,0}},
    {85,110,40,70,57000,6000,{0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,111,227,342,456,626,795,962,1147,1330,1512,1674,1817,1942,2030,2083,2118,2118,2101,2033,1915,1730,1463,1098,604,0}},
    {85,110,70,120,56000,6000,{0}},
    {85,110,120,0,55000,6000,{0}},
    {110,160,0,5,65000,6000,{0}},
    {110,160,5,8,66000,6000,{0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,91,188,284,380,475,549,622,675,708,721,657,555,377,49,0}},
    {110,160,8,12,66000,6000,{0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,120,246,371,516,659,801,942,1082,1201,1319,1416,1493,1551,1589,1570,1514,1347,1107,704,122,0}},
    {110,160,12,17,66000,6000,{0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,115,236,356,475,593,691,788,865,922,960,979,960,905,795,649,360,0}},
    {110,160,17,25,64000,6000,{0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,114,234,353,491,628,763,897,1011,1124,1218,1292,1329,1347,1329,1293,1221,1079,885,569,134,0}},
    {110,160,25,40,61000,6000,{0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,111,267,422,576,728,879,1029,1159,1288,1416,1525,1597,1651,1687,1687,1652,1600,1514,1342,1120,832,361,0}},
    {110,160,40,70,61000,6000,{0}},
    {110,160,70,120,61000,6000,{0}},
    {110,160,120,0,59000,6000,{0}},
    {160,1000,0,5,65000,6000,{0}},
    {160,1000,5,8,66000,6000,{0}},
    {160,1000,8,12,66000,6000,{0}},
    {160,1000,12,17,66000,6000,{0}},
    {160,1000,17,25,64000,6000,{0}},
    {160,1000,25,40,61000,6000,{0}},
    {160,1000,40,70,61000,6000,{0}},
    {160,1000,70,120,61000,6000,{0}},
    {160,1000,120,0,61000,6000,{0}}
};
static bool run(int j,int a,int b,I A,I B,I budget){
    const auto& r=rows[j];
    Profile p{r.c*SCALE,r.l*S,r.L*S,r.m*SCALE,a*S/1000,b*S/1000,A*SCALE,B*SCALE};
    Box init{{0,S},{0,S},{p.t0,p.t1},{r.alpha*S/1000,r.gamma*S/1000}};
    vector<Box> stack{init};
    if(A || B){
        assert(p.m>0 && p.m<S);
        stack[0].X.r=p.m;
        init.X.l=p.m;
        stack.push_back(init);
    }
    I cuts[8]={},leaves=0;
    W volume=0;
    while(!stack.empty()){
        auto z=stack.back();
        stack.pop_back();
        I dx=z.X.r-z.X.l,dw=z.w.r-z.w.l,dt=z.t.r-z.t.l,dg=z.g.r-z.g.l;
        I spatial=max({dx,dw,hi(W(2)*S*dt,z.t.l)});
        I score=max(spatial,z.g.l>=S/5?0LL:dg);
        State data{};
        int code=test(z,p,data);
        if(code==8){
            I n=spatial>S/36?8:spatial>S/80?16:spatial>S/180?32:
                spatial>S/350?64:spatial>S/800?128:256;
            code=spatial>S/8?0:history(z,data,n);
        }
        if(code){
            ++cuts[code];
            leaves++;
            volume+=W(dx)*dw*dt*dg;
            continue;
        }
        if(leaves>budget || score<1000){
            printf("profile %d t %d %d, failed after %lld leaves\n",j,a,b,leaves);
            for(auto [l,r]:{z.X,z.w,z.t,z.g})printf("[%lld,%lld] ",l,r);
            printf("\n");fflush(stdout);
            return false;
        }
        auto r=(score>spatial?&Box::g:score==dx?&Box::X:score==dw?&Box::w:&Box::t);
        I mid=((z.*r).l+(z.*r).r)/2;
        assert((z.*r).l<mid && mid<(z.*r).r);
        auto z1=z;
        (z1.*r).r=(z.*r).l=mid;
        stack.push_back(z1);
        stack.push_back(z);
    }
    assert(volume==SS*(init.t.r-init.t.l)*(init.g.r-init.g.l));
    printf("profile %d t %d %d",j,a,b);
    for(int i=1;i<=7;i++)printf(" %lld",cuts[i]);
    printf(" total %lld\n",leaves);
    fflush(stdout);
    return true;
}
int main(){
    constexpr int grid[]={1000,1050,1100,1150,1200,1275,1400,1600,2000,2500,3250,4000,5000};
    static_assert(S%10000==0 && S%256==0);
    constexpr int count=sizeof(rows)/sizeof(rows[0]);
    assert(count>0 && rows[0].alpha==0 && rows[0].l==0);
    assert(rows[count-1].gamma==1000 && rows[count-1].L==0);
    bool all=true;
    for(int j=0;j<count;j++){
        const auto& r=rows[j];
        if(j){
            const auto& prev=rows[j-1];
            if(prev.L){
                assert(prev.alpha==r.alpha && prev.gamma==r.gamma && prev.L==r.l);
            }else{
                assert(prev.gamma==r.alpha && r.l==0);
            }
        }
        assert(0<=r.alpha && r.alpha<r.gamma && r.gamma<=1000);
        assert(r.l>=0 && (!r.L || r.l<r.L));
        assert(r.c>=32000 && r.psi.size()<=401);
        assert(r.psi.front()==0 && r.psi.back()==0);
        for(I v:r.psi)assert(v>=0);
        int last=1000;
        bool success=true;
        for(size_t i=1;i<r.psi.size();i++){
            if(!r.psi[i-1] && !r.psi[i])continue;
            int a=990+10*i;
            if(last<a && !run(j,last,a,0,0,200000)){success=false;break;}
            if(!run(j,a,a+10,r.psi[i-1],r.psi[i],200000)){success=false;break;}
            last=a+10;
        }
        if(!success){all=false;continue;}
        for(int t:grid){
            if(last>=t)continue;
            if(!run(j,last,t,0,0,200000)){all=false;break;}
            last=t;
        }
        if(all)assert(last==5000);
    }
    return all?0:1;
}
