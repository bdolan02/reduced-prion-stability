// Independent high comparison on 1 <= t <= 13/4.
// See replay_high.md for the proof, build command and output labels.
// Compile with assertions and signed integer overflow and undefined behavior traps.
#ifdef NDEBUG
#error Assertions required
#endif
#include <algorithm>
#include <array>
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
struct Profile{I c,slope,knot;}; // c=c0+slope*(min(t,knot)-1)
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
    // Outward atanh series for 1<=t<=13/4. v<=9/17.
    assert(t>=S && 4*t<=13*S);
    I v=lo(W(t-S)*LOG,t+S),V=hi(W(t-S)*LOG,t+S);
    I q=lo(W(v)*v,LOG),Q=hi(W(V)*V,LOG);
    I l=0,r=0;
    for(int i=1;i<=51;i+=2){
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
    I a=hi(7*SS,7*S-t);
    for(int j=6;j>=2;--j)a=S+hi(W(a)*t,S*j);
    return a;
}
struct End{
    I y,Y,F,f,eta,P,g,G,gy,Gy,s,u;
};
static End endpoint(I t,Profile p,bool left){
    // f is upper F. s,u bound log(y). g,G are lower log(t)/(y-1), F log(t).
    I y=S,Y=S;
    for(int i=0;i<12;i++){y=ml(y,t);Y=mh(Y,t);}
    I d=min(t,p.knot)-S;
    I c=p.c+ml(p.slope,d),C=p.c+mh(p.slope,d);
    I F=ml(c,t),f=mh(C,t);
    I eta=(t<p.knot || (t==p.knot && !left)) ? S+hi(W(t)*p.slope,c) : S;
    if(t==S)return {S,S,F,f,eta,6*S,S/12,0,F/12,hi(f,12),0,0};
    auto [l,h]=logarithm(t);
    I s=lo(W(12)*S*l,LOG),u=hi(W(12)*S*h,LOG);
    I P=min(12*S,hi(W(12)*S*y,y-S)-lo(W(S)*LOG,h));
    I g=lo(SS*l,W(LOG)*(Y-S));
    I G=lo(W(F)*l,LOG);
    I gy=lo(W(F)*l*y,W(LOG)*(Y-S));
    I Gy=hi(W(f)*h*Y,W(LOG)*(y-S));
    return {y,Y,F,f,eta,P,g,G,gy,Gy,s,u};
}
struct Pair{End a,b;};
static Pair points(Range t,Profile p){
    static unordered_map<uint64_t,Pair> memo;
    static Profile prev{-1,-1,-1};
    if(prev.c!=p.c || prev.slope!=p.slope || prev.knot!=p.knot){
        memo.clear();
        prev=p;
    }
    uint64_t key=(uint64_t(t.l)<<30)+t.r;
    if(auto it=memo.find(key);it!=memo.end())return it->second;
    assert(t.r<=p.knot || t.l>=p.knot);
    return memo[key]={endpoint(t.l,p,true),endpoint(t.r,p,false)};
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
    I F,G,gyl,gyh,y,Y,upperlog;
    I D,Z;
};

static int test(Box box,Profile profile,State &out){
    auto [xx,ww,tt,ga]=box;
    assert(0<=ga.l && ga.l<ga.r && ga.r<=S);
    auto [X,U]=xx;auto [w,V]=ww;auto [a,b]=ga;
    auto [l,r]=points(tt,profile);
    I y=l.y,Y=r.Y,eta=max(l.eta,r.eta);
    I P=r.P-6*a-lo(W(60)*a*a*l.s,60*SS+W(mh(a,r.u))*mh(a,r.u));
    P=max(eta,P);
    I F=l.F;
    I z=ml(ml(F,r.g),phi_lower(ml(a,r.s)));
    I m=phi_lower(ml(a,l.s));
    I G=ml(l.G,m),gyl=ml(l.gy,m);
    I x=S-U,u=S-X;
    I width=max({U-X,V-w,tt.r-tt.l});
    int n=width>S/32?16:width>S/96?32:width>S/240?64:width>S/640?128:256;
    I i1=chord(X,V,n).a;
    auto [i10,i2]=chord(X,w,n);
    auto [d1,d2]=derivatives(X,w);
    // p and p0 are upper bounds on A-1 at the upper and lower x endpoints.
    I p=hi(W(eta)*i1+W(P-eta)*i2,S)-lo(W(z)*(S-V),V)-S;
    if(p<=0)return 1;
    // Use interpolation of I1 in w and concavity of I2 in x(1-w).
    I left=ml(eta,i1-i10)+lo(W(z)*(V-w)*S,W(V)*V);
    I right=ml(ml(ml(P-eta,d2),x),V-w);
    p-=min(left,right);
    if(p<=0)return 1;
    I slope=ml(eta,d1)+ml(ml(P-eta,d2),S-w);
    I p0=max(I(0),p-ml(slope,U-X));
    I L=S+p0+G;
    I E=lo(W(F)*SS,W(12)*U*V);
    I gain=X?min(bonus(L,E,a),bonus(L,hi(W(F)*SS,W(12)*X*V),a)):0;
    I Q=lo(W(F)*S,3*V);
    if(cubic(x,u,p,p0,G,Q,gain))return 2;
    if(!x || !E)return 0;
    // Bound (A-1)/x from both endpoints of the affine interpolant.
    I v=max(dh(p0,x),dh(p,u));
    I B=lo(W(G)*SS,W(U)*V);
    I C=B<L?B+dl(L-B,Y):L;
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
    D=max(D,Z);
    if(!w || V>=S || !X || !gyl || b>S/4 || !Z)return 0;
    I e=phi_upper(mh(b,r.u));
    I gyh=mh(r.Gy,e);
    out={F,G,gyl,gyh,y,Y,r.u,D,Z};
    return 4;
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
static I expm1lower(I x){
    assert(x>=0);
    return ml(x,phi_lower(x));
}
static I expupper(I v){
    assert(v>=0 && v<7*S);
    return S+mh(v,phi_upper(v));
}
static I factor(I s,I q,I g){
    // Lower bound on exp(s)(1-g*q*s)^(1/g) for q>=1.
    I b=mh(q,s),u=mh(g,b);
    if(u>=S)return 0;
    I v=dh(u,2*S-u),w=mh(v,v);
    if(w>=S)return 0;
    I a=hi(SS,9*(S-w));
    for(int j=7;j>=1;j-=2)a=hi(S,j)+mh(w,a);
    I l=hi(2*W(b)*a,2*S-u)-s;
    assert(l>=0);
    if(l>=16*S)return 0;
    I z=dl(S,expupper(hi(l,4)));
    z=ml(z,z);
    return ml(z,z);
}
struct Den{
    I q,Q,g,D,Z,Y;
    bool strong;
    // The strong mode certifies y_s>=y, the weak mode y_s>=1.
    I operator()(I s) const {
        if(s>24*S)return 0;
        I b=ml(strong&&Z>=S?D:Z,factor(s,q,g));
        if(!strong || D<S || Z>=S)return b;
        I u=mh(g,s);
        I c=D-mh(u,max(Y,D));
        if(c<=0)return b;
        // Endpoints of the concave perspective at d=gamma and d=1.
        I m=ml(c,S+expm1lower(ml(g,s)));
        return max(b,min(m,ml(D,factor(s,Q,g))));
    }
};
static I ratioQ(I Ylog,I D,I b){
    if(D>=S)return expupper(mh(b,max(I(0),Ylog-loglow(D))));
    return dh(expupper(mh(b,Ylog)),D);
}
struct Mass{
    I X,U,y,Y,r,R,u,h0,lower;
    Den E;
    // r,R enclose (lambda/y) X. The exact 1/H_0 has upper bound u.
    I growth(I v) const {
        I d=ml(lower,v);
        return expm1lower(loglow(S+d)/11);
    }
    // Upper bound on x_s at J. Replace exp(as) by 1+delta first.
    I mx(I delta,I J) const {
        I a=mh(S+delta,J);
        I b=a-delta;
        I d=dh(b,b>=0?y:Y)-ml(S+delta,J)/12;
        I t=b+dh(d,d>=0?r:R);
        return S+mh((t<S?X:U),t-S);
    }
    I slope(I delta) const {
        I a=dh(S,y)-S/12;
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
    bool run(I N) const {
        I sv=0,J=0,delta=0;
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
            I ds=hi(11*SS,10*N*h);
            if(prev<S && h>step/2)ds=min(ds,hi(11*SS,10*N*(h+ml(S-prev,step)/3)));
            if(ds>24*S)return false;
            bool ok=false;
            for(int count=0;count<6;count++){
                I bound=E(sv+ds);
                if(bound<=0)return false;
                I den=10*N*bound;
                I z=dh(11*B,den);
                if(z>=3*S)return false;
                // Comparison solution at step end for J-J_start.
                I d=hi(W(11)*M*S*(6*S+z),W(den)*(6*S-2*z));
                I H=h+step-d;
                if(H<=0 || !valid(next,v+step,J+d))return false;
                I need=hi(W(11)*SS*(h+H),W(20)*N*h*H);
                if(need<ds){
                    sv+=need;
                    J+=d;
                    delta=next;
                    prev=mh(d,N*S);
                    ok=true;
                    break;
                }
                ds=need+1+max(I(1),(need-ds)/3);
                if(ds>24*S)return false;
            }
            if(!ok)return false;
        }
        return true;
    }
};
static int history(Box box,const State& p,I N){
    auto [X,U]=box.X;auto [w,V]=box.w;
    I b=box.g.r;
    I r=lo(SS*w,W(S-w)*p.gyh);
    I R=hi(SS*V,W(S-V)*p.gyl);
    I K=R+dh(S,p.y),k=r+dl(S,p.Y);
    if(12*K<=S)return 4;
    if(r<S/10000 || K>100*S || p.Z<=S/10000 || p.D>80*S)return 0;
    I u=12*K-S;
    I h0=dl(S,u);
    I lower=max(I(0),(k>=S?12:11)*k-S);
    Den E{ratioQ(p.upperlog,p.Z,b),ratioQ(p.upperlog,p.D,b),b,p.D,p.Z,p.Y,true};
    Mass m{X,U,p.y,p.Y,r,R,u,h0,lower,E};
    if(m.run(N))return 5;
    if(p.D>p.Z && p.y>S){
        m.E.strong=false;
        if(m.run(N))return 6;
    }
    return 0;
}

constexpr I SCALE=S/1000;
struct Parameters{I alpha,gamma,c,slope,knot;};
static Parameters profiles[]={
    {0,25,4000,0,1050},
    {25,45,4400,0,1050},
    {45,65,4850,1000,1050},
    {65,85,5100,2000,1050},
    {85,200,5250,3000,1050},
    {200,1000,5250,3000,1050}
};
static Box initial(int j,int a,int b){
    auto r=profiles[j];
    return {{0,S},{0,S},{a*SCALE,b*SCALE},{r.alpha*SCALE,r.gamma*SCALE}};
}
static Profile profile(int j){
    auto r=profiles[j];
    return {r.c*SCALE,r.slope*SCALE,r.knot*SCALE};
}
static bool run(int j,int a,int b,I budget){
    Box init=initial(j,a,b);
    Profile p=profile(j);
    vector<Box> stack{init};
    I cuts[7]={},leaves=0;
    W volume=0;
    while(!stack.empty()){
        auto z=stack.back();
        stack.pop_back();
        I dx=z.X.r-z.X.l,dw=z.w.r-z.w.l,dt=z.t.r-z.t.l,dg=z.g.r-z.g.l;
        I spatial=max({dx,dw,hi(W(2)*S*dt,z.t.l)});
        I score=max(spatial,z.g.l>=S/5?0LL:2*dg);
        State data;
        int code=test(z,p,data);
        if(code==4){
            I n=spatial>S/28?8:spatial>S/60?16:spatial>S/120?32:
                spatial>S/250?64:spatial>S/600?128:256;
            code=spatial>S/8?0:history(z,data,n);
        }
        if(code){
            ++cuts[code];
            leaves++;
            volume+=W(dx)*dw*dt*dg;
            continue;
        }
        if(leaves>budget || score<500){
            printf("profile %d t %d %d, failed after %lld leaves\n",j,a,b,leaves);
            for(auto [l,r]:{z.X,z.w,z.t,z.g})printf("[%lld,%lld] ",l,r);
            printf("\n");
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
    for(int i=1;i<=6;i++)printf(" %lld",cuts[i]);
    printf(" total %lld\n",leaves);
    fflush(stdout);
    return true;
}
int main(){
    constexpr int grid[]={1000,1050,1100,1150,1200,1275,1400,1600,2000,2500,3250};
    static_assert(S%1000==0 && S%256==0);
    assert(profiles[0].alpha==0 && profiles[5].gamma==1000);
    for(int j=0;j<6;j++){
        if(j)assert(profiles[j].alpha==profiles[j-1].gamma);
        assert(profiles[j].knot==1050 && profiles[j].c>=4000 && profiles[j].slope>=0);
        for(int i=0;i<10;i++){
            assert(grid[i]<grid[i+1]);
            if(!run(j,grid[i],grid[i+1],200000))return 1;
        }
    }
    return 0;
}
