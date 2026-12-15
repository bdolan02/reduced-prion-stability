// Local first-return charts for the two branches of Gabriel's ODE.
// Coordinates from Taprooted. The pinned periodic-fold and first-loss interval
// headers are from bdolan02. AI-assisted by OpenAI Codex (GPT-6).
#include "section.hpp"
using central::M;
using central::dec;
using central::inside;
using central::hull;
using central::state_bounds;
using std::cout;
using std::endl;
using std::to_string;
using Jet=J<M,3>;
using Flow=V<Jet>;
struct Chart{
    bool saddle;
    M H,y,k,q,t;
    I h,v,hOut,vOut;
    array<M,10> pred;
    M time(const M& u,const M& w)const{
        auto &a=pred;
        return a[0]+a[1]*t+a[2]*t*t+(a[3]+a[4]*t)*u+(a[5]+a[6]*t)*w
            +a[7]*u*u+a[8]*u*w+a[9]*w*w;
    }
};
struct Span{
    array<long,24> src;
    array<long,20> pt;
    I load(int j)const{return I(src.at(j))/1000000000;}
    Chart make(bool saddle)const{
        const int i=saddle?12:2;
        Chart r{};
        r.saddle=saddle;
        auto b=[&](int j){return M(load(i+j));};
        r.t=M::variable(2,I(1));
        r.q=(M(load(0)+load(1))+M(load(1)-load(0))*r.t)/2;
        auto c=[&](int j){return b(j)+b(j+1)*r.t+b(j+2)*r.t*r.t;};
        r.H=c(0);r.y=c(3);r.k=b(6)+b(7)*r.t;
        r.h=load(i+8);r.v=load(i+9);
        r.hOut=saddle?load(22):r.h;
        r.vOut=saddle?load(23):r.v;
        check(r.h.l>0&&r.v.l>0&&(!saddle||(r.hOut.l>r.h.u&&r.vOut.u<r.v.l)),"radii");
        for(int j=0;j<10;j++)r.pred[j]=M(I(pt[(saddle?10:0)+j])/1000000000);
        return r;
    }
};
I join(const I&a,const I&b){return {std::min(a.l,b.l),std::max(a.u,b.u)};}
// Restrict normalized u to an endpoint or midpoint. Optionally set v=0.
I restrict_u(const M& p,int sign,bool origin=false){
    check(-1<=sign&&sign<=1,"restriction");
    M f;
    f.e=p.e;
    for(int j=0;j<passage::N;j++){
        const auto mon=passage::powers[j];
        if((!sign&&mon.i)||(origin&&mon.j))continue;
        const int id=passage::index(mon.d-mon.i,0,mon.j);
        f.c[id]+=(mon.i%2?sign:1)*p.c[j];
    }
    return f.range();
}
I absolute_upper(const I& a){
    mpz_class u=magnitude(a).u;
    return I(u,u);
}
struct Summary{
    I P,V,A,B,C,D,T,bracket,left,right,origin;
    bool seen=false,lSeen=false,rSeen=false,center=false;
    void add(const M& p,const M& v,const M& a,const M& b,const M& c,const M& d,
             const I&t,const I&eps,int j,int n){
        auto put=[](bool was,I& en,const I& value){en=was?join(en,value):value;};
        put(seen,P,p.range());put(seen,V,v.range());
        put(seen,A,a.range());put(seen,B,b.range());
        put(seen,C,c.range());put(seen,D,d.range());
        put(seen,T,t);put(seen,bracket,eps);seen=true;
        if(!j){left=restrict_u(p,-1);lSeen=true;}
        if(j==n-1){right=restrict_u(p,1);rSeen=true;}
        if(j==n/2){origin=restrict_u(p,n-2*j-1,true);center=true;}
    }
    void require(const Chart& a)const{
        check(seen&&lSeen&&rSeen&&center,"missing tile");
        check(magnitude(P).u<a.hOut.l,"P");
        check(magnitude(V).u<a.vOut.l,"V");
        if(a.saddle)check(left.u< -a.h.u&&right.l>a.h.u,"saddle faces");

        // Choose a weight z in max(|u|,|v|/z). The comparisons below
        // validate the weight directly against the hull of all derivatives.
        const I x=a.saddle?I(A.l,A.l):absolute_upper(A);
        const I b=absolute_upper(B),c=absolute_upper(C),d=absolute_upper(D);
        const I horizontal=dec(a.saddle?"1.001":".997");
        const I vertical=dec(a.saddle?".9":".997");
        const I gap=a.saddle?x-horizontal:horizontal-x;
        check(gap.l>0&&b.l>0&&(vertical-d).l>0,"rate");
        const I z=(gap/b+c/(vertical-d))/2;
        inside(z,".01",".3","weight");
        if(a.saddle){
            check((x-b*z).l>dec("1.005").u&&
                  (c+d*z).u<(dec(".8")*z).l,"saddle cone");
        }else{
            check((x+b*z).u<dec(".995").l&&
                  (c+d*z).u<(dec(".995")*z).l,"contraction");
        }

        // A common interior bound for overlap at the slab endpoints.
        const I k=a.saddle?x-I(1):I(1)-x;
        const I fixed=(absolute_upper(origin)+b*absolute_upper(V))/k;
        check(fixed.u<(a.h*dec(".93")).l&&magnitude(V).u<(a.v*dec(".93")).l,"fixed point");
        cout<<(a.saddle?"S":"A")<<" T "<<fmt(T,8)<<" eps "<<fmt(bracket,10)
            <<" P "<<fmt(P,10)<<" V "<<fmt(V,10)<<" Pu "<<fmt(A,9)<<" Pv "<<fmt(B,9)
            <<" Vu "<<fmt(C,9)<<" Vv "<<fmt(D,9)<<" z "<<fmt(z,9)
            <<" fixedU "<<fmt(fixed,10);
        if(a.saddle)cout<<" faces "<<fmt(left,9)<<" "<<fmt(right,9);
        cout<<endl;
    }
};
Flow crossing(Flow z,const M& q,const M& L,int panels,int order,I& T,I& eps){
    const Jet g=Jet(q)/40000;
    const J<I,3> gi=J<I,3>(q.range())/40000;
    const M h=L/panels;
    const I hi=h.range();
    check(gi[0].l>0&&hi.l>0,"parameter or step");
    bool initial=true,late=false;
    for(int j=0;j<panels;++j){
        try{
            const auto region=tube(hull(z),gi,hi);
            state_bounds(region);
            const I& x=region[0][0];
            const I& H=region[1][0];
            if(j==0)check(H.u<0,"initial");
            if(H.u>=0)initial=false;
            if(!initial&&x.l<=-I::scale&&x.u>=-I::scale&&H.l<=0)late=true;
            if(late) check(H.u<0,"intervening mark");
            const auto err=series(region,gi,hi,order,true);
            z=series(z,g,h,order-1,false);
            for(int i=0;i<3;++i)for(int k=0;k<3;++k)z[i][k]+=M(err[i][k]);
        }catch(const std::exception&e){throw runtime_error("panel "+to_string(j)+" "+e.what());}
    }
    check(!initial,"never left descending part");
    const auto end=hull(z);
    auto box=end;
    const auto fend=field(end,gi);
    check(fend[0][0].u<0,"overrun");
    I e=I(2)*magnitude(end[0][0]+I(1))/(-fend[0][0])+dec(".0000000001");
    eps=I(e.u,e.u);
    check(eps.l>0&&eps.u<hi.l,"slab width "+fmt(eps,8));
    I span(-eps.u,eps.u);
    T=L.range()+span;
    inside(T,"11","16","T");
    for(int n=0;n<24;++n){
        const auto f=field(box,gi);
        bool ok=true;
        Z<3> next;
        for(int i=0;i<3;++i)for(int k=0;k<3;++k){
            I t=end[i][k]+span*f[i][k];
            if(t.l<=box[i][k].l||t.u>=box[i][k].u)ok=false;
            mpz_class pad=((t.u-t.l)>>3)+16;
            next[i][k]=I(t.l-pad,t.u+pad);
        }
        if(ok){
            state_bounds(box);
            check(box[1][0].u<0&&f[0][0].u<0,"final orientation");
            I margin=-eps*f[0][0]-magnitude(end[0][0]+I(1));
            check(margin.l>0,"time bracket");
            // At the crossing T, the mean value theorem encloses T-L
            // using the field on the entire final slab.
            M delta=-(z[0][0]+M(1))*M(f[0][0].inv());
            for(int i=0;i<3;++i)for(int k=0;k<3;++k)z[i][k]+=delta*M(f[i][k]);
            z[0][0]=M(-1);
            return z;
        }
        box=next;
    }
    throw runtime_error("final slab");
}
void tile(const Chart& a,int j,int n,Summary& b){
    M u=M(a.h*I(2*j+1-n)/n)+M::variable(0,a.h/n);
    M v=M::variable(1,a.v);
    M L=a.time(u,v);
    Flow z{Jet(-1),Jet(a.H+u),Jet(a.y+a.k*u+v)};
    z[1][1]=M(1);z[2][1]=a.k;z[2][2]=M(1);
    I T,eps;
    z=crossing(z,a.q,L,212,21,T,eps);
    const auto f=field(z,Jet(a.q)/40000);
    // The fixed-time columns still carry their original x derivatives.
    auto project=[&](int i,int k){return z[i][k]-f[i][0]*z[0][k]/f[0][0];};
    const M P=z[1][0]-a.H,V1=z[2][0]-a.y-a.k*P;
    const M Pu=project(1,1),Pv=project(1,2);
    const M Vu=project(2,1)-a.k*Pu,Vv=project(2,2)-a.k*Pv;
    b.add(P,V1,Pu,Pv,Vu,Vv,T,eps,j,n);
}
I verify(const Chart& a,int n){
    Summary b;
    for(int j=0;j<n;j++)tile(a,j,n,b);
    b.require(a);
    return b.T;
}
int main(){
    try{
        static_assert(sizeof(long)>=8);
        Span s;
        auto get=[](long& v){
            check(bool(std::cin>>v)&&-100000000000L<v&&v<100000000000L,"input");
        };
        for(auto& v:s.src)get(v);
        for(auto& v:s.pt)get(v);
        string extra;
        check(!(std::cin>>extra)&&std::cin.eof(),"trailing input");
        check(s.src[0]<s.src[1],"parameter order");
        const Chart A=s.make(false),S=s.make(true);
        check((S.H-A.H).range().l>(S.h+A.h).u,"disjoint");
        cout<<"q in billionths "<<s.src[0]<<" "<<s.src[1]<<endl;
        // One wider-parameter slab needs finer control on the attracting rectangle.
        const int n=s.src[0]==36000000000L?4:2;
        const I TA=verify(A,n);
        const I TS=verify(S,1);
        inside(TA,"12.17","15.21","A duration");
        inside(TS,"11.55","14.65","S duration");
        check((TA-TS).l>dec(".14").u,"time separation");
        return 0;
    }catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 1;}
}
