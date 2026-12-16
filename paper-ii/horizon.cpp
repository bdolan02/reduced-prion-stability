// Uniform finite observation horizon over launch phase and relative V gap.
// Uses two formal variables in the published Taylor model.
#include "critical.hpp"
#include "model3.hpp"
#include <iomanip>
namespace horizons {
using namespace phase;
using M=passage::M;
template<int D>using Y=V<J<M,D>>;
template<int D> Z<D> ranges(const Y<D>&y){
    Z<D> z;for(int i=0;i<3;i++)for(int j=0;j<D;j++)z[i][j]=y[i][j].range();
    return z;
}
template<int D> Y<D> mstep(const Y<D>&z,const Z<D>&tube,const M&h,int order){
    auto u=series(z,J<M,D>(M(1)/640),h,order-1,false);
    auto a=series(tube,gammaj<D>(),h.range(),order,true);
    for(int i=0;i<3;i++)for(int j=0;j<D;j++)u[i][j]+=M(a[i][j]);
    return u;
}
I scaled(Z128 x){mpz_class t=wide(x)<<(I::P-80);return I(t,t);}
M integrateGap(const M&d){
    // Integrate the full derivative model from 0 to the signed gap variable.
    M r;
    for(int a=0;a<passage::N;a++){
        auto [k,i,j]=passage::powers[a];
        if(k==passage::K)r.e+=abs128(d.c[a]);
        else{
            r.c[passage::index(k+1,i,j+1)]=d.c[a]/(j+1);
            ++r.e;
        }
    }
    r.e+=d.e;r.guard();return r;
}
I oddBound(const M&x){
    Z128 v=x.e;
    for(int a=0;a<passage::N;a++)if(passage::powers[a].j%2==1)v+=abs128(x.c[a]);
    return scaled(2*v);
}
Y<1> aligned(const B&c,const I&rad,I&early){
    M d=M::variable(0,rad),v=M::variable(1,I(1));
    Y<1> s;
    for(int i=0;i<3;i++)s[i][0]=M(c[i]);
    auto a=mstep(s,symtube(ranges(s),d.range()),d,24);
    M eps=(M(8192)+M(64)*a[1][0]-scalar_exp(a[0][0])/2)*M(tiny(first::decade))/128;
    Y<2> q;
    for(int i=0;i<3;i++)q[i][0]=a[i][0];
    q[1][0]+=v*eps;q[1][1]=M(1);
    auto reg=symtube(ranges(q),d.range());
    early=I(2)*mag(eps.range())*mag(reg[2][1]);
    auto r=mstep(q,reg,-d,24);
    for(int i=0;i<3;i++)s[i][0]+=integrateGap(eps*r[i][1]);
    return s;
}
A midmat(const A&a){
    A b;
    for(int i=0;i<3;i++)for(int j=0;j<3;j++)b[i][j]=midpoint(a[i][j]);
    return b;
}
struct Errors{
    using Row=V<mpz_class>;
    vector<Row> rows;
    B radius{};
    void store(Y<1>&z,const A&j){
        A c=midmat(j),change=err(j,c);
        B cost=mul(change,radius);
        Row r{};
        for(int i=0;i<3;i++){
            auto&v=z[i][0];v.guard();
            r[i]=scaled(v.e).u+cost[i].u+static_cast<unsigned long>(rows.size());v.e=0;
            radius[i]=I(r[i],r[i]);
        }
        for(auto&g:rows){
            Row b{};
            for(int i=0;i<3;i++){
                for(int k=0;k<3;k++)b[i]+=c[i][k].l*g[k];
                b[i]>>=I::P;
                mpz_class u=abs(b[i]);radius[i]+=I(u,u);
            }
            g=std::move(b);
        }
        for(int i=0;i<3;i++){Row u{};u[i]=r[i];rows.push_back(u);}
    }
};
struct Tracking{
    Y<1> z;
    Errors error;
    Z<4> jet;
    B old{},curr{},lift{};
    I curvature;
    I early;
    explicit Tracking(const B&c,const I&rad){
        z=aligned(c,rad,early);error.store(z,eye());begin();
    }
    void begin(){
        jet=init<4>(val(ranges(z))+box(error.radius));curr=delta(error.radius);lift=error.radius;
    }
    B delta(const B&r){
        B d;for(int i=0;i<3;i++)d[i]=oddBound(z[i][0])+I(2)*r[i];
        return d;
    }
    I panel(const I&h,int ord=19){
        old=curr;
        auto reg=tube(jet,gammaj<4>(),h);
        B region=val(reg);
        Z<1> cover=init<1>(region);
        z=mstep(z,cover,M(h),ord);
        jet=step(jet,reg,h,12);
        B r=mul(ab(jac(jet)),error.radius);
        auto dep=val(ranges(z))+box(r);
        for(int i=0;i<3;i++)jet[i][0]=intersect(jet[i][0],dep[i]);
        curr=delta(r);lift=r;
        // The discrepancy on the whole panel is bounded by its endpoints
        // plus the linear interpolation error h^2 sup |(delta y)''| / 8.
        auto f=rhs(region);I W=scalar_exp((region[0]-region[2])/640);
        I acc=W*(f[0]-f[2])/5;
        I accel=I(acc.u-acc.l,acc.u-acc.l);
        // Tighten with a box on accumulated component differences.
        auto J=ab(linear(region));
        B b=old;
        for(int it=0;it<12;it++){
            B next=old+h*mul(J,b);
            bool ok=true;
            for(int i=0;i<3;i++)if(next[i].u>=b[i].l)ok=false;
            if(ok){
                B df=mul(J,b);
                I bound=W*(df[0]+df[2]+mag(f[0]-f[2])*(b[0]+b[2])/640)/5;
                if(bound.u<accel.u)accel=bound;
                break;
            }
            b=I(5)*next;
            for(auto&v:b)v=v/4+tiny(24);
        }
        curvature=h*h*accel/8;
        return maxup(old[2],curr[2])+curvature;
    }
    void close(){error.store(z,jac(jet));begin();}
};
B reference(const Orbit&o,const I&t){
    auto z=init<1>(o.s);int n=1+int(mpz_class(t.u*32/I::scale).get_si());
    for(int i=0;i<n;i++)z=step(z,t/n,29);
    return val(z);
}
using Poly=array<I,5>;
// y(v) - y(-v) = v * (p(u) + v^2 q(u)) + interval error. Here
// u is normalized phase, v in [-1,1] is the signed normalized gap.
struct End{
    array<Poly,2> p{}; // p and p+q
    I error;
    explicit End(const Tracking&z){
        const M&x=z.z[2][0];
        for(int a=0;a<passage::N;a++)if(x.c[a]){
            auto [k,i,j]=passage::powers[a];
            check(k==i+j,"unused axis");
            if(j%2==0)continue;
            if(j==1)p[0][i]+=scaled(2*x.c[a]);
            p[1][i]+=scaled(2*x.c[a]);
        }
        error=I(2)*(z.lift[2]+scaled(x.e));
    }
};
I over(const Poly&p,const I&u,const I&cap,int depth=0){
    I v;
    for(int i=4;i>=0;--i)v=p[i]+u*v;
    if(mag(v).u<cap.l||depth>=11)return mag(v);
    // Stop on a subinterval certainly above cap. The enclosing cell
    // will be rejected unless all three tests meet the target.
    if(v.l>cap.u||v.u< -cap.u)return mag(v);
    auto m=midpoint(u);
    return maxup(over(p,I(u.l,m.u),cap,depth+1),over(p,I(m.l,u.u),cap,depth+1));
}
I clipped(const End&a,const End&b,I t,I h,I rad,I target,I curv,const I&limit,I vcap=I(1)){
    I alpha=(target-t)/h,beta=rad/h;
    I u0=(t-target)/rad,u1=(t+h-target)/rad;
    I pad=maxup(a.error,b.error)+curv;
    I cap=(limit-pad)/vcap,m;
    // At fixed u the line segment between the y differences is affine
    // in local time. Its maximum absolute value occurs at a retained end.
    mpz_class lo=std::max(mpz_class(-I::scale),u0.l);
    mpz_class hi=std::min(I::scale,u1.u);
    if(lo>I::scale)return I(0);
    for(int i=0;i<2;i++){
        m=maxup(m,over(a.p[i],I(lo,I::scale),cap));
        if(u1.l<=I::scale)m=maxup(m,over(b.p[i],I(std::max(mpz_class(-I::scale),u1.l),I::scale),cap));
        if(lo<=hi){
            Poly p=a.p[i];
            for(int k=0;k<=3;k++){
                I step=b.p[i][k]-a.p[i][k];
                p[k]+=alpha*step;p[k+1]+=beta*step;
            }
            m=maxup(m,over(p,I(lo,hi),cap));
        }
    }
    return vcap*m+pad;
}
const I contact=dec(".00995033085316808"),earlycap=dec(".00099950033308");
struct Cover{
    Orbit o;
    I T,last;int n,block,accepted=0,retained=0;
    I max0,max1;
    explicit Cover(const string&path):o(path),T(first::high/128),last(o.L*I(3)/2),n(first::decade==6?256:242),block(first::decade==6?8:12){
        first::check_interface();
        check(n>=200&&n<=1024&&block>=1&&block<=24&&T.l>last.u,"input");
        check(scalar_exp(earlycap).u<dec("1.001").l&&scalar_exp(contact).u<dec("1.01").l,"levels");
    }
    void cell(int j,int den){
        I a=o.L*I(2*j+1)/(2*den),rad=o.L/(2*den);
        bool local=(mag(I(128)*a-first::c)+I(128)*rad).u<first::radius.l;
        Tracking q(reference(o,a),rad);I m0=q.early,m=q.early;
        I t;int count=0,clips=0;
        check((first::low/128).l>(last+I(2)*rad).u,"horizon before early cutoff");
        check(q.early.u<earlycap.l,"early");
        while(t.l<(T+rad).u){
            bool fine=t.u>=(T-rad-I(14)/128).l;
            I h=o.L/(fine?32*n:n);
            End start(q);
            I val=q.panel(h);
            if(val.u>=contact.l){
                if(local){
                    // The only untested box is covered by earliest.cpp.
                    auto e=End(q);
                    I r=clipped(start,e,t,h,rad,first::low/128,q.curvature,contact);
                    I s=clipped(start,e,t,h,rad,T,q.curvature,contact,I(1)-first::rv);
                    val=maxup(r,s);
                }else val=clipped(start,End(q),t,h,rad,T,q.curvature,contact);
                clips++;
            }
            if(t.l<=(last+rad).u){
                m0=maxup(m0,val);
                if(m0.u>=earlycap.l)throw runtime_error("early "+fmt(m0,11)+" t "+fmt(t*I(128),2));
            }
            m=maxup(m,val);
            if(m.u>=contact.l)throw runtime_error("late "+fmt(m,11)+" t "+fmt(t*I(128),3)+" err "+fmt(q.lift[2],12)+" interpolation "+fmt(q.curvature,12));
            t+=h;
            if(++count%block==0)q.close();
            check(count<10000,"panel count");
        }
        cout<<"PASS cell "<<j<<" / "<<den<<" center "<<fmt(I(128)*a,3)
            <<(local?" local":" full")<<" bounds "<<fmt(m0,10)<<" "<<fmt(m,11)<<" panels "<<count<<" clipped "<<clips<<endl;
        max0=maxup(max0,m0);max1=maxup(max1,m);++accepted;if(local)++retained;
    }
    void divide(int j,int den,int depth){
        try{cell(j,den);}
        catch(const runtime_error&e){
            cout<<"split "<<j<<" / "<<den<<" "<<e.what()<<endl;
            if(depth<=0)throw;
            divide(2*j,2*den,depth-1);divide(2*j+1,2*den,depth-1);
        }
    }
};
}
int main(int argc,char**argv){
    using namespace phase;
    try{
        check(argc==2||argc==4,"usage: horizon return.txt [first past]");
        horizons::Cover p(argv[1]);
        int den=first::startGrid,lo=argc>2?std::stoi(argv[2]):0,past=argc>2?std::stoi(argv[3]):den;
        check(lo>=0&&lo<past&&past<=den,"grid range");
        cout<<"cutoffs "<<first::lowText<<" all and "<<first::highText<<" except critical box"<<endl;
        for(int j=lo;j<past;j++)p.divide(j,den,9);
        cout<<"PASS "<<(lo==0&&past==den?"whole cycle":"partial arc")<<" cells "<<p.accepted<<" local "<<p.retained
            <<" turn1.5 "<<fmt(p.max0,10)<<" time "<<fmt(p.T*I(128),9)<<" max "<<fmt(p.max1,12)<<endl;
    }catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<endl;return 1;}
}
