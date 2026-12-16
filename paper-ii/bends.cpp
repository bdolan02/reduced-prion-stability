// Paper II verification. Brandon R. Dolan and OpenAI Codex (GPT-6).
// Curvature of the marked stable graph, and finite phase thresholds.
#include "claims.hpp"
#include "model3.hpp"
namespace phase {
using M=passage::M;
using Y=V<J<M,10>>;
using T=V<A>;
struct Jet{
    B z; A j; T q;
    explicit Jet(const Z<10>&u):z(val(u)),j(jac(u)){
        for(int i=0;i<3;i++){
            int k=4;
            for(int a=0;a<3;a++)for(int b=a;b<3;b++)q[i][a][b]=q[i][b][a]=u[i][k++];
        }
    }
    B quad(const B&v)const{
        B a;
        for(int i=0;i<3;i++)a[i]=dot(v,mul(q[i],v));
        return a;
    }
};
struct Hit{
    Jet j;
    B f;
    A df;
    explicit Hit(const Z<10>&u):j(u),f(rhs(j.z)),df(linear(j.z)){
        inner(f[0],"-9","-7","mark");
    }
    B proj(const B&v)const{return v-(v[0]/f[0])*f;}
    B d(const B&v)const{return proj(mul(j.j,v));}
    B dd(const B&v)const{
        B a=mul(j.j,v);I tau=-a[0]/f[0];
        return proj(j.quad(v)+tau*mul(df,I(2)*a+tau*f));
    }
};
Z<10> ranges(const Y&u){
    Z<10> r;
    for(int i=0;i<3;i++)for(int k=0;k<10;k++)r[i][k]=u[i][k].range();
    return r;
}
Y initM(const B&b){
    Y y;for(int i=0;i<3;i++)y[i][0]=M(b[i]);
    return y;
}
Y seg(const Y&u,const Z<10>&b,const M&h,int ord){
    auto z=series(u,J<M,10>(M(1)/640),h,ord-1,false);
    auto tail=series(b,gammaj<10>(),h.range(),ord,true);
    for(int i=0;i<3;i++)for(int k=0;k<10;k++)z[i][k]+=M(tail[i][k]);
    return z;
}
Z<10> runM(Y z,const M&L,int n){
    M h=L/n;
    I span=h.range();
    check(span.l>0,"duration");
    constexpr int order=24;
    cout<<"Taylor patch panels "<<n<<" order "<<order<<" time "<<fmt(L.range(),12)<<endl;
    for(int i=0;i<n;i++){
        auto b=tube(ranges(z),gammaj<10>(),span);
        z=seg(z,b,h,order);
    }
    auto r=ranges(z);I dt;
    auto end=project(r,dec(".0002"),&dt);
    cout<<"projection dx "<<fmt(r[0][0]+I(1),13)<<" dt "<<fmt(dt,13)<<endl;
    small(dt,".00002","corrector");
    return end;
}
template<int D> Z<D> runI(Z<D> z,const I&L,int n){
    I h=L/n;
    for(int i=0;i<n;i++)z=step(z,h,34);
    return z;
}
const I rad=dec(".000010");
struct Proof{
    Orbit o;
    Z<10> full;
    Linear l;
    I curvature,cy;
    explicit Proof(const string&path):o(path),full(runI(init<10>(o.s),o.L,512)),l(o,jac(full)){
        // periodicity is certified by the seed test
        for(int i=0;i<3;i++)full[i][0]=intersect(full[i][0],o.s[i]);
        l.print();Hit g(full);B E{I(0),l.q,I(1)};
        B dd=g.dd(E);curvature=(dd[1]-l.q*dd[2])/(l.mu*l.mu-l.lambda);
        cout<<"section h''(ys) "<<fmt(curvature,17)<<endl;
        inner(curvature,".41629",".41630","curvature at mark");
    }
    void graph(){
        Y z=initM(o.s);
        M q(l.q),Y0=M::variable(0,rad),U=M::variable(1,rad*rad/2);
        z[1][0]+=q*Y0+U;z[2][0]+=Y0;
        z[1][1]=1;z[1][2]=q;z[2][2]=1;
        Hit g(runM(z,M(o.L)-M(l.tau)*Y0,286));
        small(g.j.z[2]-o.s[2],".000009","graph target");
        B a=g.d(e(0));I bound=ball(I(1));
        for(int i=0;i<6;i++){
            I drift=ball(rad*mag(bound));
            B v{drift,I(1),I(0)};
            B d=g.d(v),dd=g.dd(v);
            small(d[2],".060","stable contraction");
            I next=l.q+ball(rad*mag(bound)*mag(d[2]));
            I denom=a[1]-next*a[2];
            inner(denom,"1.69","1.72","graph normal");
            I test=(bound*d[2]*d[2]+next*dd[2]-dd[1])/denom;
            if(!i)cout<<"first curvature bootstrap "<<fmt(test,11)<<" stable speed "<<fmt(d[2],9)<<endl;
            small(test,"1","bootstrap");
            bound=intersect(bound,test);
        }
        cy=bound;subset(cy,curvatureCap(),"curvature linked");
        cout<<"PASS graph curvature on |Y|<=1e-5 "<<fmt(cy,12)<<endl;
    }
    void bend(const I&theta,const I&width,int k){
        const int n=(k==1?304:32);
        const auto x0=val(runI(init<1>(o.s),theta,k==1?212:484));
        auto zf=runI(init<10>(x0),o.L-theta,n);
        for(int i=0;i<3;i++)zf[i][0]=intersect(zf[i][0],o.s[i]);
        Hit g(zf);B d=g.d(e(1)),dd=g.dd(e(1));
        I a=d[1]-l.q*d[2],b=dd[1]-l.q*dd[2]-curvature*d[2]*d[2];
        I slope=-dot(l.n,column(g.j.j,0))/D0(x0)+a/128;
        I w=-V0(x0)*b/(I(2)*slope);
        cout<<"Root "<<k<<" alpha "<<fmt(a,18)<<" beta "<<fmt(b,16)
            <<" k "<<fmt(w,12)<<" dY/dH "<<fmt(d[2],10)<<endl;
        check(a.l<=0&&a.u>=0&&b.u<0,"tangent");
        I tau=g.j.j[0][1]/o.f[0];
        auto z=initM(x0);M dt=M::variable(0,width/128);
        z=seg(z,symtube(ranges(z),width/128),dt,10);
        B state=val(ranges(z));
        M eps=M::variable(1,dec(".000066"));
        check((V0(state)*tiny(6)/128).u<dec(".000066").l,"shock");
        z[1][0]+=eps;z[1][1]=1;z[0][2]=1;
        small((M(tau)*eps).range(),".0001","predictor");
        Hit patch(runM(z,M(o.L-theta)-dt-M(tau)*eps,k==1?180:20));
        I offset=patch.j.z[2]-o.s[2];
        small(offset,".000010","curvature patch");
        I q=l.q+ball(mag(offset)*mag(cy));
        B H=patch.d(e(0)),HH=patch.dd(e(0)),X=patch.d(e(1));
        I b2=HH[1]-q*HH[2]-cy*H[2]*H[2];
        I h=H[1]-q*H[2],x=X[1]-q*X[2];
        B f=rhs(state);
        I dv=I(64)*f[1]-scalar_exp(state[0])*f[0]/2;
        I angular=-x/D0(state)+(I(1)/128+dv/V0(state))*h;
        I angle0=-x/D0(state)+h/128;
        I speed=-V0(state)*b2/(I(2)*angular);
        I ratio=-V0(state)*b2/(I(2)*angle0);
        cout<<"Y "<<fmt(offset,12)<<" b2 "<<fmt(b2,11)<<" angular "<<fmt(angular,11)<<endl;
        cout<<"signed speed "<<fmt(speed,10)<<" signed ratio "<<fmt(ratio,10)<<endl;
        I eta=I(1)/128+dv/V0(state);
        I du=-X[1]/D0(state)+eta*H[1],dy=-X[2]/D0(state)+eta*H[2];
        I tv=patch.j.z[2]-o.s[2]-dec(".403")*(patch.j.z[1]-o.s[1]);
        I dtime=-eps.range()*(-patch.j.j[0][1]/D0(state)+eta*patch.j.j[0][0])/patch.f[0];
        cout<<"marked U "<<fmt(patch.j.z[1]-o.s[1],10)<<" V "<<fmt(tv,10)<<" clock correction "<<fmt((-M(tau)*eps).range(),11)<<endl;
        cout<<"marked dU "<<fmt(du,8)<<" ratio dV/dU "<<fmt((dy-dec(".403")*du)/du,8)<<" T slope error "<<fmt(dtime,9)<<" V/128 "<<fmt(V0(state)/128,8)<<endl;
        small(tv,".000008","small patch stable coordinate");
        inner(V0(state)/128,"64","65","narrow launch");
        small(dtime,".001","initial time correction slope");
        if(k==1)inner(angular,"-.381","-.3802","narrow angular derivative");
        else{
           inner(du,"3.45","3.46","initial marked derivative");
           inner((dy-dec(".403")*du)/du,"-.322","-.321","initial derivative cone");
        }
        check(b2.u<0&&mag(ratio*tiny(6)).u<width.l,"inside patch");
        check((w*speed).l>0&&((k==1&&w.u<0)||(k==2&&w.l>0)),"direction");
    }
    void run(){
        graph();
        bend(rootTime(1)/128,dec(".004"),1);
        bend(rootTime(2)/128,dec(".00025"),2);
        cout<<"PASS both finite tangencies"<<endl;
        bend(rootTime(1)/128,dec(".010"),1);
        bend(rootTime(2)/128,dec(".001"),2);
        cout<<"PASS expanded launch and derivative bounds"<<endl;
    }
};
}
int main(int argc,char**argv){
    try{
        check(argc==2,"usage: bends return.txt");phase::Proof(argv[1]).run();
    }catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<std::endl;return 1;}
}
