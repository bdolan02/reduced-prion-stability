// A rigorous first-window grazing on a transverse arc, d=10^-6.
// The derivative of the peak is checked at fixed adjusted time.
#include "enclosure.hpp"
namespace grazing {
using namespace phase;
using tracking::State;
using tracking::Poly;
using tracking::point;
using tracking::TIME;
using tracking::BLOCK;
using tracking::AJ;
const I c=dec("317.56442342"),rho=dec(".000010"),gap=tiny(6);
const I b=dec(".009950330853168082848215357544")+I(0,tiny(30).u);
const I core(dec(".590").l,dec(".596").u);
const I one(0,I::scale);

// Enclose a transported column as an interval vector plus a sum of
// independent line segments. Propagate signed directions, boxing defects.
struct Column{
    B v;
    vector<B> w;
    explicit Column(B z):v(std::move(z)){}
    B read()const{
        B r=v;
        for(auto&g:w)r=r+box(g);
        return r;
    }
    void advance(const A&j){
        B y=mul(j,v);
        for(auto&g:w){
            B a=mul(j,g);
            for(int i=0;i<3;i++)g[i]=midpoint(a[i]);
            y=y+box(a-g);
        }
        for(int i=0;i<3;i++){
            v[i]=midpoint(y[i]);
            w.push_back(mag(y[i]-v[i])*e(i));
        }
    }
};

B base(const Orbit&o){
    auto z=init<1>(o.s);
    for(int k=0;k<104;k++)z=step(z,c/128/104,33);
    return val(z);
}
struct Start{
    B z,D,E;
    Start(const B&zc,int sign,bool interval){
        I dx=I(sign)*gap/128;
        z=zc;z[1]+=dx*V0(zc);
        B v=val(symtube(init<1>(zc),rho/128)),f=rhs(v);
        I V=V0(v),V1=I(64)*f[1]-scalar_exp(v[0])*f[0]/2;
        const I eps=dx*V;
        v[1]+=eps;
        auto u=init<4>(v);auto range=symtube(u,rho/128);
        A J0=jac(step(u,range,ball(rho/128),10));
        D=(eps/128)*mul(J0,B{-I(1)/D0(v),I(1)/128+V1/V,I(0)});
        E=eps*column(J0,1); // derivative with respect to log(d)
        if(interval)z=z+ball(rho)*D;
        // The adjusted origin is within rho of both actual launches.
        auto r=val(symtube(init<1>(z),rho/128));
        small(r[2]-zc[2],".0001","initial neighborhoods");
    }
};
struct Track{
    State state;
    Column phasecol,logcol;
    explicit Track(const Start&s):state(s.z),phasecol(s.D),logcol(s.E){}
    void close(bool linear){
        if(linear){
            A m=jac(state.whole);
            phasecol.advance(m);logcol.advance(m);
        }
        state.close_block();
    }
    array<I,4> sensitivities()const{
        auto a=step(state.whole,core/128,16);
        A j=jac(a);B z=val(a);
        B d=mul(j,phasecol.read()),e=mul(j,logcol.read());
        const I r=scalar_exp((z[0]-z[2])/640)/640;
        return {d[2],e[2],r*(d[0]-d[2]),r*(e[0]-e[2])};
    }
};
I deriv(const Poly&p,const I&t,int k){
    I a;
    for(int i=AJ;i>=k;i--){
        int f=k==1?i:i*(i-1);
        a=a*t+I(f)*p[i];
    }
    return k==1?a/TIME:a/(TIME*TIME);
}
void exclude(const Poly&p,const I&t,int depth=0){
    if(mag(point(p,t)).u<b.l)return;
    check(depth<26,"earlier threshold "+fmt(point(p,t),11));
    auto m=midpoint(t);
    exclude(p,I(t.l,m.u),depth+1);exclude(p,I(m.l,t.u),depth+1);
}
struct Grazing{
    I ft,fl,ftu,flu,fuu,tm,height;
    void walk(const B&z,bool interval){
        Track a(Start(z,-1,interval)),p(Start(z,1,interval));
        int count=0;bool shown=false;
        int first[5]{};
        I prev;
        for(int t=0;t<(interval?16388:7504);t+=TIME){
            if(t==7500&&interval){
                auto x=a.sensitivities(),y=p.sensitivities();
                ft=y[0]-x[0];fl=y[1]-x[1];ftu=y[2]-x[2];flu=y[3]-x[3];
                cout<<"peak derivatives theta "<<fmt(ft,13)<<" loggap "<<fmt(fl,13)
                    <<" mixed "<<fmt(ftu,14)<<" "<<fmt(flu,14)<<endl;
            }
            auto d=a.state.panel(),r=p.state.panel();
            for(int j=0;j<=AJ;j++)r[j]-=d[j];
            if(t<7500){
                if(interval)exclude(r,one);
            }else if(t==7500){
                I v=point(r,one),l=point(r,I(0)),h=point(r,I(1)),second=deriv(r,one,2);
                I left=deriv(r,I(core.l,core.l)/TIME,1),right=deriv(r,I(core.u,core.u)/TIME,1);
                cout<<"panel "<<t<<" excess "<<fmt(v-b,12)<<" end upper "<<fmt(maxup(l,h)-b,12)
                    <<" flank slopes "<<fmt(left,13)<<" "<<fmt(right,13)
                    <<" acceleration "<<fmt(second,13)<<endl;
                check(v.l>0&&l.u<b.l&&h.u<b.l,"positive and hidden ends");
                check(second.u<0&&left.l>0&&right.u<0,"critical point");
                if(interval)fuu=deriv(r,core/TIME,2);
                else{
                    tm=core;
                    for(int i=0;i<9;i++){
                        I m=midpoint(tm);
                        tm=intersect(tm,m-deriv(r,m/TIME,1)/deriv(r,tm/TIME,2));
                    }
                    height=point(r,tm/TIME)-b;
                    cout<<"center peak at "<<fmt(I(7500)+tm,16)<<" excess "<<fmt(height,19)<<endl;
                }
            }else{
                if(!shown){
                    if(point(r,I(1)).l>b.u){
                        I start=point(r,I(0)),slope=deriv(r,one,1);
                        check(mag(start).u<b.l&&slope.l>0,"later transition");
                        I s=one;
                        for(int i=0;i<7;i++){
                            I m=midpoint(s);
                            s=intersect(s,m-(point(r,m)-b)/(I(TIME)*deriv(r,s,1)));
                        }
                        I elapsed=I(t)+I(TIME)*s+ball(rho);
                        inner(elapsed,"8650","9050","next wait");
                        cout<<"next entry "<<fmt(elapsed,9)<<" slope "<<fmt(slope,10)<<endl;
                        shown=true;
                    }else exclude(r,one);
                }
                for(int i=0;i<5;i++){
                    if(!first[i]&&t%(64<<i)==0){
                        auto reading=hull(prev,point(r,I(0,(rho/TIME).u)));
                        if(reading.l>b.u||reading.u< -b.u){
                            first[i]=t;
                            cout<<"first grid "<<(64<<i)<<" t "<<t<<" gap "<<fmt(reading,9)<<endl;
                        }else check(mag(reading).u<b.l,"grid ambiguity");
                    }
                }
                if(shown&&first[4]&&first[3]&&first[2]&&first[1]&&first[0])break;
            }
            prev=point(r,I(I::scale-(rho/TIME).u,I::scale));
            if(++count%BLOCK==0){a.close(interval);p.close(interval);}
        }
        if(interval){
            check(shown,"later pulse");
            for(int v:first)check(v>0,"grid coverage");
        }
    }
    void run(const Orbit&o){
        check(scalar_exp(I(b.l,b.l)).u<dec("1.01").l&&scalar_exp(I(b.u,b.u)).l>dec("1.01").u,"log");
        check((c-rho).l>0&&(c+rho).u<(o.L*I(128*205)/512).l,"transverse");
        B z=base(o);
        walk(z,true);walk(z,false);
        I delta=-height/ft;
        check(ft.u<0&&mag(delta).u<rho.l,"phase bracket");
        I theta=c+delta;
        I time=I(7500)+tm+(-ftu/fuu-I(1))*delta;
        I theta_l=-fl/ft,xi_l=-(flu+ftu*theta_l)/fuu;
        I rate=xi_l-theta_l;
        I width=I(2)*isqrt(I(2)*ft/fuu);
        cout<<"threshold phase "<<fmt(theta,14)<<" fraction "<<fmt(theta/(I(128)*o.L),15)
            <<" time "<<fmt(time,12)<<endl;
        cout<<"peak acceleration "<<fmt(fuu,14)<<" width/sqrt limit "<<fmt(width,8)<<endl;
        cout<<"change per loggap phase "<<fmt(theta_l,6)<<" time "<<fmt(rate,6)<<endl;
        check(rate.u<0,"time varies along grazing locus");
        cout<<"PASS hidden through 7500 adjusted units, unique nondegenerate contact, moving clock"<<endl;
    }
};
}
int main(int argc,char**argv){
    try{check(argc==2,"usage: grazing return.txt");grazing::Grazing{}.run(phase::Orbit(argv[1]));}
    catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<std::endl;return 1;}
}
