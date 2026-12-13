// Local fold passage in Taprooted's scaled coordinates.
// C++20 and GMP. Uses periodic-fold from companion commit d750b0317a88.
#include "model3.hpp"
namespace passage {
I dec(const string& s){return I::decimal(s);}
M m(const string& s){return M(dec(s));}
void between(const I& z,const string& lo,const string& hi,const string& what){
    check(z.l>dec(lo).u&&z.u<dec(hi).l,what+" "+fmt(z,9));
}
void graph(){
    // Read the same three central turning rows as the published graph proof.
    constexpr long den=1000000000000000L;
    int seen=0;
    string kind;
    while(std::cin>>kind){
        array<array<long,7>,4> c{};
        for(auto& a:c)for(auto& v:a)
            check(bool(std::cin>>v)&&v>=-50*den&&v<=50*den,"segment data");
        if(kind!="turn"||c[0][0]<-407*den/100||c[0][0]>-403*den/100)continue;
        check(seen<3&&c[0][0]==(-407L+2*seen)*den/100&&c[0][1]==den/100,"central row");
        for(int j=2;j<7;++j)check(!c[0][j],"affine H");
        ++seen;
        array<P,4> q{};
        for(int i=0;i<4;++i){
            for(int j=0;j<7;++j){
                P v(I(c[i][j])/I(den));
                q[i].c[j]=v.c[0];q[i].e+=v.e;
            }
            q[i].guard();
            const I rho=I(1)/100000000;
            if(i>0)q[i]+=P(I(-rho.u,rho.u));
        }
        const P slope(dec(".52"));
        I err=(q[1]+P(dec("9.502495"))-slope*(q[0]+P(dec("4.05")))).range();
        between(err,"-.00008",".00008","graph ordinate");
        between(q[3].range(),"5.30","5.306","graph r");
        Result<P> obj;
        family<10>(q,175,19,&obj);
        const auto& j=obj.jac;
        V<P>a,b,c3,d;
        for(int i=0;i<3;++i){a[i]=j[i][0];b[i]=j[i][1];c3[i]=j[i][2];d[i]=j[i][3];}
        P B=det3(b,c3,d),D=det3(a,b,c3);
        P A=-j[3][0]*B+j[3][1]*det3(a,c3,d)-j[3][2]*det3(a,b,d)+j[3][3]*D;
        between(B.range(),"-.96","-.91","graph B0");
        between(A.range(),"1.41","3.13","graph detR'");
        I dy=dec(".52")+(-det3(a,c3,d)-slope*B).range()/B.range();
        between(dy,".509",".531","graph slope");
        std::cout<<"Graph "<<seen<<" B0="<<fmt(B.range(),6)<<" detR'="<<fmt(A.range(),6)
                 <<" Y'="<<fmt(dy,6)<<" Y-Ylin="<<fmt(err,7)<<" R="<<fmt(q[3].range(),7)<<"\n";
    }
    check(seen==3,"missing graph rows");
}

template<int D> using State=V<J<M,D>>;
template<int D> Z<D> hull(const State<D>&z){
    Z<D> u;
    for(int i=0;i<3;i++)for(int k=0;k<D;k++)u[i][k]=z[i][k].range();
    return u;
}
template<int D> void state_bounds(const Z<D>& u){
    const I &x=u[0][0],&H=u[1][0],&y=u[2][0];
    check(x.l> -32*I::scale&&x.u<4*I::scale&&H.l> -12*I::scale&&H.u<12*I::scale&&
          y.l> -30*I::scale&&y.u<0,"state bounds");
}
// Slots after the value, when present, are fixed-time derivatives in y and r.
template<int D> State<D> first_return(const M& H0,const M& y0,const M& r,const M& L,const I& eps){
    static_assert(D==1||D==3);
    using T=J<M,D>;
    State<D> u{T(-1),T(H0),T(y0)};
    T g(r);
    J<I,D> gh(r.range());
    if constexpr(D==3){u[2][1]=M(1);g[2]=M(1);gh[2]=I(1);}
    g=g/6400;gh=gh/6400;
    constexpr int steps=D==1?210:175,order=D==1?20:19;
    M h=L/steps;
    I hh=h.range();
    check(eps.l>0&&eps.u<hh.l,"short final slab");
    I time(-eps.u,eps.u);
    between(L.range()+time,"12","15","return time");
    bool early=true,late=false;
    for(int i=0;i<steps;i++){
        try{
            auto box=tube(hull(u),gh,hh);
            state_bounds(box);
            const I &x=box[0][0],&H=box[1][0];
            if(!i)check(H.u<0,"initial orientation");
            if(H.u>=0)early=false;
            if(!early&&x.l<=-I::scale&&x.u>=-I::scale&&H.l<=0)late=true;
            if(late)check(H.u<0,"possible intermediate marked crossing");
            auto tail=series(box,gh,hh,order,true);
            u=series(u,g,h,order-1,false);
            for(int j=0;j<3;j++)for(int k=0;k<D;k++)u[j][k]+=M(tail[j][k]);
        }catch(const std::exception&e){throw runtime_error("panel "+std::to_string(i)+": "+e.what());}
    }
    check(!early,"initial descent must end");
    // Symmetric Picard tube for all times L-eps through L+eps.
    auto U=hull(u);auto box=U;
    for(int n=0;n<24;n++){
        auto f=field(box,gh);
        bool ok=true;
        auto next=box;
        for(int i=0;i<3;i++)for(int k=0;k<D;k++){
            auto v=U[i][k]+time*f[i][k];
            auto& b=box[i][k];
            if(v.l<=b.l||v.u>=b.u)ok=false;
            mpz_class pad=((v.u-v.l)>>3)+16;
            next[i][k]=I(v.l-pad,v.u+pad);
        }
        if(ok){
            state_bounds(box);
            check(box[1][0].u<0&&f[0][0].u<0,"final descent");
            I margin=-eps*f[0][0]-magnitude(U[0][0]+I(1));
            check(margin.l>0,"crossing");
            std::cout<<" bracket_margin="<<fmt(margin,7);
            for(int i=0;i<3;i++)for(int k=0;k<D;k++)u[i][k]+=M(time*f[i][k]);
            u[0][0]=M(-1); // fixed-time derivative entries are left intact
            return u;
        }
        box=next;
    }
    throw runtime_error("slab Picard test");
}

const M h=M::variable(0,dec(".03")),t=M::variable(1,dec(".0081"));
const M H=m("-4.05")+h, y=m("-9.502495")+m(".52")*h+t;
struct Cell {int a,b,l,p,q,s;};
constexpr Cell cells[]={
{  0,  5,1478284,  55736, 437418,-347457},
{  5, 10,1461951,  42279, 385447,-307280},
{ 10, 15,1447433,  31100, 342956,-274466},
{ 15, 20,1434412,  21656, 307662,-247207},
{ 20, 25,1422641,  13564, 277954,-224239},
{ 25, 30,1411932,   6546, 252667,-204650},
{ 30, 35,1402131,    397, 230934,-187765},
{ 35, 40,1393119,  -5042, 212099,-173077},
{ 40, 45,1384793,  -9890, 195656,-160198},
{ 45, 50,1377074, -14243, 181209,-148823},
{ 50, 60,1366481, -20005, 162610,-134070},
{ 60, 70,1353916, -26547, 142339,-117794},
{ 70, 80,1342824, -32081, 126015,-104474},
{ 80, 90,1332946, -36838, 112691, -93400},
{ 90,100,1324086, -40983, 101693, -84068},
{100,120,1312371, -46308,  88514, -72567},
{120,140,1299105, -52165,  75437, -60639},
{140,160,1287934, -56996,  65930, -51453},
{160,180,1278395, -61082,  58896, -44205},
{180,200,1270158, -64607,  53623, -38373},
{200,220,1262975, -67700,  49635, -33606},
{220,240,1256661, -70453,  46601, -29658},
{240,260,1251069, -72931,  44285, -26353},
{260,280,1246085, -75184,  42520, -23560},
{280,300,1241618, -77253,  41179, -21182},
{300,320,1237590, -79165,  40169, -19144},
{320,340,1233941, -80946,  39421, -17389},
{340,360,1230619, -82615,  38880, -15871},
{360,380,1227580, -84187,  38504, -14553},
{380,400,1224786, -85676,  38263, -13407},
{400,420,1222207, -87094,  38130, -12408},
{420,440,1219815, -88448,  38086, -11536},
{440,460,1217585, -89747,  38116, -10776},
{460,480,1215498, -90999,  38205, -10113},
{480,500,1213534, -92208,  38345,  -9536},
};
void low(){
    int last=0;
    for(auto [a,b,l,p,q,s]:cells){
        check(last==a&&a<b&&b<=500,"lower parameter cover");
        last=b;
        M w=M::variable(2,I(b-a)/200),r=M(I(a+b)/200)+w;
        M L=M(I(l)/100000)+M(I(p)/100000)*h+M(I(q)/100000)*t+M(I(s)/100000)*w;
        I eps=dec(a<50?".02":a<200?".012":a<300?".005":a<400?".003":a<480?".0015":".00075");
        std::cout<<"Lower "<<a<<".."<<b;
        auto u=first_return<1>(H,y,r,L,eps);
        M t1=u[2][0]+m("9.502495")-m(".52")*(u[1][0]+m("4.05"));
        M gain=(u[1][0]-H)-M(3)*(t1-t)-m(".04")*(m("5.306")-r)-m(".00248");
        check(t1.range().u<dec("-.032").l,"lower exit");
        check(gain.range().l>0,"lower drift");
        std::cout<<" t1="<<fmt(t1.range(),6)<<" excess="<<fmt(gain.range(),6)<<"\n";
    }
    check(last==500,"missing r up to 5");
}
void high(){
    for(int j=0;j<6;++j){
        M w=M::variable(2,dec(".03")),r=M(I(503+5*j)/100)+w;
        M L=m("12.089356")-m(".9445")*(h-m(".01"))+m(".387")*t-m(".0863")*(r-m("5.3041"));
        std::cout<<"Upper center "<<503+5*j;
        auto u=first_return<3>(H,y,r,L,dec(".005"));
        J<M,3> g(r);g[2]=M(1);g=g/6400;
        auto f=field(u,g);
        auto proj=[&](int i,int k){return u[i][k]-f[i][0]*u[0][k]/f[0][0];};
        M A=proj(1,1),B=-proj(1,2),a=proj(2,1),b=-proj(2,2);
        M k=m(".52")+M(I(-dec(".011").u,dec(".011").u));
        M C=a-k*A,E=b-k*B;
        between(E.range(),"-.14","-.11","E");
        std::cout<<" E="<<fmt(E.range(),7);
        if(j==5){
            between(A.range(),"-3.1","-2.8","A");
            between(B.range(),"-.30","-.26","B");
            std::cout<<" A="<<fmt(A.range(),7)<<" B="<<fmt(B.range(),7);
            between(C.range(),".13",".31","C");
            std::cout<<" C="<<fmt(C.range(),7);
        }
        for(int s:{3,5}){
            I v=(A-M(s)*C).range(),p=(B-M(s)*E).range();
            check(p.l>dec(".04").u,"parameter coefficient");
            std::cout<<" p"<<s<<"="<<fmt(p,7);
            if(j==5){
                between(v,"-4.60","-3.30","transverse coefficient");
                if(s==3){
                    check(v.l>I(-4).u,"cone transverse");
                    check(p.u<dec(".14").l,"cone parameter");
                }
                std::cout<<" g"<<s<<"="<<fmt(v,7);
            }
        }
        std::cout<<"\n";
    }
}
}
// Exact decimal consequences of the published point enclosures.
// Machin's formula with the alternating series through degree 17 for arctan.
void asymptotic(){
    using passage::dec;
    using passage::between;
    auto arc=[](int n){
        I x=I(1)/n,t=x,a;
        for(int j=0;j<9;++j){a+=t/(2*j+1);t=-t*x*x;}
        return a+I((t/19).l,0);
    };
    I pi=I(16)*arc(5)-I(4)*arc(239);
    auto span=[&](string a,string b){return I(dec(a).l,dec(b).u);};
    I speed=span("6.378772875630236","6.378772875630237");
    I lambda=span(".229839537890023",".229839537890024");
    I absB=span(".931541387737163",".931541387737164");
    I detR=span("2.272797297183379","2.272797297183396");
    I beta=absB/(speed*(I(1)-lambda)), kappa=detR/(I(2)*absB*absB);
    I square=pi*pi/(beta*beta*kappa);
    I lo=dec("14.4778"),hi=dec("14.4779");
    check(square.l>(lo*lo).u&&square.u<(hi*hi).l,"passage constant");
    between(beta,".18961",".18963","beta");
    between(kappa,"1.3095","1.3096","kappa");
    std::cout<<"Point consequences beta="<<fmt(beta,10)<<" kappa="<<fmt(kappa,10)
             <<" delay constant squared="<<fmt(square,10)<<"\n";
}
// Section 4. Each ratio caps |v|/(Delta+z^2). Check the seven steps
// into the invariant region and the subsequent self-inclusion.
void entry(){
    using passage::dec;
    const I cap=dec(".000325"),root=dec(".0181");
    const I levels[]={I(7),I(5),dec("3.1"),dec("1.8"),dec("1.1"),
                      dec(".75"),dec(".57"),dec(".5"),dec(".5")};
    I sum;
    check((root*root).l>cap.u,"root bound");
    for(int j=0;j<8;++j){
        I c=levels[j];
        I l=dec("1.9")+I(19)*dec(".015")*c+dec("47.5")*cap*c*c;
        I m=dec("1.7")*c+dec(".14")*l;
        I b=I(1)-m*root;
        check(b.l>0,"ratio denominator");
        I ratio=(dec(".31")*c+dec(".14")*l)/(b*b);
        check(ratio.u<levels[j+1].l,"entry step");
        if(j<7)sum+=m*cap;
        else check(m.u<dec("1.14").l&&(b*b).l>dec(".95").u,"slow bound");
        std::cout<<"Ratio step "<<j+1<<" m="<<fmt(m,6)<<" next="<<fmt(ratio,6)<<"\n";
    }
    check(sum.u<dec(".012").l,"entry overshoot");
    std::cout<<"Seven-step displacement at most "<<fmt(sum,7)<<"\n";
}
int main(){
    try{
        passage::graph();passage::low();passage::high();entry();asymptotic();
        std::cout<<"PASS central graph, 35 lower cells, 6 upper cells\n";
    }catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<"\n";return 1;}
}
