// Bound the variation of the unstable linear form in one saddle return.
#include "../claims.hpp"
#include "model3.hpp"
using namespace phase;
using M=passage::M;
using D=J<M,10>;
using F=V<D>;
Z<10> hull10(const F&z){
    Z<10>a;for(int i=0;i<3;i++)for(int j=0;j<10;j++)a[i][j]=z[i][j].range();
    return a;
}
F update(const F&z,const Z<10>&b,const M&h,int ord){
    F r=series(z,D(M(1)/640),h,ord-1,false);
    auto tail=series(b,gammaj<10>(),h.range(),ord,true);
    for(int i=0;i<3;i++)for(int j=0;j<10;j++)r[i][j]+=M(tail[i][j]);
    return r;
}
void patch(const Orbit&o,const I&ru,const I&rv){
    M u=M::variable(0,ru),v=M::variable(1,rv),k(dec(".403"));
    F z={D(-1),D(M(o.s[1])+u),D(M(o.s[2])+k*u+v)};
    z[1][1]=M(1);z[2][1]=k;z[2][2]=M(1);
    const M t=M(o.L)-u*M(dec("1.23602242"))+v*M(dec(".51473436"))
         +u*u*M(dec(".0644"))+u*v*M(dec(".05091"))+v*v*M(dec(".05311"));
    constexpr int N=250;
    M h=t/N;
    auto g=gammaj<10>();
    for(int n=0;n<N;n++){
        const auto b=tube(hull10(z),g,h.range());
        z=update(z,b,h,20);
    }
    const I r=dec(".00003");
    auto reg=symtube(hull10(z),r);
    I speed=rhs(val(reg))[0];
    check(speed.u<0&&reg[1][0].u<0,"descending");
    I dt=-(z[0][0].range()+I(1))/speed;
    cout<<"patch "<<fmt(ru,6)<<" "<<fmt(rv,6)<<" time residual "<<fmt(dt,14)<<endl;
    check(mag(dt).u<r.l,"time bracket");
    z=update(z,reg,M(dt),10);
    z[0][0]=M(-1);
    auto f=field(z,D(M(I(1)/640)));
    F b;
    for(int j=0;j<3;j++){b[j][0]=z[j][0];b[j][1]=f[j][0];}
    auto acc=field(b,D(M(I(1)/640)));
    M p(qCap()/(I(1)-dec(".403")*qCap()));
    // Time derivatives only of the root. Jet columns are fixed-time partials.
    M ht[3];
    for(int a=1;a<=2;a++){
        ht[a]=-z[0][a]/f[0][0];
        M dH=z[1][a]+f[1][0]*ht[a],dv=z[2][a]+f[2][0]*ht[a]-k*dH;
        cout<<"derivative "<<a<<" "<<show({dH.range(),dv.range(),ht[a].range()},11)<<endl;
    }
    for(int a=1;a<=2;a++)for(int d=a;d<=2;d++){
        int j=a==1?(d==1?4:5):7;
        V<M> v;
        for(int i=0;i<3;i++)v[i]=z[i][j]+f[i][a]*ht[d]+f[i][d]*ht[a]+acc[i][1]*ht[a]*ht[d];
        M c=-v[0]/f[0][0],H2=v[1]+c*f[1][0],V2=v[2]+c*f[2][0]-k*H2;
        cout<<"second "<<a<<" "<<d<<" "<<show({H2.range(),V2.range(),(H2-p*V2).range()},10)<<endl;
    }
}
int main(int argc,char**argv){
    try{check(argc==2,"seed");Orbit o(argv[1]);
        patch(o,dec(".0045"),dec(".00051"));
    }catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<endl;return 1;}
}
