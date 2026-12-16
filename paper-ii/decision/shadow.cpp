// Cover the transient of a launch and a shifted trajectory on the separator.
// Bounds for every time, including the partial flight before mark zero.
#include <map>
#include "fit.hpp"
using namespace fit;
using Jet=J<M,3>;
using Flow=V<Jet>;
Z<3> ranges(const Flow&x){
    Z<3> b;
    for(int i=0;i<3;i++)for(int j=0;j<3;j++)b[i][j]=x[i][j].range();
    return b;
}
struct Row{
    I u,v,t;
};
std::map<int,Row> table;
void run(const Orbit&o,int dir,const I&ru,const I&rv,int len,int count=1){
    const I width=ru/count;
    for(int j=1-count;j<count;j+=2){
        M u=M(I(j)*width)+M::variable(0,width),v=M::variable(1,rv);
        Flow z={Jet(-1),Jet(M(o.s[1])+u),Jet(M(o.s[2])+M(shear)*u+v)};
        z[1][1]=M(1);z[2][1]=M(shear);z[2][2]=M(1);
        const I h=I(dir)/64;
        const Jet g=Jet(M(1)/640);
        I U=0,V=0,T=0;
        for(int i=0;i<len;i+=2){
            try{
                auto a=symtube(ranges(z),mag(h));
                B f=rhs(val(a));
                check(a[1][0].l>-90*I::scale&&a[0][0].u<5*I::scale,"positive");
                const I y=f[2]/128;
                U=maxup(U,mag(a[2][1]));V=maxup(V,mag(a[2][2]));T=maxup(T,mag(y));
                int id=dir==1?i:-i-2;
                Row r={a[2][1],a[2][2],y};
                if(table.contains(id)){
                    auto&b=table.at(id);
                    r={hull(b.u,r.u),hull(b.v,r.v),hull(b.t,r.t)};
                }
                table[id]=r;
                auto tail=series(a,gammaj<3>(),h,17,true);
                z=series(z,g,M(h),16,false);
                for(int l=0;l<3;l++)for(int k=0;k<3;k++)z[l][k]+=M(tail[l][k]);
            }catch(const std::exception&e){throw runtime_error("panel "+to_string(dir*i)+" "+e.what());}
        }
        cout<<"prefix "<<dir<<" tile "<<j<<"/"<<count<<" maxima "<<show({U,V,T},9)<<endl;
    }
}
int main(int argc,char**argv){
    try{
        check(argc==2,"seed");
        Orbit o(argv[1]);
        run(o,1,dec(".0045"),dec(".00051"),1600);
        run(o,-1,dec(".0012"),dec(".00051"),1592);
        for(int i=-1592;i<1600;i+=2){
            auto v=table.at(i);
            cout<<"panel "<<i<<" "<<show({v.u,v.v,v.t},11)<<'\n';
        }
    }catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<endl;return 1;}
}
