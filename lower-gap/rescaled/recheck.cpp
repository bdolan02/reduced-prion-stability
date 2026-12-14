#include "dynamics.hpp"
#include "criteria.hpp"
#include <cstdio>
#ifdef NDEBUG
#error "Assertions are required for the coverage checks"
#endif
#include <iostream>
#include <string>
using I=int64_t;
using U=uint64_t;
constexpr I scale=I(1)<<42;
constexpr int maxdepth=38;
struct Cube{array<I,3> lo,hi;};
constexpr double real(I z){return double(z)/scale;}
struct Job{
    int panel,index;
    bool cross;
    U mass=0,nodes=0,calls=0,splits=0;
    int maxseen=0;
    array<U,11> counts{};
    Job(int i,int j):panel(i),index(j),cross(j>=7){}

    // Use inclusive integer endpoints in the unscaled rectangular domains.
    Cube domain(){
        const int q8[]={8,11,15,21,29,39,52,64,80,106};
        const int borders4[]={-17,-4,8,12,16,24,30,36};
        const int heights[]={-52,-5,10,128};
        I x0=-1848*scale,x1=-18*scale,y0=-18*scale,y1=-11*(scale/2);
        if(!cross){
            x0=borders4[index]*(scale/4);
            x1=borders4[index+1]*(scale/4);
        }else{
            y0=heights[index-7]*scale;
            y1=heights[index-6]*scale;
        }
        return {{x0,y0,q8[panel]*(scale/8)},{x1,y1,q8[panel+1]*(scale/8)}};
    }

    int exclude(const Cube& t,int& axis){
        Model start[3];
        for(int j=0;j<3;++j){
            const I lo=t.lo[j],hi=t.hi[j];
            assert(hi>lo && (hi-lo)%2==0);
            start[j]=Model(real((hi+lo)/2),j+1,real((hi-lo)/2));
        }
        auto& A=start[0]; auto& B=start[1];
        const Model gamma=start[2]/131328;
        const Model E=exp_jet(A);
        Model upper,u,d3,d4,base;
        double M=min(8.53125,real(t.hi[0]));
        Point p;
        if(cross){
            p={A,Model(-18),B};
            u=B-E*m;
            const Model z=u*m,D=Model(1)+z;
            d3=D*D*D; d4=d3*D;
            Model W=A+Model(1)-E+u/500;
            base=W*d4*D;
            upper=(u*u)*(Model(.5)-z/3+z*z*.5)-W;
            M=bound_from_energy(upper.hi());
        }else{
            Model K=exp_jet(B)*32768.;
            p={A,B,K+E*m};
            if(real(t.lo[0])>=8.53125 || p.H.lo()>128 || (K*m+E).hi()<1 || (K*(Model(m)+G_jet((A-B)*gamma))+E).hi()<1)return 1;
        }
        Tests tests(M,gamma);
        if(int j=tests.rule(p))return j;
        for(int i=0;i<9000;++i){
            ++calls;
            if(calls>100000000)throw runtime_error("effort limit");
            transport(p,gamma);
            if(cross){
                if(i%3==0 && p.H.hi()<0){
                    // Clear the strictly positive denominator (1+m u)^5.
                    Model w=p.H-u,z=-w*m;
                    Model den=Model(1)+u*m;
                    Model polynomial=d3*.5+(z*den*den)/3+(z*z*den)/4+(z*z*z)/5;
                    if((base+(w*u)*d4+(w*w)*polynomial).lo()>0)return 2;
                }
                if(p.x.lo()>0 && (exp_jet(p.x)-p.x-upper).lo()>1)return 9;
            }else{
                if((p.x-A).lo()>0)return 2;
                if(M<=3 && p.y.hi()< -18)return 10;
            }
            if(int j=tests.rule(p))return j;
            if(i%3==0){
                double l=0.;
                for(int j=0;j<3;++j){
                    double s=abs(p.x.v[1+j])+.6*abs(p.y.v[1+j])+.12*abs(p.H.v[1+j]);
                    if(s>max(l,.04)){axis=j;l=s;}
                }
            }
            if(p.x.err>max(.5,-.32*p.x.v[0]) || p.y.err>.64 || p.H.err>9.)return 0;
        }
        return 0;
    }

    void traverse(const Cube& t,int depth){
        assert(depth<=maxdepth);
        int axis=-1;
        double x=real(t.hi[0]-t.lo[0]),y=real(t.hi[1]-t.lo[1]),g=real(t.hi[2]-t.lo[2]);
        axis=x>(cross?3.:.5)*y?0:1;
        int code=0;
        if(x<=(cross?8.:.5) && y<=(cross?8.:1.)){
            try{code=exclude(t,axis);}catch(const Refine&){}
        }
        if(code){
            assert(code!=7 && (code!=10 || (!cross && t.hi[0]<=3*scale)));
            counts.at(code)++;nodes++;
            mass+=U(1)<<(maxdepth-depth);
            maxseen=max(maxseen,depth);return;
        }
        if(axis!=2){
            if(x>y*(cross?64:8))axis=0;
            if(y>x*(cross?8:64))axis=1;
            if(x<(cross?.02:.0005)*g && y<(cross?.01:.004)*g)axis=2;
        }
        ++splits;
        if(depth==maxdepth){
            for(int k=0;k<3;++k)cerr<<real(t.lo[k])<<".."<<real(t.hi[k])<<" ";
            throw runtime_error("unresolved");
        }
        Cube l=t,r=t;
        I mid=(t.lo.at(axis)+t.hi.at(axis))/2;
        assert(t.lo[axis]<mid && mid<t.hi[axis] && mid-t.lo[axis]==t.hi[axis]-mid);
        l.hi[axis]=r.lo[axis]=mid;
        traverse(r,depth+1);traverse(l,depth+1);
    }
    void check(){
        traverse(domain(),0);
        assert(mass==(U(1)<<maxdepth) && nodes==1+splits);
        cout<<"PASS "<<panel<<" "<<index<<" "<<nodes<<" "<<calls<<" "<<maxseen<<" "<<splits;
        for(int j=1;j<=10;++j)cout<<" "<<counts[j];
        cout<<endl;
    }
};
int main(int argc,char**argv){
    if(argc!=3 || string(argv[1]).size()!=1 || string(argv[2]).size()!=1)return 1;
    int p=argv[1][0]-'0',j=argv[2][0]-'0';
    if(p<0 || p>8 || j<0 || j>9)return 1;
    assert(fegetround()==FE_TONEAREST);
    volatile double low=numeric_limits<double>::denorm_min();
    assert(low*2>low && (low*2)/2==low);
    Job(p,j).check();
}
