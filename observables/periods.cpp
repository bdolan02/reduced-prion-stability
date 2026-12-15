// Fold and normalized period sensitivities. Based on right-recovery/sensitivity.cpp.
// Jet slots 1,2,3 stand for the marked H, marked y and one changing parameter.
// The last six slots are second derivatives in the same three directions.
#include "validate.hpp"

using T=J<I,10>;
using State=V<T>;

struct Field{
    T A=1,B=1,beta=T(256)/513,p=0,g;
    T offset,mult,constant,loss;
    Field(const I& r,int axis):g(r){
        check(0<=axis && axis<=4,"parameter axis");
        T* parameter[5]={&A,&B,&beta,&p,&g};
        (*parameter[axis])[3]=1;
        g=g/6400;
        offset=(T(256)-beta*I(513))*I(128)/257;
        mult=beta*I(65664);
        constant=(A*I(256)+B)/257;
        loss=B*(T(1)-A/16384);
    }
    State initial_terms(const State& z)const{
        auto d=z[0]-z[2];
        return {z[0].expjet(),mult*(z[2]+p*d).expjet(),(g*d).expjet()};
    }
    State value(const State& z)const{
        auto [E,K,W]=initial_terms(z);
        T M=offset+K;
        return {(z[1]-B*E/128-M)*(T(1)+M/128).inv(),
                constant-A*z[1]/128-loss*E,(W-T(1))*I(128)};
    }

    State taylor(const State& z,const I& h,int N,bool last)const{
        vector<T> e(N),k(N),w(N),dx(N),dy(N),dv(N),dw(N);
        auto init=initial_terms(z);
        e[0]=init[0];k[0]=init[1];w[0]=init[2];
        T rec=(T(1)+(offset+k[0])/128).inv(),H=z[1];
        State sum=z;
        for(int i=0;i<N;++i){
            T den;
            for(int j=1;j<=i;++j)den.mac(k[j],dx[i-j]);
            dx[i]=((H-B*e[i]/128-k[i]-(i==0?offset:T()))*h-den/128)*rec;
            dy[i]=(w[i]-T(i==0))*I(128)*h;
            H=(((i==0?constant:T())-A*H/128-loss*e[i])*h)/(i+1);
            if(i+1==N && last)return {dx[i]/N,H,dy[i]/N};
            if(!last){sum[0]+=dx[i]/(i+1);sum[1]+=H;sum[2]+=dy[i]/(i+1);}
            if(i+1==N)break;
            T diff=dx[i]-dy[i];
            dw[i]=g*diff;
            dv[i]=dy[i]+p*diff;
            T u,v,t;
            for(int j=0;j<=i;++j){
                u.mac(e[j],dx[i-j]);v.mac(k[j],dv[i-j]);t.mac(w[j],dw[i-j]);
            }
            e[i+1]=u/(i+1);k[i+1]=v/(i+1);w[i+1]=t/(i+1);
        }
        return sum;
    }

    State enclosure(const State& z,const I& h)const{
        State box=z;
        const I time(0,h.u);
        for(int iter=0;iter<32;++iter){
            State next;
            auto v=value(box);
            bool ok=true;
            for(int i=0;i<3;++i)for(int j=0;j<10;++j){
                I x=z[i][j]+time*v[i][j];
                auto& b=box[i][j];
                if(x.l<=b.l||x.u>=b.u)ok=false;
                mpz_class pad=((x.u-x.l)>>3)+16;
                next[i][j]=I(x.l-pad,x.u+pad);
            }
            if(ok)return box;
            box=next;
        }
        throw runtime_error("directional tube");
    }

    State end(const Vec& q,int panels,int order)const{
        I h=q[2]/panels;
        check(h.l>0,"positive duration");
        State z=initial<I,10>(q);
        for(int i=0;i<panels;++i){
            auto box=enclosure(z,h);
            auto tail=taylor(box,h,order,true);
            z=taylor(z,h,order-1,false);
            for(int j=0;j<3;++j)z[j]+=tail[j];
        }
        return z;
    }
};


I det4(const Mat& a){
    I sum;
    for(int j=0;j<4;++j){
        array<V<I>,3> rows;
        for(int k=0;k<3;++k){
            int col=0;
            for(int r=0;r<4;++r)if(r!=j)rows[k][col++]=a[k+1][r];
        }
        I m=a[0][j]*det3(rows[0],rows[1],rows[2]);
        if(j%2==0)sum+=m;else sum-=m;
    }
    return sum;
}
bool overlap(const I& a,const I& b){return a.l<=b.u&&b.l<=a.u;}
bool strict(const I& a){return a.l>0||a.u<0;}

// Partial of the four shooting equations at fixed (H,y,L,r) for a model parameter.
// Axis 4 varies r itself, giving a consistency test against the earlier formulation.
Vec column(const Vec& q,const Result<I>& ref,int axis,int panels,int order){
    Field f(q[3],axis);
    auto z=f.end(q,panels,order);
    auto v=f.value(z);
    V<I> a,b,c,da,db,dc;
    Vec part;
    auto first=initial<I,10>(q);
    for(int i=0;i<3;++i){
        check(overlap(z[i][0],first[i][0]),"period consistency");
        a[i]=z[i][1]-first[i][1];
        b[i]=z[i][2]-first[i][2];
        c[i]=v[i][0];
        check(overlap(a[i],ref.jac[i][0])&&overlap(b[i],ref.jac[i][1])&&
              overlap(c[i],ref.jac[i][2]),"first derivatives");
        da[i]=z[i][6];
        db[i]=z[i][8];
        dc[i]=v[i][3];
        part[i]=z[i][3];
    }
    part[3]=det3(da,b,c)+det3(a,db,c)+det3(a,b,dc);
    return part;
}
struct Answer{Vec gamma,period;};
Answer test(const Vec& q,int panels,int order,int which){
    auto ref=march<10>(q,panels,order);
    auto M=ref.jac;
    I det=det4(M);
    check(strict(det),"augmented Jacobian");
    check(ref.speed.u<0,"transverse section");
    for(const auto& a:ref.v)check(a.l<=0&&0<=a.u,"fold consistency");
    auto r=column(q,ref,4,panels,order);
    for(int j=0;j<4;j++)check(overlap(r[j],M[j][3]),"r derivative");
    std::cout<<(which?"upper":"lower")<<" panels "<<panels<<" order "<<order
             <<" determinant "<<fmt(det,16)<<std::endl;
    const char* name[]={"A","B","beta","p"};
    Answer result;
    for(int k=0;k<4;k++){
        Vec v=column(q,ref,k,panels,order);
        auto solve=[&](int col){
            Mat N=M;
            for(int j=0;j<4;j++)N[j][col]=-v[j];
            return det4(N)/det;
        };
        result.gamma[k]=solve(3)/6400;
        result.period[k]=solve(2)*I(128);
        std::cout<<"axis "<<name[k]<<" gamma "<<fmt(result.gamma[k],16)
                 <<" period "<<fmt(result.period[k],12)
                 <<" H "<<fmt(solve(0),14)<<" y "<<fmt(solve(1),14)<<std::endl;
    }
    return result;
}
Vec read_seed(const string& path,int which){
    std::ifstream input(path);
    I a=I::decimal("0."+std::string(21,'0')+"1");
    Vec q;
    int next=0;
    for(int k=0;k<4+which;k++){
        string value;
        check(bool(input>>value),"seed");
        I x=I::decimal(value);
        if(which&&k==3)check(x.l==0&&x.u==0,"p=0");
        else q.at(next++)=x+I(-a.u,a.u);
    }
    string extra;
    check(next==4&&!(input>>extra),"seed end");
    return q;
}
int main(int argc,char** argv){
    try{
        check(argc==3,"two seeds required");
        array<Vec,2> seed={read_seed(argv[1],0),read_seed(argv[2],1)};
        for(int pass=0;pass<2;pass++){
            Answer endpoints[2];
            for(int i=0;i<2;i++)endpoints[i]=test(seed[i],288+32*pass,40+2*pass,i);
            Mat jac={endpoints[0].gamma,endpoints[1].gamma,endpoints[0].period,endpoints[1].period};
            I full=det4(jac);
            std::cout<<"boundary and period determinant "<<fmt(full,15)<<std::endl;
            check(strict(full),"rank four");
        }
        std::cout<<"PASS boundary and period derivatives\n";
    }catch(const std::exception& e){
        std::cerr<<"FAIL "<<e.what()<<"\n";
        return 1;
    }
}
