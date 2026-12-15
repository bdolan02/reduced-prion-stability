// Upper threshold for the same parameters as fold-threshold/sensitivity.cpp.
// Two pairs of parameter derivatives, each with an independent r column.
#include "validate.hpp"

using T=J<I,4>;
using State=V<T>;

struct Field{
    T A=1,B=1,beta=T(256)/513,p=0,g;
    T offset,mult,constant,loss;
    Field(const I& r,int pair):g(r){
        if(pair==0){A[1]=1;B[2]=1;}
        else{beta[1]=1;p[2]=1;}
        g[3]=1;g=g/6400;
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
            for(int i=0;i<3;++i)for(int j=0;j<4;++j){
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
        State z{T(-1),T(q[0]),T(q[1])};
        for(int i=0;i<panels;++i){
            auto box=enclosure(z,h);
            auto tail=taylor(box,h,order,true);
            z=taylor(z,h,order-1,false);
            for(int j=0;j<3;++j)z[j]+=tail[j];
        }
        return z;
    }
};

void test(const Vec& q,int panels,int order){
    auto ref=march<4>(q,panels,order);
    V<I> b,c,d;
    for(int i=0;i<3;++i){
        b[i]=ref.jac[i][1];c[i]=ref.jac[i][2];d[i]=ref.jac[i][3];
    }
    I D=det3(b,c,d);
    check(D.l>0,"right determinant");
    std::cout<<"panels "<<panels<<" order "<<order<<"\n";
    const char* names[]={"A","B","beta","p"};
    V<I> start{-1,q[0],q[1]};
    for(int pair=0;pair<2;++pair){
        auto z=Field(q[3],pair).end(q,panels,order);
        for(int i=0;i<3;++i){
            check(z[i][0].l<=start[i].u && z[i][0].u>=start[i].l,"closure");
            check(z[i][3].l<=d[i].u && z[i][3].u>=d[i].l,"r column");
        }
        for(int j=1;j<=2;++j){
            V<I> part{z[0][j],z[1][j],z[2][j]};
            I slope=-det3(b,c,part)/D/6400;
            std::cout<<"d gamma / d "<<names[2*pair+j-1]<<" "<<fmt(slope,13)<<"\n";
            check(slope.l>0||slope.u<0,"sign");
        }
    }
}

int main(int argc,char** argv){
    try{
        check(argc==2,"fold seed required");
        std::ifstream input(argv[1]);
        Vec q;
        I s=I::decimal("0."+std::string(21,'0')+"1");
        for(int i=0;i<5;++i){
            string value;
            check(bool(input>>value),"right fold seed");
            I z=I::decimal(value);
            if(i==3){check(z.l==0 && z.u==0,"nonzero p");continue;}
            q[i<3?i:3]=z+I(-s.u,s.u);
        }
        string extra;
        check(!(input>>extra),"seed end");
        test(q,288,40);
        test(q,320,42);
        std::cout<<"PASS upper threshold derivatives\n";
    }catch(const std::exception& e){
        std::cerr<<"FAIL "<<e.what()<<"\n";
        return 1;
    }
}
