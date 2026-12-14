// Parameterized zero enclosures for the incidence exponent at gamma=1/640.
#include "models.hpp"
constexpr long unit=1000000000000000L;
using Row=array<array<long,7>,4>;
I val(long a){return I(a)/I(unit);}
array<P,4> model(const Row& row){
    array<P,4> q;
    for(int i=0;i<4;i++){
        for(int k=0;k<=P::K;++k){
            P t(val(row[i][k]));
            q[i].c[k]=t.c[0];q[i].e+=t.e;
        }
        q[i].guard();
    }
    return q;
}
void test(const Row& row,int left,int right){
    constexpr int panels=180,order=20,power=8;
    auto q=model(row);
    auto center=family<1>(q,panels,order);
    I rad=I::decimal("0."+string(power-1,'0')+"1");
    for(int i=1;i<4;++i)q[i]+=P(I(-rad.u,rad.u));
    bool middle=left>=-5370&&right<=-5340;
    Result<P> deriv;
    if(middle)family<10>(q,panels,order,&deriv);
    else family<4>(q,panels,order,&deriv);
    auto &J=deriv.jac;
    V<P> a,b,c,d;
    for(int i=0;i<3;++i){
        a[i]=J[i][0];b[i]=J[i][1];c[i]=J[i][2];d[i]=J[i][3];
    }
    P D=det3(a,b,c),B=det3(b,c,d);
    auto det=B.range(),turn=D.range();
    // The model bound holds for every averaged Jacobian in the free cube.
    check(det.l>0,"linear system "+fmt(det,6));
    V<I> y,z,s,w;
    for(int i=0;i<3;++i){y[i]=b[i].range();z[i]=c[i].range();s[i]=d[i].range();w[i]=center.v[i];}
    I ratio;
    for(auto x:{det3(w,z,s),det3(y,w,s),det3(y,z,w)}){
        auto m=magnitude(x/det)/rad;
        if(m.u>ratio.u)ratio=m;
    }
    check(ratio.u<I::scale,"residual "+fmt(ratio,7));
    auto CP=P(1)+deriv.tr+deriv.det;
    check(deriv.speed.range().u<0 && deriv.det.range().u<I::scale && CP.range().l>0,"other stability tests");
    if(middle){
        auto aug=-J[3][0]*B+J[3][1]*det3(a,c,d)-J[3][2]*det3(a,b,d)+J[3][3]*D;
        check(aug.range().u<0,"aug "+fmt(aug.range(),6));
        std::cout<<" aug "<<fmt(aug.range(),5);
    }else if(right<=-5370)check(turn.u<0,"left "+fmt(turn));
    else if(left>=-5340)check(turn.l>0,"right "+fmt(turn));
    else throw runtime_error("segment crosses cut");
    std::cout<<" ratio "<<fmt(ratio,7)<<" B "<<fmt(det,5)<<" D "<<fmt(turn,5);
}
Vec seed(const char* path){
    Vec x;
    std::ifstream in(path);
    for(I& t:x){
        string s;check(bool(in>>s),"missing seed");
        t=I::decimal(s);
    }
    string rest;check(!(in>>rest),"long seed");
    return x;
}

Vec pad(Vec x,bool at_zero){
    const I r=I::decimal("0."+string(21,'0')+"1");
    for(int i=0;i<4;++i){
        if(i==3&&at_zero){
            check(x[i].l==10*I::scale&&x[i].u==10*I::scale,"central gamma");
            x[i]=I(0);   // fourth coordinate is now 640*p
        }else x[i]+=I(-r.u,r.u);
    }
    return x;
}

Vec fold(const Vec& center){
    auto box=pad(center,false);
    I r=I::decimal("0."+string(21,'0')+"1");
    auto point=march<3>(center,320,42);
    auto all=march<10>(box,320,42);
    const auto& J=all.jac;
    Mat C=inverse_midpoint(J,4);
    for(int i=0;i<4;++i){
        I e,d;
        for(int j=0;j<4;++j){
            e+=C[i][j]*point.v[j];
            I v(i==j);
            for(int k=0;k<4;++k)v-=C[i][k]*J[k][j];
            d+=magnitude(v);
        }
        I total=magnitude(e)/r+d;
        check(total.u<I::scale,"point contraction");
        std::cout<<"fold row "<<i+1<<" "<<fmt(total,12)<<"\n";
    }
    check(all.speed.u<0 && all.det.l>0 && all.det.u<I::scale,"fold multipliers");
    check(box[0].l>I::decimal("-5.36").u&&box[0].u<I::decimal("-5.35").l,"fold position");
    check(box[3].l>4*I::scale&&box[3].u<5*I::scale,"fold parameter");
    std::cout<<"p fold "<<fmt(box[3]/640,24)<<"\nperiod "<<fmt(box[2]*I(128),17)
             <<"\nother multiplier "<<fmt(all.det,12)<<std::endl;
    return box;
}

bool contains(const Row& row,const Vec& z){
    I t=(z[0]-val(row[0][0]))/val(row[0][1]);
    if(t.l< -I::scale||t.u>I::scale)return false;
    I radius=I::decimal("0.00000001");
    for(int i=1;i<4;++i){
        I w;
        for(int j=6;j>=0;--j)w=w*t+val(row[i][j]);
        if(magnitude(z[i]-w).u>=radius.l)return false;
    }
    return true;
}

array<long,4> at(const Row& row,int sign){
    array<long,4> v{};
    for(int i=0;i<4;++i)for(int j=0;j<7;++j)v[i]+=row[i][j]*(j%2?sign:1);
    return v;
}

int main(int argc,char**argv){
    try{
        check(argc==4,"arguments");
        const auto turn=fold(seed(argv[1]));
        const auto start=pad(seed(argv[2]),true),finish=pad(seed(argv[3]),true);
        check(start[0].u<turn[0].l&&turn[0].u<finish[0].l,"anchor order");
        bool a=false,b=false,c=false;
        array<long,4> previous{};
        for(int left=-5940;left< -4300;left+=10){
            int u,v;
            check(bool(std::cin>>u>>v)&&u==left&&v==left+10,"independent variable");
            Row r{};
            for(auto& list:r)for(long& x:list)
                check(bool(std::cin>>x)&&x>=-50*unit&&x<=50*unit,"coefficient");
            for(int i=2;i<7;++i)check(!r[0][i],"affine H");
            auto low=at(r,-1),high=at(r,1);
            check(low[0]==u*(unit/1000)&&high[0]==v*(unit/1000),"H endpoints");
            if(left!= -5940)check(low==previous,"join");
            previous=high;
            a|=contains(r,start);b|=contains(r,turn);c|=contains(r,finish);
            std::cout<<u<<" "<<v;
            test(r,u,v);
            std::cout<<" PASS"<<std::endl;
        }
        string rest;
        check(!(std::cin>>rest)&&std::cin.eof()&&!std::cin.bad(),"extra input");
        check(a&&b&&c,"anchors");
        std::cout<<"PASS 164 segments, 163 joins, both p=0 anchors and fold included\n";
    }catch(const std::exception& e){
        std::cerr<<"FAIL "<<e.what()<<"\n";
        return 1;
    }
}
