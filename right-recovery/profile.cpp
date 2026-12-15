// The maximum transverse displacement of the two-cycle annulus at its limiting fold.
#include "validate.hpp"
using State=Z<2>;
using Dual=J<I,2>;
using Vector=V<I>;
I square(const I& x){
    I y=x*x;
    return I(std::max(y.l,mpz_class(0)),y.u);
}
I root(const I& x){
    check(x.l>=0,"square root");
    mpz_class a=x.l*I::scale,b=x.u*I::scale,lo,hi;
    mpz_sqrt(lo.get_mpz_t(),a.get_mpz_t());
    mpz_sqrt(hi.get_mpz_t(),b.get_mpz_t());
    return I(lo,hi+1);
}
I norm2(const Vector& x){return square(x[0])+square(x[1])+square(x[2]);}
I dot(const Vector& x,const Vector& y){return x[0]*y[0]+x[1]*y[1]+x[2]*y[2];}
Vector cross(const Vector& a,const Vector& b){
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
Vector add(const Vector& a,const Vector& b){return {a[0]+b[0],a[1]+b[1],a[2]+b[2]};}
struct Rate{I value,derivative;bool bounded;};
Rate rate(const State& z,const Dual& g){
    State d=field(z,g);
    Vector F,U,T;
    for(int i=0;i<3;i++){F[i]=d[i][0];U[i]=z[i][1];T[i]=d[i][1];}
    I den=norm2(F);
    if(den.l<=0)return {{},{},false};
    State e=z;
    for(int i=0;i<3;i++)e[i][1]=F[i];
    auto f=field(e,g);
    Vector A{f[0][1],f[1][1],f[2][1]};
    auto n=cross(F,U),dn=add(cross(A,U),cross(F,T));
    I v=norm2(n)/den;
    I dv=I(2)*(dot(n,dn)-v*dot(F,A))/den;
    return {v,dv,true};
}
State advance(const State& z,const State& b,const Dual& g,const I& step,int n){
    auto tail=series(b,g,step,n,true);
    auto p=series(z,g,step,n-1,false);
    for(int j=0;j<3;j++)p[j]+=tail[j];
    return p;
}
struct Maximum{
    int pieces=0,depth=0,samples=0;
    I value;
    I tolerance=I::decimal(".000000000005");
    void observe(const State& z,const Dual& g){
        auto v=rate(z,g);
        check(v.bounded,"point velocity");
        ++samples;
        if(v.value.l>value.l)value.l=v.value.l;
        if(v.value.u>value.u)value.u=v.value.u;
    }
    void enclose(const State& z,const State& b,const Dual& g,const I& step,int level=0){
        ++pieces;depth=std::max(depth,level);
        auto v=rate(b,g);
        if(v.bounded){
            if(v.derivative.l>0||v.derivative.u<0||v.value.u<=value.l)return;
            auto left=rate(z,g);
            check(left.bounded,"left point");
            mpz_class hi=std::min(v.value.u,(left.value+I(0,step.u)*v.derivative).u);
            if(hi<=value.l+tolerance.u){value.u=std::max(value.u,hi);return;}
        }
        check(level<40,"refinement");
        auto half=step/2;
        auto first=tube(z,g,half);
        auto mid=advance(z,first,g,half,22);
        observe(mid,g);
        auto second=tube(mid,g,half);
        enclose(z,first,g,half,level+1);
        enclose(mid,second,g,half,level+1);
    }
};
void compute(const Vec& box,bool lower,int panels,int n){
    auto proof=march<10>(box,panels,n);
    const Mat& J=proof.jac;
    Vector a,b,c,d;
    for(int i=0;i<3;i++){
        a[i]=J[i][0];b[i]=J[i][1];c[i]=J[i][2];d[i]=J[i][3];
    }
    I det=det3(b,c,d);
    I aug=-J[3][0]*det+J[3][1]*det3(a,c,d)-J[3][2]*det3(a,b,d)+J[3][3]*det3(a,b,c);
    check(lower?(det.u<0&&aug.l>0):(det.l>0&&aug.u<0),"fold signs");
    I k=-det3(a,c,d)/det;
    I kappa=(lower?aug:-aug)/(I(2)*det*det);
    State z=initial<I,2>(box);
    z[1][1]=1;z[2][1]=k;
    Dual g=parameter<I,2>(box);
    Maximum m;
    vector<State> nodes{z},boxes;
    I step=box[2]/panels;
    m.observe(z,g);
    for(int j=0;j<panels;++j){
        auto b=tube(z,g,step);
        z=advance(z,b,g,step,n);
        nodes.push_back(z);boxes.push_back(b);
        m.observe(z,g);
    }
    std::cout<<"panels "<<panels<<" order "<<n<<" mesh maximum "<<fmt(m.value,14)<<std::endl;
    for(int j=0;j<panels;++j)
        m.enclose(nodes[j],boxes[j],g,step);
    std::cout<<"enclosures "<<m.pieces<<" depth "<<m.depth<<" samples "<<m.samples<<"\n"
             <<"max squared length "<<fmt(m.value,14)<<"\n"
             <<"max transverse length "<<fmt(root(m.value),13)<<"\n"
             <<"sqrt coefficient "<<fmt(I(80)*root(m.value/kappa),12)<<std::endl;
}
int main(int argc,char**argv){
    try{
        check(argc==1||(argc==2&&string(argv[1])=="lower"),"unknown fold");
        const bool lower=argc==2;
        Vec box;
        I r=I::decimal("0."+std::string(21,'0')+"1");
        for(int i=0;i<(lower?4:5);i++){
            string s;
            check(bool(std::cin>>s),"fold seed");
            I v=I::decimal(s);
            if(!lower&&i==3){check(v.l==0 && v.u==0,"nonzero p");continue;}
            box[i<3?i:3]=v+I(-r.u,r.u);
        }
        string extra;
        check(!(std::cin>>extra),"trailing data");
        compute(box,lower,288,40);
        compute(box,lower,320,42);
    }catch(const std::exception& e){std::cerr<<e.what()<<std::endl;return 2;}
    return std::cout.good()?0:3;
}
