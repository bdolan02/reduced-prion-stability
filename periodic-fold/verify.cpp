#include "validate.hpp"
void certify(const Result<I>&point,const Result<I>&region,const I&rad,int n){
    const auto& J=region.jac;
    auto C=inverse_midpoint(J,n);
    for(int i=0;i<n;i++){
        I e,d;
        for(int j=0;j<n;j++){
            e+=C[i][j]*point.v[j];
            I r(i==j);
            for(int k=0;k<n;k++)r-=C[i][k]*J[k][j];
            d+=magnitude(r);
        }
        I total=magnitude(e)/rad+d;
        std::cout<<"row "<<i+1<<" |C F(center)|/radius + defect "<<fmt(total,12)<<"\n";
        check(total.u<I::scale,"failed contraction");
    }
    check(region.speed.u<0,"section speed");
    std::cout<<"x' "<<fmt(region.speed)<<"\ntrace "<<fmt(region.tr)<<"\ndeterminant "<<fmt(region.det)<<"\n";
    check(region.det.l>0&&region.det.u<I::scale,"transverse determinant");
    if(n==4){
        V<I>a,b,c,d;
        for(int i=0;i<3;i++){a[i]=J[i][0];b[i]=J[i][1];c[i]=J[i][2];d[i]=J[i][3];}
        I B=det3(b,c,d),R=-J[3][0]*B+J[3][1]*det3(a,c,d)-J[3][2]*det3(a,b,d)+J[3][3]*det3(a,b,c);
        check((B.l>0||B.u<0)&&R.l>0,"fold signs");
        I curvature=R/(B*B)/6400;
        std::cout<<"det B "<<fmt(B)<<"\ndet augmented "<<fmt(R)<<"\nd2 gamma/dH0^2 "<<fmt(curvature)<<"\nminimum fold\n";
    }else{
        I t=region.tr,d=region.det,disc=t*t-I(4)*d,cp=I(1)-t+d;
        check(t.l>0&&disc.l>0&&(cp.u<0||(t.u<2*I::scale&&cp.l>0)),"multiplier test");
        std::cout<<"characteristic(1) "<<fmt(cp)<<"\n"<<(cp.l>0?"attractor":"saddle")<<"\n";
    }
}
int main(int argc,char**argv){
    try{
        check(argc==6,"usage: verify seed dimension panels order decimal_radius_exponent");
        auto number=[](string s){
            check(!s.empty()&&s.find_first_not_of("0123456789")==string::npos,"integer");
            return std::stoi(s);
        };
        int n=number(argv[2]),steps=number(argv[3]),order=number(argv[4]),p=number(argv[5]);
        check((n==3||n==4)&&steps>=16&&steps<=10000&&order>=3&&order<=128&&p>0&&p<=60,"input range");
        std::ifstream in(argv[1]);
        Vec center,box;
        I rad=I::decimal("0."+string(p-1,'0')+"1");
        for(int i=0;i<4;i++){
            string s;check(bool(in>>s),"missing seed");
            center[i]=box[i]=I::decimal(s);
            if(i<n)box[i]+=I(-rad.u,rad.u);
        }
        string junk;check(!(in>>junk),"extra seed data");
        std::cout<<"dimension "<<n<<" panels "<<steps<<" order "<<order<<" radius 10^-"<<p<<"\n";
        std::cout<<"gamma "<<fmt(box[3]/6400,24)<<"\nperiod "<<fmt(box[2]*I(128),18)<<"\n";
        auto point=march<3>(center,steps,order);
        auto region=n==3?march<3>(box,steps,order):march<10>(box,steps,order);
        certify(point,region,rad,n);
        std::cout<<"PASS\n";
    }catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<"\n";return 1;}
}
