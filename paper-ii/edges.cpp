// Verify rational phase brackets, using the level and derivative enclosures
// from phase.cpp and bends.cpp. No simulated outcome is used in the sign test.
#include "claims.hpp"
#include <sstream>
namespace phase {
B arc(const B&z,const I&t,int n){
    auto v=init<1>(z);
    for(int i=0;i<n;i++)v=step(v,t/n,32);
    return val(v);
}
B hit(const B&z){
    auto a=init<1>(z);
    I r=dec(".00020");auto b=symtube(a,r);
    I speed=rhs(val(b))[0];I t=ball(r);
    check(speed.u<0&&mag(z[0]+I(1)).u<(-speed*r).l,"bracket");
    for(int i=0;i<15;i++){
        I m=midpoint(t);
        t=intersect(t,m-(step(a,b,m,14)[0][0]+I(1))/speed);
    }
    auto v=val(step(a,b,t,14));v[0]=I(-1);
    return v;
}
I witness(const Orbit&o,int k,int n,int sign,const I&theta){
    const I s=theta/128,d=tiny(n);
    B z=arc(o.s,s,k==1?216:488);
    z[1]+=I(sign)*V0(z)*d/128;
    // Project near the second mark, with no intermediate interval reset.
    B r=hit(arc(z,I(2)*o.L-s,k==1?824:552));
    check(mag(r[1]-o.s[1]).u<tiny(5).l&&mag(r[2]-o.s[2]).u<tiny(5).l,"local");
    I Y=r[2]-o.s[2];
    const I q=qCap();
    const I c=curvatureCap();
    return r[1]-o.s[1]-q*Y-c*Y*Y/2;
}
void run(const string&path,const string&guesses){
    Orbit o(path);std::ifstream in(guesses);
    string line;check(bool(std::getline(in,line)),"header");
    I sum=0;
    for(int i=1;i<=2;i++){
        for(int n=6;n<=9;n++){
            check(bool(std::getline(in,line)),"row");
            std::istringstream row(line);
            string a,b,c,d;
            check(bool(std::getline(row,a,',')&&std::getline(row,b,',')&&std::getline(row,c,',')&&std::getline(row,d,',')),"data");
            check(a==to_string(i)&&b==to_string(n),"index");
            I radius=dec(".00008")*tiny(n),pm[2];
            for(int j=0;j<2;j++){
                int sign=j?-1:1;I m=dec(j?d:c);
                pm[j]=m+ball(radius);
                if(i==1)inner(pm[j],"652.43","652.45","1");else inner(pm[j],"1488.19","1488.21","2");
                I left=witness(o,i,n,sign,m-radius),right=witness(o,i,n,sign,m+radius);
                int orient=(i==1?-1:1)*sign;
                cout<<"band "<<i<<" n "<<n<<" sign "<<(j?"-":"+")<<" "<<fmt(pm[j],15)
                    <<" margins "<<fmt(I(-orient)*left/tiny(2*n+5),8)<<" "<<fmt(I(orient)*right/tiny(2*n+5),8)<<endl;
                check((I(orient)*right).l>0&&(I(orient)*left).u<0,"unresolved edge");
            }
            I w=i==1?pm[1]-pm[0]:pm[0]-pm[1];
            check(w.l>0,"width");if(n==6)sum+=w;
        }
    }
    check(!std::getline(in,line)&&in.eof(),"trailing data");
    cout<<"d=1e-6 both bands width "<<fmt(sum,15)<<" fraction x10^6 "<<fmt(sum/(I(128)*o.L*tiny(6)),11)<<endl;
    cout<<"PASS all 16 edges via 32 sign tests, margins scaled by 10^(2n+5)"<<endl;
}
}
int main(int argc,char**argv){
    try{check(argc==3,"usage: edges return.txt guesses.csv");phase::run(argv[1],argv[2]);}
    catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<std::endl;return 1;}
}
