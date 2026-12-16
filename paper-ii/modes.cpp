// Observability of the exact separating cycle, in original-time panels.
#include "phase.hpp"
#include <vector>
namespace modes {
using namespace phase;
constexpr int n=512;
struct Cell {B z; A full,end; B reg;};
using Vec=std::vector<I>;
Vec Y[3]; I scaling[3];int counter=0;
int sign(const I&a){return a.l>0?1:(a.u<0?-1:0);}
void mode(const Orbit&o,const std::vector<Cell>&g,const I&eig,B dir,const string&name){
    const int num=counter++;scaling[num]=eig;
    B d=dir;
    int possible=0,roots=0;
    cout<<name<<" "<<fmt(eig,16)<<" eigenvector "<<show(d,14)<<endl;
    for(int k=0;k<n;k++){
        B v=mul(g[k].full,d),next=mul(g[k].end,d);
        Y[num].push_back(v[2]);
        check(sign(d[2])&&sign(next[2]),"node");
        if(!sign(v[2])){
            ++possible;
            // dy'/dinitial=W (dx-dy)/5 in scaled time.
            check(sign(v[0]-v[2]),"mode derivative "+name+" cell "+to_string(k)+" v "+show(v,5));
            if(sign(d[2])!=sign(next[2])){
                constexpr int expected[3][2]={{30,311},{33,267},{13,422}};
                check(roots<2&&k==expected[num][roots],"zero panel");
                ++roots;
                cout<<"root "<<name<<" "<<k<<" direction "<<sign(next[2])
                    <<" interval "<<fmt((I(128)*o.L/n)*I(I(k).l,I(k+1).u),5)
                    <<" slope factor "<<fmt(v[0]-v[2],6)<<endl;
                check(sign(next[2])==sign(v[0]-v[2]),"orientation");
            }
        }else check(sign(d[2])==sign(next[2]),"continuity");
        d=next;
    }
    for(auto &a:d-eig*dir) check(!sign(a),"monodromy");
    check(roots==2,"must have two zeros");
    cout<<"total "<<name<<" possible "<<possible<<" roots "<<roots<<endl;
}
void aliases(const std::vector<Cell>&g){
    auto shifted=[](int m,int i){
        int k=i+n/2;
        return k<n?Y[m][k]:scaling[m]*Y[m][k-n];
    };
    auto possible=[&](int j,int k){
        auto a=g[j].reg,b=g[k].reg;
        return sign(a[2]-b[2])==0&&sign(a[0]-a[2])*sign(b[0]-b[2])<=0;
    };
    int candidates=0;I lower[2]={I(100),I(100)};
    for(int j=0;j<n;j++)for(int k=j;k<n;k++){
        if(!possible(j,k)||!possible((j+n/2)%n,(k+n/2)%n))continue;
        // In particular the two linear-response zero panels cannot be aliases.
        check(172<=j && j<=178 && 428<=k && k<=434,"alias location");
        candidates++;
        for(int m:{1,2}){
            I det=Y[m][j]*shifted(m,k)-Y[m][k]*shifted(m,j);
            check(sign(det),"alias "+to_string(j)+" "+to_string(k)+" mode "+to_string(m)+" "+fmt(det,7));
            if(sign(det)<0)det=-det;
            if(det.l<lower[m-1].l)lower[m-1]=I(det.l,det.l);
        }
    }
    check(candidates==11 && lower[0].l>I(41).u&&lower[1].l>dec(".026").u,"alias lower bounds");
    cout<<"alias first 172..178 second 428..434"<<endl;
    cout<<"alias candidates "<<candidates<<" min determinants "<<fmt(lower[0],9)<<" "<<fmt(lower[1],9)<<endl;
}
void run(const string&path){
    Orbit o(path);
    I h=o.L/n;
    std::vector<Cell> g;
    B z=o.s;A j=eye();
    for(int i=0;i<n;i++){
        auto x=init<4>(z),u=tube(x,gammaj<4>(),h);
        auto r=step(x,u,h,44);
        g.push_back({z,jac(u),jac(r),val(u)});
        z=val(r);j=mul(jac(r),j);
    }
    for(auto &a:z-o.s)check(!sign(a),"periodic");
    Linear l(o,j);
    B H=j[1]-(o.f[1]/o.f[0])*j[0],Y=j[2]-(o.f[2]/o.f[0])*j[0];
    auto lift=[&](const I&lam,const B&v){
        check(!sign(dot(H,v)-lam*v[1])&&!sign(dot(Y,v)-lam*v[2]),"section vector");
        return v+(dot(j[0],v)/(o.f[0]*(lam-I(1))))*o.f;
    };
    mode(o,g,1,o.f,"neutral");
    mode(o,g,l.lambda,lift(l.lambda,{0,1,(l.lambda-H[1])/H[2]}),"unstable");
    mode(o,g,l.mu,lift(l.mu,{0,l.q,1}),"stable");
    aliases(g);
    cout<<"PASS output zero counts and alias tests on "<<n<<" panels"<<endl;
}
}
int main(int argc,char**argv){
    try{
        check(argc==2,"usage modes return.txt");
        modes::run(argv[1]);
    }catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<std::endl;return 1;}
}
