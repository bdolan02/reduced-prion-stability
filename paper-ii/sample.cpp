// Long sampling windows, using the mean of the two marks for the clock.
// All state enclosures use the same public interval/Taylor model as flight.cpp.
#include "phase.hpp"
#include "model3.hpp"
namespace samples{
using namespace phase;
using M=passage::M;
using Jet=J<M,3>;using Flow=V<Jet>;
const I stable=dec(".0013"),limit=dec(".069");
constexpr int MULT=2,first=860,last=1692;
constexpr int COUNT=MULT*(last-first);
Z<3> range(const Flow&q){
    Z<3> u;
    for(int i=0;i<3;i++)for(int j=0;j<3;j++)u[i][j]=q[i][j].range();
    return u;
}
struct Sample{
    I slope,third;
    vector<I> D;
};
struct Test{
    vector<Sample> data;
    int n;
    explicit Test(int n):data(COUNT),n(n){
        for(auto&s:data)s.D.resize(n);
    }
    // Start from the decimal chart center, not an assumed exact saddle.
    B chart(){return {I(-1),dec("-4.304472026"),dec("-8.944704379")};}
    void center(){
        auto z=init<1>(chart());
        for(int i=0;i<first/4;i++)z=step(z,I(1)/32,30);
        I h=I(1)/(128*MULT);
        for(auto&s:data){
            auto reg=tube(z,gammaj<1>(),h);
            B a=val(reg),b=rhs(a),g=mul(linear(a),b);
            I W=scalar_exp((a[0]-a[2])/640);
            s.slope=b[2];s.third=mag(W*(g[0]-g[2]+(b[0]-b[2])*(b[0]-b[2])/640)/5);
            z=step(z,reg,h,18);
        }
    }
    void tile(int j,int sign){
        I r=limit/(2*n);
        M u=M(I(sign*(2*j+1))*r)+M::variable(0,r),v=M::variable(1,stable);
        M k(dec(".403"));auto a=chart();
        Flow z{Jet(-1),Jet(M(a[1])+u),Jet(M(a[2])+k*u+v)};
        z[1][1]=M(1);z[2][1]=k;z[2][2]=M(1);
        for(int p=-first*MULT;p<COUNT;){
            int m=(p<0||(p>=(960-first)*MULT&&p<(1560-first)*MULT))?4*MULT:1;
            I h=I(m)/(128*MULT);
            auto reg=tube(range(z),gammaj<3>(),h);
            if(p>=0){
                I U=reg[2][1],V=reg[2][2];
                small(U,"6","derivative u");small(V,"4","derivative v");
                I low=U-dec(".018")*mag(V);
                for(int i=p;i<p+m;i++){
                    auto&x=data.at(i).D.at(j);
                    x=(sign<0?low:hull(x,low));
                }
            }
            int order=m==1?13:21;
            auto rem=series(reg,gammaj<3>(),h,order,true);
            z=series(z,Jet(M(1)/640),M(h),order-1,false);
            for(int i=0;i<3;i++)for(int k=0;k<3;k++)z[i][k]+=M(rem[i][k]);
            p+=m;
        }
    }
    void accumulate(){
        for(int j=0;j<n;j++){tile(j,-1);tile(j,1);}
        for(auto&s:data)for(int j=1;j<n;j++)s.D[j]=hull(s.D[j],s.D[j-1]);
    }
    void check_window(I b,I c,I ratio,int left,int right){
        // b <= B <= c, 1 <= D/B <= ratio. The confined-state correction
        // in each coordinate is <10^-7 by index 4. It costs <2*10^-6 in y.
        I D=ratio*c;
        int pad=0;
        while(I(pad).l<(I(64*MULT)*D).u)++pad;
        const int pieces=16;
        vector<int> indices;
        for(int l=1;l<=pieces;l++){
            int j=0;
            while((limit*I(j+1)/n).l<(tiny(7)+c*I(l)/pieces).u)++j;
            check(j<n,"spatial cover");
            indices.push_back(j);
        }
        I worst=I(1),widest;
        int where=0;
        vector<int> counts(n);
        for(auto x:indices)counts.at(x)++;
        for(int i=(left-first)*MULT;i<(right-first)*MULT;i++){
            check(i>=pad&&i+pad<COUNT,"temporal cover");
            I maxThird,avg;
            for(int p=i-pad;p<=i+pad;p++)maxThird=maxup(maxThird,data.at(p).third);
            for(int k=0;k<n;k++)if(counts[k]){
                I span=data.at(i).D.at(k);
                for(int p=i-pad;p<=i+pad;p++)span=hull(span,data.at(p).D.at(k));
                avg+=I(counts[k])*span/pieces;
            }
            I temporal=data.at(i).slope-maxThird*D*D/24;
            I x=avg+I(I::scale,ratio.u)*temporal;
            I z=I(b.l,c.u)*x-I(2)*tiny(6);
            if(z.l<worst.l){where=i;worst=z;widest=x;}
        }
        cout<<"mean clock "<<left<<" "<<right<<" B "<<fmt(I(b.l,c.u),6)<<" ratio upper "<<fmt(ratio,4)
            <<" pad "<<pad<<" min at "<<fmt(I(first)+I(where)/MULT,2)<<" log gap lower "
            <<fmt(I(worst.l,worst.l),9)<<" slope lower "<<fmt(I(widest.l,widest.l),8)<<endl;
        check(worst.l>dec(".01").u,"window excess");
    }
    void run(){
        center();accumulate();
        for(int j=0;j<3;j++){
            I a=dec(".0212")+I(j)*dec(".0056"),b=a+dec(".0056");
            check_window(a,b,dec("2.31"),900,1677);
        }
        for(int j=0;j<6;j++){
            I a=dec(".038")+I(j)*dec(".0051"),b=a+dec(".0051");
            check_window(a,b,dec("2.26"),882,1679);
        }
        cout<<"PASS two mean-clock windows, tiles "<<2*n<<endl;
    }
};
}
int main(int argc,char**argv){
    try{
        check(argc==2||argc==3,"usage: sample return.txt [half-grid]");
        int n=argc==3?std::stoi(argv[2]):6;
        check(n>0&&n<=64,"tiles");
        samples::Test(n).run();
    }catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<std::endl;return 1;}
}
