// Common finite decision test at every phase for step 64 and all offsets.
// See UNIVERSAL.md for the entry and timing estimates.
#include "match.hpp"
using namespace fit;
namespace {
constexpr int bins=32;
const I w=I(32)/bins;
using Sites=array<Map,bins>;
using Delay=array<J<I,4>,bins>;
struct Band{ Sites value;Delay cost; };
// Log readings for all offsets c-w to c+w. Each panel also encloses
// the rate spread for trajectories within the domain during that panel.
Band window(const MV&z,M time,int steps,const B&r){
    Band win;
    I first=w-I(32);
    MV y=fly(z,time+M(first),steps);
    for(int k=0;k<bins;k++){
        auto box=symtube(init<1>(range(y)),I(w)/128);
        auto b=val(box);
        check(b[1].l>-90*I::scale&&b[0].u<5*I::scale,"window tubes");
        B f=rhs(b);
        I W=I(1)+f[2]/128;
        I acc=W*(f[0]-f[2])/(640*128);
        M slope=y[0]-y[2];
        Map linearPart(slope,r);
        slope.c[0]=0;
        for(int i=0;i<3;i++)slope.c[1+i]=0;
        I lip=w*mag(W)/640;
        win.cost[k][0]=lip*I(2)*mag(slope.range())+w*w*I(0,acc.u-acc.l)/2;
        for(int i=0;i<3;i++)win.cost[k][i+1]=lip*mag(linearPart.lin[i]);
        win.value[k]=Map(y[2],r);
        if(k+1<bins)y=adv(y,M(I(w)/64),16);
    }
    return win;
}
struct Relative{
    Match match;
    V<J<I,4>> delta;
    Relative(int n,const Band&a,const Band&b,const Band&c,int k,const Chain&steps):
        match(n,{a.value[k],b.value[k],c.value[k]},steps),delta{a.cost[k],b.cost[k],c.cost[k]}{}
    // Both trajectories satisfy the same equations. Subtract off the
    // true equations before applying the linear inverse of the chain.
    void narrow(List&boxes,const List&base,const I&tol,int rounds)const{
        int m=match.m,n=match.n;
        check(int(boxes.size())>=n+1&&int(boxes.size())>=m&&int(base.size())>=m&&int(base.size())>=n+1,"inputs");
        List fixed(m+1);
        for(int k=0;k<3;k++){
            int i=k==2?n:0;
            fixed[0][k]=ball(tol+delta[k][0])+match.data[k].rem(base[i]);
        }
        for(int i=0;i<m;i++)for(int k=0;k<3;k++)fixed[i+1][k]=-match.step[i][k].rem(base[i]);
        for(int iter=0;iter<rounds;iter++){
            List a=fixed;
            for(int k=0;k<3;k++){
                int i=k==2?n:0;
                for(int u=0;u<3;u++)a[0][k]+=ball(delta[k][u+1]*boxes[i][u]);
                a[0][k]-=match.data[k].rem(base[i]+boxes[i]);
            }
            for(int i=0;i<m;i++)for(int k=0;k<3;k++)a[i+1][k]+=match.step[i][k].rem(base[i]+boxes[i]);
            for(int i=0;i<=m;i++){
                B h{};
                for(int j=0;j<=m;j++)h=h+mul(match.weights[i][j],a[j]);
                if(size_t(i)==boxes.size())boxes.push_back(h);
                else for(int k=0;k<3;k++)boxes[i][k]=intersect(boxes[i][k],h[k]);
            }
        }
    }
};
using Group=array<List,bins>;
B envelope(const Group&g,size_t i){
    B y{};
    for(const auto&b:g)y=sup(y,ab(b.at(i)));
    return y;
}
const B launch=lens(".000342",".000502",".000001");
const B seedBox=lens(".078",".109",".015");
struct Engine{
    Orbit o;
    B ref;
    List base;
    Group input;
    explicit Engine(const string&file):o(file),ref(reference(o)){
        MV start=vary(launch);start[2]=M(0);
        auto motion=mark(o,start);
        // Bounds over the true reference phase and all possible offsets.
        I early=0,late=I(128),ytop=I(-30),yinside=I(-30),xmin=I(0),xmax=I(-30),vel=0;
        for(int t=0;t<1248;t+=4){
            if(t>=480){
                auto reg=val(symtube(init<1>(range(motion)),I(1)/32));
                auto f=rhs(reg);
                inner(reg[2],"-17","-12.75","y window");
                ytop=maxup(ytop,I(reg[2].u,reg[2].u));
                if(t<672)early=maxup(early,f[0]/128);
                if(t>=1056)late.l=late.u=std::min(late.l,f[0].l);
                vel=maxup(vel,mag(f[2]/128));
                if(t>=672&&t<1120){
                    yinside=maxup(yinside,I(reg[2].u,reg[2].u));
                    xmin.u=xmin.l=std::min(xmin.l,reg[0].l);
                    xmax=maxup(xmax,I(reg[0].u,reg[0].u));
                }
            }
            if(t==896)base.push_back(range(motion)-ref);
            motion=adv(motion,M(I(1)/32),16);
        }
        check(vel.u<dec(".014").l&&early.u<dec(".008").l&&late.l>(dec(".030")*I(128)).u,"true rates");
        check(yinside.u<dec("-15.10").l&&xmin.l>I(-22).u&&xmax.u<I(-12).l,"inner region");
        cout<<"window true Y upper "<<fmt(ytop,8)<<" speed "<<fmt(vel,8)<<" x slopes "<<fmt(early,8)<<" "<<fmt(late/128,8)<<endl;
        cout<<"inner Y upper "<<fmt(yinside,8)<<" x range "<<fmt(hull(xmin,xmax),8)<<endl;
        cout<<"true at 896 "<<show(base[0],9)<<endl;
        // Each row bounds the indicated true section error and clock.
        for(auto b:{lens(".000493",".000029",".098"),lens(".000769",".000004",".184"),
                lens(".001315",".000004",".315"),lens(".002255",".000006",".539"),
                lens(".003869",".000010",".923"),lens(".006639",".000017","1.583")})base.push_back(box(b));
        for(auto &v:input)v={box(seedBox)};
    }
    Band begin(const B&r,int t)const{return window(at896(ref,vary(r)),M(t-896),std::max(6,(std::abs(t-896)+39)/8),r);}
    void trim(const B&r,int a,int b){
        auto p=begin(r,a),q=begin(r,b),s=begin(r,896);
        for(int k=0;k<bins;k++){
            Relative matcher(0,p,q,s,k,{});
            matcher.narrow(input[k],base,dec(".010"),7);
        }
        cout<<"trim "<<a<<" "<<b<<" pairwise radii "<<show(envelope(input,0),9)<<endl;
    }
    void run(){
        trim(lens(".085",".115",".018"),704,1088);
        trim(lens(".060",".120",".017"),512,1216);
        trim(lens(".040",".049",".016"),384,1344);
        trim(lens(".025",".018",".013"),256,1408);
        const B smallBox=lens(".023",".015",".015"),r=lens(".022",".00135","3.7");
        Band a=begin(smallBox,256),b=begin(smallBox,1472);
        auto reach=pack(firstMark(o,ref,vary(smallBox)),smallBox);
        auto X=vary(r);
        auto advance=pack(nextMark(o,X),r);
        Chain chain={reach};
        int samples[]={896,3008,4608,6208,7808,9344,10944};
        Group half=input,full=input;
        for(int i=0;i<=6;i++){
            int t=samples[i];
            M target=M(I(t)-I(i*128)*o.L)+X[2];
            if(i)inner(target.range(),"1200","1510","nominal sample");
            if(i>=5){
                int j=i-4;
                for(int end=t-320;end<=t-192;end+=64){
                    M T=M(I(end)-I(i*128)*o.L)+X[2];
                    inner(T.range(),"900","1510","timing");
                    auto c1=window(mark(o,X),T,200,r);
                    I worst=0,vmax=0,drift=0;
                    for(int k=0;k<bins;k++){
                        Relative m(i,a,b,c1,k,chain);
                        List b0=j==1?half[k]:full[k];
                        m.narrow(b0,base,I(j)*dec(".004976"),7);
                        worst=maxup(worst,mag(b0[2][0]));
                        vmax=maxup(vmax,mag(b0[2][1]));
                        drift=maxup(drift,mag(b0[2][2]));
                    }
                    cout<<"limit "<<j<<" "<<end<<" "<<show({worst,vmax,drift},10)<<endl;
                }
            }
            if(i==6)break;
            auto c=i?window(mark(o,X),target,200,r):begin(smallBox,t);
            for(int k=0;k<bins;k++){
                Relative m(i,a,b,c,k,chain);
                m.narrow(full[k],base,dec(".009952"),7);
                m.narrow(half[k],base,dec(".004976"),7);
            }
            cout<<"stage "<<i<<" at "<<t<<" full last "<<show(envelope(full,full[0].size()-1),7)<<endl;
            if(i)cout<<"stage "<<i<<" second delta full "<<show(envelope(full,2),9)<<" half "<<show(envelope(half,2),9)<<endl;
            if(i==4)cout<<"limit 1 "<<t<<" "<<show(envelope(half,2),10)<<endl;
            if(i==5)cout<<"limit 2 "<<t<<" "<<show(envelope(full,2),10)<<endl;
            if(i<5)chain.push_back(advance);
        }
    }
};
}
int main(int argc,char**argv){
    try{
        check(argc==2,"seed");
        Engine e(argv[1]);e.run();
    }catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<endl;return 1;}
}
