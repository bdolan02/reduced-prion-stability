#include "models.hpp"
constexpr long denominator=1000000000000000;
using Poly=array<long,7>;
using Curve=array<Poly,4>;
I value(long a){
    return I(a)/I(denominator);
}
array<P,4> model(const Curve&v){
    array<P,4> q;
    for(int i=0;i<4;i++){
        for(int k=0;k<=P::K;k++){
            P t(value(v[i][k]));q[i].c[k]=t.c[0];q[i].e+=t.e;
        }
        q[i].guard();
    }
    return q;
}
I test(const Curve&v,string kind,long left,long right,int p){
    constexpr int steps=175,order=19;
    bool turning=kind=="turn";
    int index=turning?0:3;
    auto q=model(v);
    auto center=family<1>(q,steps,order);
    I R=I::decimal("0."+string(p-1,'0')+"1");
    for(int j=0;j<4;j++)if(j!=index){
        P d(I(-R.u,R.u));q[j]+=d;
    }
    Result<P> obj;
    bool central=turning&&left>=-4080000000000000L&&right<=-4020000000000000L;
    Result<I> region;
    if(!turning)region=family<3>(q,steps,order);
    else if(central)region=family<10>(q,steps,order,&obj);
    else region=family<4>(q,steps,order,&obj);
    Mat J{};
    for(int i=0;i<3;i++)for(int j=0;j<3;j++)J[i][j]=region.jac[i][j+int(turning)];
    auto A=inverse_midpoint(J,3);
    I worst;
    for(int i=0;i<3;i++){
        I e,r;
        for(int j=0;j<3;j++){
            e+=A[i][j]*center.v[j];
            I d(i==j);
            for(int k=0;k<3;k++)d-=A[i][k]*J[k][j];
            r+=magnitude(d);
        }
        I total=magnitude(e)/R+r;
        if(total.u>worst.u)worst=total;
    }
    check(worst.u<I::scale,"contraction "+fmt(worst,6));
    check(region.speed.u<0,"orientation");
    I cp=I(1)-region.tr+region.det;
    check(region.det.u<I::scale&&(I(1)+region.tr+region.det).l>0,"other stability tests");
    if(kind=="stable")check(cp.l>0,"attractor test");
    if(kind=="saddle")check(cp.u<0,"saddle test");
    if(turning){
        const auto& j=obj.jac;
        V<P>a,b,c,d;
        for(int i=0;i<3;i++){a[i]=j[i][0];b[i]=j[i][1];c[i]=j[i][2];d[i]=j[i][3];}
        P B=det3(b,c,d),D=det3(a,b,c);
        check(B.range().u<0,"graph determinant");
        if(central){
            P A=-j[3][0]*B+j[3][1]*det3(a,c,d)-j[3][2]*det3(a,b,d)+j[3][3]*D;
            check(A.range().l>0,"augmented determinant");
            std::cout<<" det_aug="<<fmt(A.range(),5);
        }else if(right<=-4080000000000000L)check(D.range().u<0,"descending branch");
        else if(left>=-4020000000000000L)check(D.range().l>0,"ascending branch");
        else throw runtime_error("straddling central interval");
    }
    return worst;
}
using Mark=array<long,4>;
Mark endmark(const Curve&v,int s){
    Mark m{};
    for(int k=0;k<4;k++)for(int i=0;i<=P::K;i++)m[k]+=v[k][i]*(i%2?s:1);
    return m;
}
bool contains(const Curve&v,int index,int p,const string&name,long twiceR){
    std::ifstream in("seeds/"+name+".txt");
    Vec z;
    I pad=I::decimal("0.0000000000000000000001");
    for(int i=0;i<4;i++){
        string s;check(bool(in>>s),"missing point seed");
        z[i]=I::decimal(s);
        if(i==3&&twiceR){
            check(z[i].l*2==twiceR*I::scale&&z[i].u==z[i].l,"anchor parameter");
        }else z[i]+=I(-pad.u,pad.u);
    }
    const auto& row=v[index];
    I t=(z[index]-value(row[0]))/value(row[1]);
    if(index==3){
        if(2*(row[0]+row[1])==twiceR*denominator)t=I(1);
        else if(2*(row[0]-row[1])==twiceR*denominator)t=I(-1);
        else return false;
    }
    if(t.l< -I::scale||t.u>I::scale)return false;
    I R=I::decimal("0."+string(p-1,'0')+"1");
    for(int i=0;i<4;i++)if(i!=index){
        I y;
        for(int k=P::K;k>=0;k--)y=y*t+value(v[i][k]);
        if(magnitude(z[i]-y).u>=R.l)return false;
    }
    return true;
}
int main(){
    try{
        int count=0;
        for(string kind:{"stable","saddle","turn"}){
            bool turn=kind=="turn";
            int i=turn?0:3;
            long begin=turn?-4860000000000000L:(kind=="stable"?6*denominator:55*denominator/10);
            long end=turn?-3720000000000000L:10*denominator;
            Mark last{};
            bool first=true,anchor1=false,anchor2=false,anchor3=false;
            while(first||last[i]<end){
                string label;check(bool(std::cin>>label)&&label==kind,"segment group");
                Curve v;
                for(auto&row:v)for(auto&x:row){
                    check(bool(std::cin>>x)&&x>=-50*denominator&&x<=50*denominator,"coefficient range");
                }
                for(int k=2;k<=P::K;k++)check(v[i][k]==0,"nonlinear parameter");
                Mark a=endmark(v,-1),b=endmark(v,1);
                check(first?a[i]==begin:last==a,"join");
                check(a[i]<b[i]&&b[i]<=end,"order");
                int p=turn&&a[i]>=-4180000000000000L&&b[i]<=-3920000000000000L?8:7;
                if(turn){
                    anchor1|=contains(v,i,p,"left",12);
                    anchor2|=contains(v,i,p,"fold",0);
                    anchor3|=contains(v,i,p,"right",11);
                }else if(kind=="stable"){
                    anchor1|=contains(v,i,p,"left",12);
                    anchor2|=contains(v,i,p,"stable",16);
                    anchor3|=contains(v,i,p,"start",20);
                }else{
                    anchor1|=contains(v,i,p,"right",11);
                    anchor2|=contains(v,i,p,"saddle",16);
                    anchor3|=contains(v,i,p,"return",20);
                }
                std::cout<<kind<<" "<<a[i]<<" "<<b[i]<<" 10^-"<<p<<std::flush;
                auto r=test(v,kind,a[i],b[i],p);
                std::cout<<" row_max="<<fmt(r,8)<<"\n";
                last=b; first=false;count++;
            }
            check(anchor1&&anchor2&&anchor3,"point containment "+std::to_string(anchor1)+
                  std::to_string(anchor2)+std::to_string(anchor3));
            std::cout<<kind<<" all three anchors contained\n";
        }
        string junk;check(!(std::cin>>junk),"extra input");
        std::cout<<"PASS "<<count<<" segments with exact joins and all anchors\n";
    }catch(std::exception&e){std::cerr<<"FAIL "<<e.what()<<"\n";return 1;}
}
