// Linear equations and rigorous residual bounds for multiple shooting.
#pragma once
#include "fit.hpp"
#include <map>
#include <sstream>
namespace fit{
bool partof(const B&b,const B&r){
    for(int i=0;i<3;i++)if(mag(b[i]).u>r[i].l)return false;
    return true;
}
struct Data{
    std::map<std::pair<int,int>,I> entries;
    explicit Data(const string&file){
        std::ifstream in(file);
        for(int j:{0,1,-1})for(int t=0;t<=(j?36992:16384);t+=64){
            int a=-8,b=-1; string p,q;
            check(bool(in>>a>>b>>p>>q)&&j==a&&t==b,"ledger line");
            check(p.size()>=3&&p.front()=='['&&p.back()==','&&q.size()>=2&&q.back()==']',"brackets");
            I v(dec(p.substr(1,p.size()-2)).l,dec(q.substr(0,q.size()-1)).u);
            check(v.u-v.l<tiny(11).l,"wide reading");
            entries[{a,b}]=v;
        }
        string junk;
        check(!(in>>junk)&&in.eof(),"extra readings");
    }
    I y(int j,int t)const{return entries.at({j,t});}
};
// Every map is in physical input displacements z_i = r_i * ξ_i,
// ξ_i in [-1,1]. Retain all coefficient errors and time remainders.
struct Map{
    M model;
    B r{},lin{};
    I baseValue;
    Map()=default;
    Map(M z,B radius):model(z),r(radius){
        baseValue=dy(z.c[0]);
        for(int i=0;i<3;i++)lin[i]=dy(z.c[passage::index(1,i==0,i==1)])/r[i];
    }
    I rem(const B&x)const{
        check(partof(x,r),"map inputs "+show(x,6)+" vs "+show(r,6));
        array<array<I,passage::K+1>,3> p;
        for(int i=0;i<3;i++){
            p[i][0]=1;
            p[i][1]=intersect(x[i]/r[i],ball(1));
            for(int j=2;j<=passage::K;j++)p[i][j]=p[i][j-1]*p[i][1];
        }
        I u=ball(error(model));
        for(int k=4;k<passage::N;k++)if(model.c[k]){
            auto [d,i,j]=passage::powers[k];
            u+=dy(model.c[k])*p[0][i]*p[1][j]*p[2][d-i-j];
        }
        return u;
    }
};
using Block=V<Map>;
Block pack(const MV&y,const B&r){
    return {Map(y[0],r),Map(y[1],r),Map(y[2],r)};
}
A linear(const Block&b){return {b[0].lin,b[1].lin,b[2].lin};}
B constantRem(const Block&b,const B&x){
    B v;
    for(int i=0;i<3;i++)v[i]=b[i].baseValue+b[i].rem(x);
    return v;
}
A inverse(const A&m){
    const I det=det3(m[0],m[1],m[2]);
    check(det.l>0||det.u<0,"singular system");
    A inv;
    for(int i=0;i<3;i++)for(int j=0;j<3;j++){
        int a=(i+1)%3,b=(i+2)%3,c=(j+1)%3,d=(j+2)%3;
        inv[i][j]=(m[c][a]*m[d][b]-m[c][b]*m[d][a])/det;
    }
    return inv;
}
using Chain=vector<Block>;
using List=vector<B>;
// Observations a,b at stage 0 and c at stage n. T_i links stage i to i+1.
// A further next stage can be enclosed at the same time. All matrices are
// computed from the linear terms only. All nonlinear residuals are independent
// intervals, updated on the current box.
struct Match{
    int n,m;
    Block data;
    Chain step;
    vector<vector<A>> weights;
    Match(int last,Block obs,Chain maps):n(last),m(int(maps.size())),data(obs),step(maps){
        check(n>=0&&(m==n||m==n+1),"chain length");
        vector<vector<A>> transfer(m+1,vector<A>(m+1));
        for(int j=0;j<=m;j++){
            transfer[j][j]=eye();
            for(int k=j;k<m;k++)transfer[k+1][j]=mul(linear(step[k]),transfer[k][j]);
        }
        A h=linear(data);
        h[2]=mul(h[2],transfer[n][0]);
        A inv=inverse(h);
        weights.resize(m+1,vector<A>(m+1));
        for(int i=0;i<=m;i++){
            A R=mul(transfer[i][0],inv);
            weights[i][0]=R;
            for(int j=1;j<=m;j++){
                A L=transfer[i][j]; // zero if j>i
                const B row=mul(data[2].lin,transfer[n][j]);
                for(int k=0;k<3;k++)L[k]=L[k]-R[k][2]*row;
                weights[i][j]=L;
            }
        }
    }
    bool narrow(List&boxes,const B&Y,int rounds)const{
        check(int(boxes.size())>=n+1&&int(boxes.size())>=m,"input boxes");
        for(int iter=0;iter<rounds;iter++){
            List w(m+1);
            for(int k=0;k<3;k++){
                const auto& f=data[k];
                w[0][k]=Y[k]-f.baseValue-f.rem(boxes[k==2?n:0]);
            }
            for(int i=0;i<m;i++)w[i+1]=constantRem(step[i],boxes[i]);
            for(int i=0;i<=m;i++){
                B h{};
                for(int j=0;j<=m;j++)h=h+mul(weights[i][j],w[j]);
                if(size_t(i)==boxes.size())boxes.push_back(h);
                else for(int k=0;k<3;k++){
                    I&v=boxes[i][k];
                    if(v.u<h[k].l||h[k].u<v.l)return false;
                    v=intersect(v,h[k]);
                }
            }
        }
        return true;
    }
};
}
