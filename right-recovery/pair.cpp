// First returns immediately below the high-r fold. See PAIR.md.
#include "section.hpp"
namespace central {
void run(const Fold& f,I h0,I hr,I vmax,I eps,bool narrow){
    M h=M(h0)+M::variable(0,hr);
    M v=M::variable(1,vmax);
    M w=M(-dec(".0005625"))+M::variable(2,dec(".0005625"));
    M H=M(f.H)+h,k=M(f.k),y=M(f.y)+k*h+v,r=M(f.r)+w,L=predict(f,h,v,w);
    cout << "h " <<fmt(h.range(),5)<<" v "<<fmt(v.range(),5)<<endl;
    auto u=first<10,true>(H,y,r,L,k,eps,204,22);
    J<M,10> g(r);g[3]=M(1);
    auto field0=field(u,g/6400);
    V<J<M,3>> t;
    for(int i=0;i<3;i++){t[i][0]=u[i][0];t[i][1]=field0[i][0];}
    auto acc=field(t,J<M,3>(r)/6400);
    auto pr=[&](int i,int j){return u[i][j]-field0[i][0]*u[0][j]/field0[0][0];};
    M A=pr(1,2),B=pr(1,3),C=pr(2,2)-k*A,F=pr(2,3)-k*B;
    M a=pr(1,1),c=pr(2,1)-k*a;
    auto print=[&](string s,M q){cout<<" "<<s<<" "<<fmt(q.range(),7);};
    print("A",A);print("B",B);print("C",C);print("F",F);cout<<endl;
    print("a",a);print("c",c);
    for(string s:{".75","1.25"}){
        M d(dec(s));
        print("A-sC",A-d*C);print("B-sF",B-d*F);
    }
    cout<<endl;
    if(!narrow){
        inside(a.range(),".96","1.04","P_h");
        inside(c.range(),"-.06",".06","V_h");
        inside(A.range(),"-1.113","-.99","P_v");
        inside(C.range(),"-.036",".065","V_v");
        inside(B.range(),".298",".343","P_r");
        inside(F.range(),".187",".235","V_r");
        return;
    }
    M inv=M(1)/(M(1)-C),rho=c*inv,eta=-A*inv;
    print("rho",rho);print("eta",eta);print("fr",B-eta*F);print("fh",a+A*rho-M(1));cout<<endl;
    inside(rho.range(),"-.046",".046","implicit slope");
    inside((B-eta*F).range(),".075",".117","reduced r derivative");
    M U[3][3],V1[3][3];
    int z=4;
    for(int i=1;i<=2;i++)for(int j=i;j<=3;j++,z++){
        if(j==3)continue;
        M di=-u[0][i]/field0[0][0],dj=-u[0][j]/field0[0][0];
        V<M> W;
        for(int n=0;n<3;n++)W[n]=u[n][z]+field0[n][i]*dj+field0[n][j]*di+acc[n][1]*di*dj;
        U[i][j]=W[1]-field0[1][0]*W[0]/field0[0][0];
        V1[i][j]=W[2]-field0[2][0]*W[0]/field0[0][0]-k*U[i][j];
        print("P"+std::to_string(i)+std::to_string(j),U[i][j]);print("V",V1[i][j]);
    }
    cout<<endl;
    auto D2=[&](auto &a){return a[1][1]+M(2)*rho*a[1][2]+rho*rho*a[2][2];};
    inside((D2(U)-eta*D2(V1)).range(),".45","1.25","reduced convexity");
    print("f''",D2(U)-eta*D2(V1));cout<<endl;
}
}
int main(){
    using namespace central;
    try{
        const Fold f=point();
        I R=dec(".03");
        for(int i:{-1,1})run(f,I(i)*R,R,dec(".016"),dec(".00085"),false);
        for(int i:{-1,1})run(f,I(i)*R,R,dec(".002"),dec(".0006"),true);
        cout<<"PASS derivative and curvature bounds on the two-cycle side"<<endl;
    }catch(const std::exception& e){
        std::cerr<<e.what()<<std::endl;
        return 1;
    }
}
