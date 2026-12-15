// Square systems for four marked points. Column 5 in the last equation
// fixes s or r, or sets a normal derivative to zero at an extremum.
#pragma once
#include "jets.hpp"
namespace arc {
enum class Condition {lower, upper, peak, other, right, power};
template<class T> struct System {
    Input<T> value{};
    Input<Input<T>> rows{};
    System(const Map<T>& m,const Input<T>& q,Condition kind,const T& level=T(0)){
        for(int i=0;i<4;++i){
            value[i]=m.F[i];
            for(int j=0;j<5;++j)rows[i][j]=m.col[j][i];
        }
        if(kind==Condition::peak || kind==Condition::power){
            const bool radial=kind==Condition::power;
            State<T> b,c,w;
            for(int i=0;i<3;++i){
                b[i]=m.col[1][i];c[i]=m.col[2][i];w[i]=m.col[4][i];
                if(radial)w[i]=q[4]*m.col[4][i]+q[3]*m.col[3][i];
            }
            value[4]=det(b,c,w);
            for(int j=0;j<5;++j){
                auto& d=m.dd[j];
                State<T> u=d[4];
                if(radial)for(int i=0;i<3;++i){
                    u[i]=q[4]*d[4][i]+q[3]*d[3][i];
                    if(j==3 || j==4)u[i]+=m.col[j][i];
                }
                rows[4][j]=det(d[1],c,w)+det(b,d[2],w)+det(b,c,u);
            }
        }else{
            int k=kind==Condition::upper?4:3;
            value[4]=q[k]-(kind==Condition::upper?T(10):kind==Condition::other?level:T(0));
            rows[4][k]=T(1);
        }
    }
};
} // namespace arc
