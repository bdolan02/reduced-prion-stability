// At s=0, stationary least period along a regular branch.
#pragma once
#include "../jets.hpp"
namespace periods {
using namespace arc;
template<class T> struct Critical {
    Four<T> value{};
    Four<Four<T>> cols{};
    explicit Critical(const Map<T>& m){
        State<T> a,b,e;
        for(int i=0;i<3;++i){
            a[i]=m.col[0][i];b[i]=m.col[1][i];e[i]=m.col[4][i];
            value[i]=m.F[i];
        }
        value[3]=det(a,b,e);
        for(int j=0;j<4;++j){
            int k=j==3?4:j;
            for(int i=0;i<3;++i)cols[j][i]=m.col[k][i];
            const auto& d=m.dd[k];
            cols[j][3]=det(d[0],b,e)+det(a,d[1],e)+det(a,b,d[4]);
        }
    }
};
} // namespace periods
