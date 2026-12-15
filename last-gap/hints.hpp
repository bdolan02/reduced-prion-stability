// Heuristics only. Every proposed time and every decision is checked anew.
#pragma once
#include "proposal-grid.hpp"
#include <array>
#include <vector>
#include <cstring>
namespace hints{
struct Time {int64_t a[20]{};};
vector<Time> path;
double maximum,cutoff,floor_level,target;
FILE* stream;
int64_t scaled(double x,int n){
    double v=ldexp(x,n);
    if(!(abs(v)<0x1p62))throw runtime_error("hint magnitude");
    return llround(v);
}
void record(const T& h){
    Time u;
    for(int j=0;j<20;++j)u.a[j]=scaled(h.c[j],59);
    path.push_back(u);
}
template<class X>void emit(X x){
    if(fwrite(&x,sizeof(x),1,stream)!=1)throw runtime_error("write");
}
void start(){
    maximum=cutoff=floor_level=target=0;
    path.clear();
}
void terminal(int c,const array<double,5>& extra){
    emit(uint8_t('A'+c-1));
    for(double v:extra)emit(scaled(v,44));
    emit(scaled(maximum,44));emit(scaled(cutoff,44));
    emit(scaled(floor_level,44));emit(scaled(target,44));
    emit(uint32_t(path.size()));
    for(auto&u:path){
        bool wide=false;
        for(int j=3;j<20;j++)if(j!=10 && u.a[j])wide=true;
        emit(uint8_t(wide));
        if(wide)emit(u);
        else for(int j:{0,1,2,10})emit(u.a[j]);
    }
}
}
