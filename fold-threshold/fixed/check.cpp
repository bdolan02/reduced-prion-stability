#include "reader.hpp"
Cube domain(int phase,int stage,int j){
    int peaks[]={-5,8,16,24,32,40,48,72};
    int contacts[]={-52,-8,9,128};
    int marks[]={-42,-37,-34,-33,-32,-31,-29,-27,-25,-23,-20};
    Axis q=phase?Axis{65*one/2,1061*one/32}:Axis{32*one,65*one/2};
    if(stage)return {Axis{marks[j]*one/8,marks[j+1]*one/8},Axis{-3*one/4,one/4},q};
    if(j<7)return {Axis{peaks[j]*one/8,peaks[j+1]*one/8},Axis{-18*one,-11*one/2},q};
    return {Axis{-160*one,-18*one},Axis{contacts[j-7]*one,contacts[j-6]*one},q};
}
int main(int argc,char**argv){
    if(argc!=3||!argv[1][0]||!argv[1][1]||!argv[1][2]||argv[1][3])return 1;
    int k=argv[1][0]-48,i=argv[1][1]-48,j=argv[1][2]-48;
    if(k<0||k>1||i<0||i>k||j<0||j>9)return 1;
    return inspect(argv[1],argv[2],k,i,j,domain(k,i,j));
}
