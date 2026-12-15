#include "reader.hpp"
Cube domain(int group,int j){
    constexpr int peaks[]={-5,8,16,24,32,40,48,72};
    constexpr int contacts[]={-52,-8,9,128};
    Axis q{10907*one/128,group==2?2727*one/32:171*one/2};
    if(group)return {Axis{(-28+j)*one/4,(-27+j)*one/4},Axis{-2*one,one/2},q};
    if(j<7)return {Axis{peaks[j]*one/8,peaks[j+1]*one/8},Axis{-28*one,-11*one/2},q};
    return {Axis{-143*one,-28*one},Axis{contacts[j-7]*one,contacts[j-6]*one},q};
}
int main(int argc,char**argv){
    if(argc!=3||!argv[1][0]||!argv[1][1]||argv[1][2])return 1;
    int g=argv[1][0]-'0',j=argv[1][1]-'0';
    if(g<0||g>2||j<0||j>9)return 1;
    return inspect(argv[1],argv[2],g,j,domain(g,j));
}
