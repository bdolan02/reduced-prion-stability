// Same integer checker for a re-partition of all earlier exponents.
#include "../fixed/reader.hpp"
#include "edges.hpp"
int main(int argc,char** argv){
    if(argc!=3||!argv[1][0]||!argv[1][1]||!argv[1][2]||argv[1][3])return 1;
    for(int i=0;i<3;i++)if(argv[1][i]<'0'||argv[1][i]>'9')return 1;
    const int band=10*(argv[1][0]-'0')+(argv[1][1]-'0'),j=argv[1][2]-'0';
    if(band>15)return 1;
    const Axis q{edges[band]*one/64,edges[band+1]*one/64};
    int peaks[]={-17,-4,8,12,16,20,26,36};
    if(band>=12){peaks[0]=-4;peaks[1]=4;}
    const int cuts[]={-52,-8,9,topB[band]};
    const int reach[]={leftA[band],middleA[band],rightA[band]};
    if(j<7)
        return inspect(argv[1],argv[2],0,0,j,
            {Axis{peaks[j]*one/4,peaks[j+1]*one/4},Axis{-18*one,-11*one/2},q});
    return inspect(argv[1],argv[2],0,0,j,
        {Axis{-reach[j-7]*one,-18*one},Axis{cuts[j-7]*one,cuts[j-6]*one},q});
}
