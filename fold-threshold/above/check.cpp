// Integer domains for the ten extra section tests just above the fold.
// verify.py also requires code 14 to have count zero on every root.
#include "../fixed/reader.hpp"

int main(int argc,char** argv){
    if(argc!=3 || !argv[1][0] || argv[1][1]) return 1;
    const int j=argv[1][0]-'0';
    if(j<0 || j>9) return 1;
    const int marks[]={-42,-37,-34,-33,-32,-31,-29,-27,-25,-23,-20};
    const Cube box{
        Axis{marks[j]*one/8,marks[j+1]*one/8},
        Axis{-3*one/4,one/4},Axis{67892*one/2048,67897*one/2048}
    };
    return inspect(argv[1],argv[2],1,1,j,box,false);
}
