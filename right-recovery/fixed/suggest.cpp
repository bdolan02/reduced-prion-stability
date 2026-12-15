// Proposals only. No computation from this file is trusted by the integer verifier.
#include "builder.hpp"
Tile part(Tile t,int k,int sign){
    if(k==0){t.dx/=2;t.u+=sign*t.dx;}
    if(k==1){t.dy/=2;t.v+=sign*t.dy;}
    if(k==2){t.dg/=2;t.g+=sign*t.dg;}
    return t;
}
void propose(Cover& z,Tile t,int depth){
    if(depth>limit)throw runtime_error("proposal depth");
    int token=fgetc(stdin);
    if('0'<=token&&token<='2'){
        hints::emit(uint8_t(token));
        for(int sign:{-1,1})propose(z,part(t,token-'0',sign),depth+1);
        return;
    }
    if(token<'A'||token>'N'||token=='G')throw runtime_error("proposal token");
    hints::start();
    int axis=0;
    int code=z.section?z.inner(t,axis):z.outer(t,axis);
    if(code!=token-64)throw runtime_error("proposal could not reproduce decision");
    hints::terminal(code);
}
int main(int argc,char**argv){
    if(argc!=3||!argv[1][0]||!argv[1][1]||argv[1][2])return 1;
    int band=argv[1][0]-'0',root=argv[1][1]-'0';
    if(band<0||band>2||root<0||root>9||fegetround()!=FE_TONEAREST)return 1;
#ifdef PAIR_TEST
    if(band!=2)return 1;
#else
    if(band==2)return 1;
#endif
    hints::stream=stdout;
    precise=(band!=0);
    auto [a,b,c,d]=(precise?marks:rectangles)[root];
    double q=edges[0],top=edges[1];
    string tree;
    Cover z{!precise && root>=7,precise,tree};
    Tile t{(a+b)/2,(c+d)/2,(q+top)/2,(b-a)/2,(d-c)/2,(top-q)/2};
    int depth=0;
    for(const char* p=argv[2];*p;++p){
        int v=*p-'a';
        if(v<0||v>5||++depth>limit)return 1;
        t=part(t,v/2,(v%2)?1:-1);
    }
    try{propose(z,t,depth);}
    catch(Bad&){cerr<<"unavailable suggestion"<<endl;return 2;}
    catch(const exception& e){cerr<<e.what()<<endl;return 2;}
    if(fgetc(stdin)!=EOF||ferror(stdin))return 1;
    return fclose(stdout)==0?0:2;
}
