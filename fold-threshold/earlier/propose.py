"""Adapt the upper strip's search to produce hints. All hints are untrusted."""
import runpy
from pathlib import Path
from subprocess import run, PIPE

here = Path(__file__).resolve().parent
builder = runpy.run_path(str(here.parent/'fixed/export.py'))


def transform(folder):
    for file in ('advance.hpp', 'dynamic.hpp'):
        path = folder/file
        path.write_text(builder['change'](path.read_text(), '.00079<', '7e-6<'))
    (folder/'edges.hpp').write_bytes((here/'edges.hpp').read_bytes())
    cpp = folder/'export.cpp'
    s = cpp.read_text()
    # Only the search works in floating point. The integer program constructs
    # each input box directly from its job number.
    s = s[:s.index('constexpr double edges[]')] + r'''
#include "edges.hpp"
int main(int argc,char** argv){
    if(argc!=4)return 1;
    hints::stream=fopen(argv[3],"wb");if(!hints::stream)return 1;
    int band=atoi(argv[1]),root=atoi(argv[2]);
    if(band<0||band>=16||root<0||root>=10||fegetround()!=FE_TONEAREST)return 1;
    double edgesM[]={-4.25,-1,2,3,4,5,6.5,9};
    if(band>=12){edgesM[0]=-1;edgesM[1]=1;}
    double edgesB[]={-52,-8,9,double(topB[band])};
    int reach[]={leftA[band],middleA[band],rightA[band]};
    double a,b,c,d;
    if(root<7){
        a=edgesM[root];b=edgesM[root+1];c=-18;d=-5.5;
    }else{
        a=-reach[root-7];b=-18;c=edgesB[root-7];d=edgesB[root-6];
    }
    double q=edges[band]/64.,top=edges[band+1]/64.;
''' + s[s.index('    string tree;'):]
    # Finer proposals where a coarser search hit a marginal contact.
    s = builder['change'](s,'        if(code){',r'''
        if(tail && ((u-dx>=-110 && u+dx<=-105 && v-dy>=3 && v+dy<=4 &&
                g-dg>=2.25 && g+dg<=2.5) ||
                (u-dx>=-197 && u+dx<=-193 && v-dy>=8 && v+dy<=9 &&
                g-dg>=.625 && g+dg<=.6875) ||
                (u-dx>=-122 && u+dx<=-116 && v-dy>=-11 && v+dy<=-9 &&
                g-dg>=7 && g+dg<=7.5))){
            if(dx>1){axis=0;code=0;}
            else if(dy>.1){axis=1;code=0;}
            else if(dg>.05){axis=2;code=0;}
        }
        if(tail && ((u-dx>=-34 && u+dx<=-32 && v-dy>=17 && v+dy<=17.25 &&
                g-dg>=.875 && g+dg<=1) ||
                (u-dx>=-79 && u+dx<=-75 && v-dy>=19 && v+dy<=19.5 &&
                g-dg>=.4375 && g+dg<=.5))){
            if(dx>.31){axis=0;code=0;}
            else if(dy>.02){axis=1;code=0;}
            else if(dg>.04){axis=2;code=0;}
        }
        if(code){''')
    cpp.write_text(s)


def build(folder):
    builder['build'](folder, 0, transform)


def export(folder, key):
    output = folder/(key+'.plan')
    args = [folder/'export', str(int(key[:2])), key[2], output]
    result = run(args, stdout=PIPE, stderr=PIPE)
    if result.returncode:
        raise RuntimeError(f'{key} failed to find hints\n' + result.stderr.decode())
    return output
