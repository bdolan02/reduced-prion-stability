"""Local phase envelopes and a low-energy prefix on the closed section."""
from pathlib import Path
from hashlib import sha256
from tempfile import TemporaryDirectory
import os,subprocess,sys
root=Path(sys.argv[1]).resolve()
def pin(name, sha):
    b=(root/name).read_bytes()
    if sha256(b).hexdigest()!=sha: raise ValueError(name)
    return b
charts=pin('witness-count/charts.cpp','99a4e7ea87080a6098374f5e1cd46b96972089ac5762b1304d6b4ef9cd559396').decode()
manifest=pin('witness-count/charts.sha256','86074a9f09248714b33b5b1eb555fb23f88fd6d3c2c078b8d6057e6b2e944a98')
out=pin('witness-count/charts.txt','a42c387103df2f694ab55db99a76d31e16a145519668b5d2dee27752be01515b')
def patch(a,b):
    global charts
    if charts.count(a)!=1:raise ValueError('match '+a)
    charts=charts.replace(a,b)
patch('namespace charts {','''namespace charts {
bool small=false,local=false;
mpz_class peakS=-32*I::scale,peakA=peakS,hiE=0,hiX=peakS;
mpz_class lowS=0,lowA=0,bottomS=0,highS=peakS;
bool center=false;
mpz_class speedY=0,gradY=0,gradT=0;
int totalA=0,totalS=0,T=0;
void cap(const Z<3>& region,bool saddle){
   const auto &y=region[2][0];
   if(small&&!saddle){
       I dot=I(128)*(scalar_exp((region[0][0]-y)/640)-I(1));
       speedY=std::max(speedY,magnitude(dot).u);
       gradY=std::max(gradY,(magnitude(region[2][1])+magnitude(region[2][2])/4).u);
   }
   if(!saddle){peakA=std::max(peakA,y.u);++totalA;}
   else if(!small){peakS=std::max(peakS,y.u);++totalS;}
}
''')
patch('constexpr int panels=220,order=22;','const int panels=small?420:220,order=22;')
patch('z=crossing(z,r,predict','center=j==0; z=crossing(z,r,predict')
patch('state_bounds(region);','''state_bounds(region);
        cap(region,saddle);
        if(!saddle&&center) lowA=std::min(lowA,z[2][0].range().u);
        if(small&&saddle&&!local){
            lowS=std::min(lowS,z[2][0].range().u);
            highS=std::max(highS,z[2][0].range().l);
            bottomS=std::min(bottomS,region[2][0].l);
        }
        if(small&&saddle&&!local){
            const M &x0=z[0][0], &H0=z[1][0];
            const auto e=scalar_exp(x0), t=M(1)-e, h0=H0-M(I(1)/128);
            I init=(h0*h0/2-t-x0-t*t/32768).range();
            I m=I(1)/128, tr=I(1)-scalar_exp(region[0][0]), K=I(32768)*scalar_exp(region[2][0]);
            I h1=region[1][0]-m, P=I(1)-scalar_exp(region[0][0])/16384;
            I B=tr*(P+m*(I(1)-m*m)*h1)-m*m*h1*h1;
            check((P+m*h1).l>0,"energy damping");
            I rise=K*B/(I(1)+m*K);
            hiE=std::max(hiE,(init+I(0,hi.u)*rise).u);
            hiX=std::max(hiX,x0.range().l);
            ++T;
        }''')
patch('state_bounds(box);','''state_bounds(box);
            if(small&&!saddle){
                check(f[0][0].u<0,"A return speed");
                gradT=std::max(gradT,((magnitude(box[0][1])+magnitude(box[0][2])/4)/(-f[0][0])).u);
            }
            cap(box,saddle);if(small&&saddle)bottomS=std::min(bottomS,box[2][0].l);
            if(small&&saddle&&!local){
                inside(box[0][0],"-1.1","-.9","end x");
                inside(box[1][0],"-5","-3","end H");
            }''')
patch('dec(a.saddle?".04":".06")','dec(a.saddle?(local?".0003":(small?".006":".04")):(small?".006":".06"))')
patch('dec(a.saddle?".004":".03")','dec(a.saddle?(local?".00002":(small?".0005":".004")):(small?".0005":".03"))')
patch('    if(a.saddle){\n        M gap=', """    if(local){
        central::above(Pu.range(),"1.703","narrow P_u");
        below(Pv.range(),"2.80","narrow P_v");
        below(Vu.range(),".0004","narrow V_u");
        below(Vv.range(),".045","narrow V_v");
    }
    if(a.saddle){
        M gap=""")
patch('return 0;',r'''std::cerr<<"A upper y "<<fmt(I(peakA,peakA),9)<<" S upper y "<<fmt(I(peakS,peakS),9)<<"\n";
        check(peakS<dec("-6.5").l&&peakA<dec("-8.1").l&&totalA==884&&totalS==221,"y envelope");
        small=true;
        tile(S,0);
        tile(A,0);
        std::cerr<<"Tight S panels "<<T<<" energy cap "<<fmt(I(hiE,hiE),9)<<" x witness "<<fmt(I(hiX,hiX),9)<<"\n";
        std::cerr<<"A low "<<fmt(I(lowA,lowA),9)<<" S low "<<fmt(I(lowS,lowS),9)<<" S high "<<fmt(I(highS,highS),9)<<" S floor "<<fmt(I(bottomS,bottomS),9)<<"\n";
        std::cerr<<"A velocity "<<fmt(I(speedY,speedY),9)<<" gradient "<<fmt(I(gradY,gradY),9)<<" duration "<<fmt(I(gradT,gradT),9)<<"\n";
        check(speedY<dec("3.18").l&&gradY<dec("4.83").l&&gradT<dec("1.23").l,"tail estimates");
        check(peakA<dec("-8.89").l && lowA<dec("-19.37").l,"A levels");
        check(lowS<dec("-16.66").l && highS>dec("-8.35").u && bottomS>dec("-16.70").u,"S levels");
        check(T==420&&hiE<dec("21.5").l&&hiX>dec("2.9").u,"prefix");
        local=true;std::cout<<"S narrow tile, u radius .0003 v radius .00002\n";tile(S,0);
        return 0;''')
with TemporaryDirectory() as tmp:
    w=Path(tmp)
    for line in manifest.decode().splitlines():
        digest, filename=line.split('  ')
        (w/Path(filename).name).write_bytes(pin(filename,digest))
    (w/'charts.cpp').write_text(charts)
    cxx=[os.environ.get('CXX','c++'),'-std=c++20','-O3','-Wall','-Wextra']
    if os.environ.get('GMP_PREFIX'):
        g=Path(os.environ['GMP_PREFIX'])
        cxx+=['-isystem',str(g/'include'),'-L'+str(g/'lib')]
    subprocess.run(cxx+['charts.cpp','-lgmpxx','-lgmp','-o','charts'],cwd=w,check=True)
    run=subprocess.run([str(w/'charts')],cwd=w,capture_output=True)
    print(run.stderr.decode().strip(),flush=True)
    print(run.stdout[len(out):].decode().strip(),flush=True)
    run.check_returncode()
    if not run.stdout.startswith(out):raise ValueError('original transcript mismatch')
    print('PASS original transcript SHA256',sha256(out).hexdigest())
    print('PASS A and S y envelopes and first flight for |u|<=.006, |v|<=.0005')
