#pragma once
// Integer-only verification of supplied partition, durations and terminal witnesses.
#include "rules.hpp"
using namespace rules;
struct Axis{
    Z l,h;
    Poly model(int n)const{
        ensure(l<h&&(h-l)%2==0,"midpoint");
        Poly p=Poly::at((l+h)/2);p.c[n]=(h-l)/2;p.check();return p;
    }
};
using Cube=array<Axis,3>;
template<class T>T get(FILE* in){
    T x;
    ensure(fread(&x,sizeof(x),1,in)==1,"truncated hint");
    return x;
}
struct Checker{
    FILE* in;
    int phase,stage,j;
    array<U,15> codes{};
    U visits=0,steps=0,mass=0;
    int depthmax=0,token=-1;
    Cube current{};
    uint32_t n=0;
    Z scalar(){Z x=Z(get<int64_t>(in))*(Z(1)<<28);ensure(mag(x)<lim,"scalar");return x;}
    Poly duration(){
        Poly h;
        auto read=[&](){return Z(get<int64_t>(in))*8192;};
        auto all=get<uint8_t>(in);ensure(all<2,"duration format");
        if(all)for(auto& v:h.c)v=read();
        else for(int i:{0,1,2,10})h.c[i]=read();
        ensure(h.norm()<=4*one,"duration");
        return h;
    }
    void visit(Cube c,int depth=0){
        ensure(depth<=38,"depth");
        token=get<uint8_t>(in);
        if(token>='0' && token<='2'){
            int k=token-'0';
            Axis a=c[k];
            ensure(a.l<a.h&&(a.h-a.l)%2==0,"split");
            Z mid=(a.l+a.h)/2;
            c[k]={a.l,mid};visit(c,depth+1);
            c[k]={mid,a.h};visit(c,depth+1);
            return;
        }
        current=c;
        Poly A=c[0].model(1),B=c[1].model(2),Q=c[2].model(10),gamma=Q/40000;
        ensure(gamma.lo()>upper(7,1000000)&&gamma.hi()<lower(829,1000000),"exponent");
        int code=token-64;
        ensure(1<=code&&code<=14,"code");
        Bounds info{scalar(),scalar(),scalar(),scalar()};
        bool contact=stage==0&&j>=7;
        State p;
        if(stage)p={Poly(-1),A,line(A)+B};
        else if(contact)p={A,B,Poly(-18)};
        else p={A,exponential(B)*32768+exponential(A).scaled(m),B};
        Z lo=0,hi=0;
        uint32_t count=get<uint32_t>(in);
        ensure(count<=12000,"number of steps");
        for(n=0;n<count;++n){
            Poly h=duration();lo+=h.lo();hi+=h.hi();
            State trial=p;
            try{
                flow::run(trial,gamma,h);p=trial;++steps;
            }catch(const runtime_error&){
                // Retry with two exact equal durations from the untouched input.
                for(Z& v:h.c){ensure(v%2==0,"nonintegral half step");v/=2;}
                flow::run(p,gamma,h);
                flow::run(p,gamma,h);
                steps+=2;
            }
        }
        ensure(terminal(code,phase,stage,contact,A,B,Q,gamma,p,info,lo,hi),"decision");
        ++codes[code];++visits;mass+=U(1)<<(38-depth);
        depthmax=max(depthmax,depth);
    }
};
int inspect(const char* name,const char* file,int k,int i,int j,const Cube& box,bool allow_cutoff=true){
    FILE* f=fopen(file,"rb");if(!f)return 1;
    Checker check{f,k,i,j};
    try{
        check.visit(box);
        ensure(fgetc(f)==EOF && !ferror(f),"trailing bytes");
        ensure(check.mass==(U(1)<<38),"mass");
        ensure(allow_cutoff || check.codes[14]==0,"forbidden parameter discard");
    }catch(const exception& e){
        cerr<<e.what()<<" root "<<name<<" code "<<check.token-64<<" at leaf "<<check.visits
            <<" local step "<<check.n<<" total "<<check.steps<<'\n';
        for(auto a:check.current)cerr<<int64_t(a.l/(Z(1)<<28))<<".."<<int64_t(a.h/(Z(1)<<28))<<" ";
        cerr<<" units 2^-44\n";
        return 2;
    }
    fclose(f);
    cout<<"PASS "<<name<<" leaves "<<check.visits<<" steps "<<check.steps<<" depth "<<check.depthmax<<" codes";
    for(int n=1;n<=14;++n)cout<<" "<<check.codes[n];
    cout<<endl;
    return cout.good()?0:3;
}
