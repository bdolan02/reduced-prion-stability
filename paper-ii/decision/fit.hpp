// Validated maps for local observation and return coordinates.
// Brandon R. Dolan / OpenAI Codex (GPT-6), mathematics for Paper II.
// Uses bdolan02's GMP endpoint arithmetic and first-loss multivariate models.
#pragma once
#include "../phase.hpp"
#include "model3.hpp"
namespace fit{
using namespace phase;
using passage::M;
using MV=V<M>;
using U=V<J<M,1>>;
using std::endl;
I dy(Z128 t){
    mpz_class v=wide(t)<<(I::P-80);
    return {v,v};
}
I error(const M&z){return dy(z.e);}
B lens(const string&x,const string&h,const string&y){return {dec(x),dec(h),dec(y)};}
B range(const MV&z){return {z[0].range(),z[1].range(),z[2].range()};}
B remainders(const MV&z){return {error(z[0]),error(z[1]),error(z[2])};}
MV vary(const B&r){
    MV z;
    for(int i=0;i<3;i++){check(r[i].l>0,"radius");z[i]=M::variable(i,r[i]);}
    return z;
}
U tojet(const MV&z){return {J<M,1>(z[0]),J<M,1>(z[1]),J<M,1>(z[2])};}
MV unpack(const U&z){return {z[0][0],z[1][0],z[2][0]};}
MV adv(const MV&z,const M&h,int order){
    auto a=init<1>(range(z));
    auto r=symtube(a,mag(h.range()));
    check(r[1][0].l>-90*I::scale&&r[0][0].u<5*I::scale,"physical chart");
    auto tail=series(r,gammaj<1>(),h.range(),order,true);
    auto poly=series(tojet(z),J<M,1>(M(I(1)/640)),h,order-1,false);
    for(int i=0;i<3;i++)poly[i][0]+=M(tail[i][0]);
    return unpack(poly);
}
// Durations use the original clock. Independent variables range over [-1,1].
MV fly(MV z,const M&time,int steps,int order=20){
    check(steps>0,"steps");
    M h=time/(128*steps);
    for(int i=0;i<steps;i++){
        try{ z=adv(z,h,order); }
        catch(const std::exception&e){throw runtime_error("step "+to_string(i)+" of "+to_string(steps)+" "+show(range(z),5)+" "+e.what());}
    }
    return z;
}
const I shear=dec(".403");
B reference(const Orbit&o){
    auto q=init<1>(o.s);
    for(int i=0;i<112;i++)q=step(q,I(1)/16,30);
    return val(q);
}
MV at896(const B&ref,const MV&X){
    MV z=X;
    for(int i=0;i<3;i++)z[i]+=M(ref[i]);
    return z;
}
MV mark(const Orbit&o,const MV&X){
    return {M(-1),M(o.s[1])+X[0],M(o.s[2])+X[1]+M(shear)*X[0]};
}
// Project the computed point locally. A trial correction is arbitrary, and
// actual entry follows from the final bracket and a checked x residual.
MV enter(const Orbit&o,const MV&z,const M&eta){
    const I radius=dec(".00065");
    auto tube=symtube(init<1>(range(z)),radius);
    auto f=rhs(val(tube));
    check(f[0].u<0&&val(tube)[1].u<0,"orientation");
    check(mag(z[0].range()+I(1)).u<(-f[0]*radius).l,"project residual "+show(range(z)));
    M trial;
    for(int k=0;k<4;k++){
        check(mag(trial.range()).u<radius.l,"Newton time");
        auto a=adv(z,trial,12);
        trial-=(a[0]+M(1))*M(o.f[0].inv());
        trial.e=0; // candidate only
    }
    check(mag(trial.range()).u<radius.l,"Newton iterate");
    auto a=adv(z,trial,12);
    I corr=-(a[0].range()+I(1))/f[0];
    M h=a[1]+M(corr*f[1])-M(o.s[1]);
    M v=a[2]+M(corr*f[2])-M(o.s[2])-M(shear)*h;
    return {h,v,eta-(trial+M(corr))*M(128)};
}
MV firstMark(const Orbit&o,const B&ref,const MV&X){
    M eta=X[0]*M(dec("18.8351"))+X[1]*M(dec("79.7513"))+X[2]*M(dec("2.516"));
    const M time=M(o.L*I(128)-I(896))-eta;
    check(time.range().l>680*I::scale,"future projection");
    return enter(o,fly(at896(ref,X),time,110),eta);
}
MV nextMark(const Orbit&o,const MV&X){
    M eta=X[0]*M(dec("158.211"))-X[1]*M(dec("65.886"));
    const M time=M(o.L*I(128))-eta;
    check(time.range().l>1570*I::scale,"future projection");
    return enter(o,fly(mark(o,X),time,224),eta+X[2]);
}
M read0(const B&ref,const MV&X,int t){
    check(0<=t&&t<=1472&&t%64==0,"initial observation");
    if(t==896)return M(ref[2])+X[2];
    return fly(at896(ref,X),M(t-896),std::abs(t-896)/8)[2];
}
M readMark(const Orbit&o,const MV&X,int n,int t){
    const M time=M(I(t)-I(n*128)*o.L)+X[2];
    inner(time.range(),"200","1530","relative time");
    return fly(mark(o,X),time,200)[2];
}
}
