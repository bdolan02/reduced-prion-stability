// Included by the isolated build in channels.py, after phase.cpp's Test declaration.
namespace phase {
void see(const B&v) {
    inner(v[0],"-32","4","x");
    inner(v[1],"-12","12","H");
    inner(v[2],"-30","-6.4","y");
}
struct Early {
    Z<4> z,reg;
    I jump;
    Early(const B&b):jump(V0(b)/64){
        B p=b;
        p[1]+=ball(lim);
        z=init<4>(p);
        reg=tube(z,gammaj<4>(),I(3)/128);
    }
    std::pair<I,I> value(const I&t)const{
        check(t.l>=0&&t.u<=3*I::scale,"early time");
        B u=column(jac(step(z,reg,t/128,14)),1);
        I y=u[2],s=(u[0]-y)/640;
        return {y-s,jump*s};
    }
    std::pair<I,I> crossing()const{
        I low=dec("1.6"),high=dec("2.4");
        check(value(low).first.u<0&&value(high).first.l>0,"outer split");
        // Keep the last strict brackets on each side. A failed strict test
        // only narrows the search, never the proved interval.
        I a=low,b=high;
        for(int j=0;j<12;j++){
            I x=midpoint(hull(a,b));auto g=value(x).first;
            if(g.u<0)a=x;else b=x;
        }
        I l=a;
        a=low;b=high;
        for(int j=0;j<12;j++){
            I x=midpoint(hull(a,b));auto g=value(x).first;
            if(g.l>0)b=x;else a=x;
        }
        I r=b;
        check(l.u<r.l,"order");
        // s in the true paired flow increases on this entire interval.
        auto c=value(l),d=value(r);
        check(c.first.u<0&&d.first.l>0,"inner split");
        return {hull(l,r),I(c.second.l,d.second.u)};
    }
};
void start(const char*file) {
    Test o(file);
    o.reference();o.forward();
    I times,heights;
    for(int i=0;i<N;i++) {
        B a=o.t[i].region;a[1]+=ball(lim);
        see(val(tube(init<1>(a),gammaj<1>(),o.h)));
        see(val(tube(init<1>(o.t[i].z+box(o.t[i].rad)),gammaj<1>(),o.h)));
        auto v=Early(o.t[i].region).crossing();
        times=i?hull(times,v.first):v.first;
        heights=i?hull(heights,v.second):v.second;
        if(i%64==0)cout<<"panel "<<i<<" equal time "<<fmt(v.first,9)<<" log cutoff / d "<<fmt(v.second,12)<<endl;
    }
    see(val(symtube(init<1>(o.o.s+box(o.t[N].rad)),dec(".00030"))));
    check(scalar_exp(I(4)).u<55*I::scale,"exp");
    cout<<"PASS initial partial panels "<<N<<", full panels "<<N<<", projection 1"<<endl;
    cout<<"PASS crossover time "<<fmt(times,12)<<" and log cutoff / d "<<fmt(heights,14)<<endl;
}
}
int main(int argc,char**argv){
    try{check(argc==2,"seed");phase::start(argv[1]);}
    catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<std::endl;return 1;}
}
