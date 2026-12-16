// Appended to the profile routines of returns.cpp by spacing.py.
// Phase analysis. Sharp upper bound on strict S:A visibility windows.
namespace spaces {
using namespace back;
struct Profiles {
    const Profile&S,&A;
    I P,T,L;
    Profiles(const Profile&s,const Profile&a):
        S(s),A(a),P(I(128)*s.orb.L),T(I(128)*a.orb.L),L(T-P){}
    I diff(const I&t,const I&w)const{
        return S.bound(t)[2]-A.bound(t+w)[2];
    }
    // Returns root and derivative of its time with respect to the offset.
    // For a whole offset tile, existence and orientation are checked at the
    // original bracketing times. Subsequent intersections keep every root.
    std::pair<I,I> branch(bool up,const I&w,const I&box,int steps)const{
        I low(box.l,box.l),high(box.u,box.u);
        I sign=up?I(1):I(-1);
        I gl=sign*(diff(low,w)-b),gh=sign*(diff(high,w)-b);
        check(gl.u<0&&gh.l>0,"bracket "+fmt(w,6)+" "+fmt(box,6)+" "+fmt(gl,6)+" "+fmt(gh,6));
        I t=box;
        for(int i=0;i<=steps;i++){
            I s=rhs(S.bound(t))[2],a=rhs(A.bound(t+w))[2],speed=s-a;
            check((sign*speed).l>0,"speed "+fmt(speed,5));
            if(i==steps)return {t,a/speed};
            I m=midpoint(t);
            t=intersect(t,m-I(128)*(diff(m,w)-b)/speed);
        }
        throw std::runtime_error("loop");
    }
    I gap(const I&w,int steps,I &deriv)const{
        auto [last,dlast]=branch(true,w-P,hull(I(1528),I(1552)),steps);
        auto [next,dnext]=branch(false,w-I(2)*L,hull(I(w.l<I(276).l?244:236),I(268)),steps);
        deriv=dnext-dlast;
        if(steps>5)cout<<"left up "<<fmt(last,33)<<" right down "<<fmt(next,33)<<endl;
        return I(3)*P+next-last;
    }
    void check_width()const{
        Rect f,r;
        identify(S,A,f,r);
        f=reduce(S,A,f,ball(b),1);r=reduce(S,A,r,ball(b),1);
        Rect l=reduce(S,A,f,b,10),u=reduce(S,A,r,b,10);
        I left=l.shift()+L,right=u.shift();
        inner(left,"262.73","262.74","left");
        inner(right,"311.33","311.34","right");
        cout<<"two-turn offsets "<<fmt(left,33)<<" "<<fmt(right,33)<<endl;
        inner(L,"252.62","252.63","shift");
        check((l.shift()+I(2)*L).l>right.u,"at most two");
        I g0=diff(I(900),hull(I(311),I(565)));
        I g1=diff(I(1100),hull(I(-243),I(11)));
        check(g0.l>b.u&&g1.l>b.u,"one-turn barriers");
        cout<<"one-turn barriers "<<fmt(g0,6)<<" "<<fmt(g1,6)<<endl;
        I dh;
        const int tiles=100;
        for(int n=0;n<tiles;n++){
            I off=hull(I(524+n)/2,I(525+n)/2);
            I d0; (void)gap(off,3,d0);
            dh=n?hull(dh,d0):d0;
        }
        cout<<"derivative "<<tiles<<" tiles "<<fmt(dh,9)<<endl;
        inner(dh,"-0.25","-0.01","decreasing");
        I d,gl=gap(left,10,d),gr=gap(right,10,d);
        cout<<"supremum "<<fmt(gl,36)<<" other end "<<fmt(gr,36)<<endl;
        inner(gl,"3479","3480","supremum");
        // A whole saddle revolution at w=252, with margin even at log(2).
        I margin=I(10);
        for(int n=0;n<1588;n+=4){
            I low=S.panel(n).y-A.panel(n+252).y;
            if(low.l<margin.l) margin=I(low.l,low.l);
        }
        check(margin.l>dec(".81").u,"one full turn");
        cout<<"complete turn w 252 lower "<<fmt(margin,10)<<endl;
    }
};
}
int main(int argc,char**argv){
    try{
        check(argc==3,"usage spacing return.txt start.txt");
        const back::Profile s("S",argv[1]),a("A",argv[2]);
        spaces::Profiles(s,a).check_width();
        std::cout<<"PASS spacing geometry"<<std::endl;
    }catch(const std::exception&e){std::cerr<<"FAIL "<<e.what()<<std::endl;return 1;}
}
