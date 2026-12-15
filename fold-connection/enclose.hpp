// Use the integer intervals and polynomial arithmetic of periodic-fold.
#pragma once
#include "models.hpp"
#include "jets.hpp"

namespace arc {
inline I range(const I& x){return x;}
template<class T> I range(const T& x){return x.range();}
template<class T,int N> State<Jet<I,N>> hull(const State<Jet<T,N>>& z) {
    State<Jet<I,N>> box;
    for(int i=0;i<3;++i)for(int k=0;k<Jet<T,N>::count;++k)box[i][k]=range(z[i][k]);
    return box;
}
template<int N> State<Jet<I,N>> tube(const State<Jet<I,N>>& start,const Shot<I,N>& data,const I& d) {
    I time(0,d.u);
    auto box=start;
    for(int j=0;j<24;++j){
        auto f=rhs(box,data.p,data.g);
        bool interior=true;
        for(int i=0;i<3;++i)for(int k=0;k<Jet<I,N>::count;++k){
            I v=start[i][k]+time*f[i][k];
            auto& b=box[i][k];
            if(v.l<=b.l || v.u>=b.u)interior=false;
        }
        if(interior)return box;
        for(int i=0;i<3;++i)for(int k=0;k<Jet<I,N>::count;++k){
            I v=start[i][k]+time*f[i][k];
            mpz_class pad=((v.u-v.l)>>3)+16;
            box[i][k]=I(v.l-pad,v.u+pad);
        }
    }
    throw runtime_error("Picard inclusion failed");
}
template<int N,class T> Map<T> evaluate(const Input<T>& q,int panels,int order){
    check(panels>0 && order>=2,"mesh");
    Shot<T,N> data(q);
    auto z=data.z;
    Input<I> box;
    for(int j=0;j<5;++j)box[j]=range(q[j]);
    Shot<I,N> hi(box);
    T d=q[2]/panels;
    I width=box[2]/panels;
    check(width.l>0 && box[4].l>0,"time and r");
    bool early=true,late=false;
    for(int k=0;k<panels;++k){
        try{
            auto region=tube(hull(z),hi,width);
            const I& x=region[0][0];
            const I& H=region[1][0];
            const I& y=region[2][0];
            check(x.l> -32*I::scale && x.u<4*I::scale && H.l> -12*I::scale &&
                  H.u<12*I::scale && y.l> -30*I::scale && y.u<0,"state");
            if(k==0)check(H.u<0,"initial orientation");
            if(H.u>=0)early=false;
            if(!early && x.l<=-I::scale && x.u>=-I::scale && H.l<=0)late=true;
            if(late)check(H.u<0,"intermediate mark");
            auto error=step(region,hi.p,hi.g,width,order,true);
            z=step(z,data.p,data.g,d,order-1,false);
            for(int i=0;i<3;++i)for(int j=0;j<Jet<T,N>::count;++j)
                z[i][j]+=T(error[i][j]);
        }catch(const std::exception& e){
            throw runtime_error("panel "+std::to_string(k)+": "+e.what());
        }
    }
    check(late && !early,"missing late mark");
    return finish(z,q);
}

// Existence and uniqueness in the four-dimensional free cube. The model
// columns enclose every mean Jacobian on every chord at each parameter.
template<class T> I correction(const Map<T>& full,const Four<T>& residual,const I& rho) {
    auto a=matrix(full);
    I j=range(jac(a));
    check(j.u<0,"augmented determinant "+fmt(j,7));
    I bound;
    for(auto& n:minors(a,residual)){
        I u=magnitude(range(n)/j)/rho;
        if(u.u>bound.u)bound=u;
    }
    return bound;
}
template<class T> struct Tests {
    I J,Bs,Br,speed,multiplier,slope,curvature,Hprime,Lprime,yprime;
    explicit Tests(const Map<T>& full){
        auto a=matrix(full);
        T j=jac(a);
        auto v=minors(a,full.col[4]);
        Input<T> tangent{-v[0],-v[1],-v[2],-v[3],j};
        J=range(j);Bs=range(full.Bs);Br=range(full.Br);
        speed=range(full.speed);
        multiplier=range(full.product)/speed;
        slope=-Br/Bs;
        // Hessian of the graph s(H,r) evaluated only at D=0.
        // V and U are B_s times the lifts of (-1/5,1) and (1,0).
        State<T> x,b,c,s,t;
        for(int i=0;i<3;++i){
            x[i]=full.col[0][i];b[i]=full.col[1][i];c[i]=full.col[2][i];
            s[i]=full.col[3][i];t[i]=full.col[4][i]-x[i]/5;
        }
        Input<T> U{full.Bs,-det(x,c,s),-det(b,x,s),T(0),T(0)};
        Input<T> V{-full.Bs/5,-det(t,c,s),-det(b,t,s),-full.Br,full.Bs};
        auto uu=range(projected(full,U)),uv=range(projected(full,U,V)),vv=range(projected(full,V));
        check(uu.l>0,"normal Hessian");
        curvature=-(vv-uv*uv/uu)/(Bs*Bs*Bs);
        Hprime=range(tangent[0])/J;
        Lprime=range(tangent[2])/J;
        yprime=range(tangent[1])/J;
    }
};
} // namespace arc
