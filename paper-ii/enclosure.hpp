// Adapted verbatim block integrator from the predictability pilot, 15 Dec 2026.
// Paired finite-time observation tests in Taprooted's scaled coordinates.
// Public base headers from bdolan02/reduced-prion-stability, periodic-fold/.
// All decisions are via integer endpoints. g=1/640. Time is t/128 internally.
#pragma once
#include "phase.hpp"
namespace tracking {
using std::cout;
using std::endl;
using std::to_string;
using N=mpz_class;
using Row=V<N>;
using Box=V<I>;
using Poly=vector<I>;
constexpr int TIME=4;              // original time per panel
constexpr int BLOCK=32;            // panels per matrix reset
#if defined(QUIET)
constexpr int AC=32, AJ=16;
#else
constexpr int AC=24, AJ=14;
#endif        // Taylor remainder orders
const I g=I(1)/640;
const I h=I(TIME)/128;
I d(const string& value) { return I::decimal(value); }
N mid(const I&a){return (a.l+a.u)>>1;}
N rad(const I&a){return a.u-mid(a);}
I absI(const I&a){return a.l>=0?a:(a.u<=0?-a:magnitude(a));}
int bits(const N&x) {return int(mpz_sizeinbase(x.get_mpz_t(),2))-I::P;}

// As in flow.hpp series(), with all y coefficients returned for dense output.
// All coefficients use normalized panel time s in [0,1]. This is the polynomial
// through order AJ-1 only. Its remainder is obtained separately on the tube.
template<class T> V<T> polynomial(const V<T>& u,const T& gamma,Poly &coeff) {
    const int n=AJ-1;
    array<T,n> E,K,W,X,Y,B;
    E[0]=u[0].expjet(); K[0]=u[2].expjet()*I(32768);
    W[0]=(gamma*(u[0]-u[2])).expjet();
    T rec=(T(1)+K[0]/128).inv(),H=u[1];
    V<T> sum=u;
    coeff={u[2][0]};
    for(int i=0;i<n;i++){
        T den;
        for(int j=1;j<=i;j++)den.mac(K[j],X[i-j]);
        X[i]=((H-E[i]/128-K[i])*h-den/128)*rec;
        Y[i]=(W[i]-T(i==0))*I(128)*h;
        H=((T(i==0)-H/128-E[i]+E[i]/16384)*h)/(i+1);
        sum[0]+=X[i]/(i+1);sum[1]+=H;sum[2]+=Y[i]/(i+1);
        coeff.push_back(Y[i][0]/(i+1));
        if(i+1==n)break;
        B[i]=gamma*(X[i]-Y[i]);
        T a,b,c;
        for(int j=0;j<=i;j++){
            a.mac(E[j],X[i-j]);b.mac(K[j],Y[i-j]);c.mac(W[j],B[i-j]);
        }
        E[i+1]=a/(i+1);K[i+1]=b/(i+1);W[i+1]=c/(i+1);
    }
    return sum;
}

// Represent uncertainty as a sum of signed vectors with independent scalar
// coefficients in [-1,1]. Retain vector directions across all block resets.
struct State{
    Z<4> whole{};
    Z<1> center{};
    Row C{},R{};
    vector<Row> errors{};
    int worst=-I::P;
    void start_block(){
        for(int i=0;i<3;i++){
            center[i][0]=I(C[i],C[i]);
            whole[i][0]=I(C[i]-R[i],C[i]+R[i]);
            for(int j=0;j<3;j++)whole[i][j+1]=I(i==j);
        }
    }
    explicit State(const Box& b){
        for(int i=0;i<3;i++){
            C[i]=mid(b[i]); R[i]=rad(b[i]);
            Row e{}; e[i]=R[i];errors.push_back(e);
        }
        start_block();
    }
    Poly panel(){
        auto tube4=tube(whole,J<I,4>(g),h);
        Z<1> tube1;
        for(int i=0;i<3;i++)tube1[i][0]=tube4[i][0];
        check(tube1[1][0].l > -100*I::scale && tube1[0][0].u<5*I::scale,"physical positivity");
        // Center starts inside the block hull, so the same state tube suffices.
        const auto tail=series(tube1,J<I,1>(g),h,AC,true);
        center=series(center,J<I,1>(g),h,AC-1,false);
        for(int i=0;i<3;i++)center[i]+=tail[i];
        Poly y;
        const auto rem=series(tube4,J<I,4>(g),h,AJ,true);
        whole=polynomial(whole,J<I,4>(g),y);
        for(int i=0;i<3;i++)whole[i]+=rem[i];
        y.push_back(rem[2][0]);
        for(int i=0;i<3;i++) {
            check(whole[i][0].l<=center[i][0].u&&center[i][0].l<=whole[i][0].u,"disjoint tubes");
            worst=std::max(worst,bits(rad(whole[i][0])));
        }
        return y;
    }
    void close_block(){
        V<Row> A{};
        Row extra{};
        for(int i=0;i<3;i++){
            C[i]=mid(center[i][0]);
            // Each directed integer shift of one matrix-vector product costs <1 ulp.
            extra[i]=rad(center[i][0])+static_cast<unsigned long>(errors.size());
            for(int j=0;j<3;j++){
                const I& dij=whole[i][j+1];
                A[i][j]=mid(dij);
                extra[i]+=(rad(dij)*R[j]+I::scale-1)>>I::P;
            }
        }
        R=extra;
        for(auto& e:errors){
            Row v{};
            for(int i=0;i<3;i++){
                for(int j=0;j<3;j++)v[i]+=A[i][j]*e[j];
                v[i]>>=I::P;
                R[i]+=abs(v[i]);
            }
            e=std::move(v);
        }
        for(int i=0;i<3;i++){
            Row v{};v[i]=extra[i];errors.push_back(v);
            check(R[i]<(I::scale>>22),"excess uncertainty");
        }
        start_block();
    }
};

I point(const Poly &p,I s){
    I a=p.back();
    for(int j=int(p.size())-2;j>=0;j--)a=p[j]+s*a;
    return a;
}
}
