// Phi'(X)=X/(1+mX). Convex integral lower bound by fourth Taylor remainder.
bool gained(const T&A,const T&B,const T&trial){
    if(trial.hi()>=0)return false;
    T u=B-ex(A)*m;
    T r=(trial-u)*inv(T(1)+u*m);
    T z=r*(-m);
    T bound=r*u+r*r*(T(.5)+z*(T(1).div(3)+z*(T(.25)+z*T(1).div(5))));
    return (bound+A+T(1)-ex(A)+u.div(500)).lo()>0;
}
