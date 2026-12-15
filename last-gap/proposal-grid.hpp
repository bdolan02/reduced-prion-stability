// Interval Taylor models in three normalized variables. Compile with -ffp-contract=off and IEEE binary64.
#pragma once
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cfenv>
#include <cfloat>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <stdexcept>
using namespace std;
static_assert(numeric_limits<double>::is_iec559 && DBL_MANT_DIG==53 && FLT_EVAL_METHOD==0);
#ifdef __FAST_MATH__
#error Fast math disabled
#endif
constexpr double m=1./128,l=1-m*m;
constexpr double tiny=1e-260,roundmul=0x1p-46,roundadd=0x1p-49;
struct Bad{};
inline bool safe(double x) {return x>=0&&x<1e50;}
inline void ck(bool ok){if(!ok)throw Bad{};}
struct T {
  // 1, s, t, s², st, t², s³, s²t, st², t³.
  // Added gamma coordinate w, sw, tw, w², s²w, stw, t²w, sw², tw², w³.
  double c[20],r;
  T(double a=0):c{a},r(0){}
  double norm1()const{return abs(c[1])+abs(c[2])+abs(c[10]);}
  double norm2()const{return abs(c[3])+abs(c[4])+abs(c[5])+abs(c[11])+abs(c[12])+abs(c[13]);}
  double norm3()const{return abs(c[6])+abs(c[7])+abs(c[8])+abs(c[9])+abs(c[14])+abs(c[15])+abs(c[16])+abs(c[17])+abs(c[18])+abs(c[19]);}
  double rad()const{return (norm1()+norm2()+norm3()+r)*(1+roundmul)+tiny;}
  double norm()const{return (abs(c[0])+rad())*(1+roundmul);}
  double lo()const{return c[0]-rad()-norm()*roundadd;}
  double hi()const{return c[0]+rad()+norm()*roundadd;}
  void check()const{ck(safe(norm())&&safe(r));}
  void inflate(double d){r=r*(1+roundmul)+d+tiny;}
  friend T operator+(T a,const T&b){
    for(int i=0;i<20;i++)a.c[i]+=b.c[i];
    a.r+=b.r; a.r+=a.norm()*roundadd+tiny;
    return a;
  }
  friend T operator-(T a){for(double& v:a.c)v=-v;return a;}
  friend T operator-(T a,const T&b){return a+(-b);}
  friend T operator*(T a,double b){
    for(double &v:a.c)v*=b;
    a.r*=abs(b); a.r+=a.norm()*roundadd+tiny;
    return a;
  }
  friend T operator*(const T&A,const T&B){
    T v;auto &a=A.c,&b=B.c;auto &c=v.c;
    for(int i=1;i<20;i++)c[i]=a[0]*b[i]+a[i]*b[0];
    c[0]=a[0]*b[0];
    c[3]+=a[1]*b[1];
    c[4]+=a[1]*b[2]+a[2]*b[1];
    c[5]+=a[2]*b[2];
    c[6]+=a[1]*b[3]+a[3]*b[1];
    c[7]+=a[1]*b[4]+a[2]*b[3]+a[3]*b[2]+a[4]*b[1];
    c[8]+=a[1]*b[5]+a[2]*b[4]+a[4]*b[2]+a[5]*b[1];
    c[9]+=a[2]*b[5]+a[5]*b[2];
    c[11]+=a[1]*b[10]+a[10]*b[1];
    c[12]+=a[2]*b[10]+a[10]*b[2];
    c[13]+=a[10]*b[10];
    c[14]+=a[1]*b[11]+a[11]*b[1]+a[3]*b[10]+a[10]*b[3];
    c[15]+=a[1]*b[12]+a[12]*b[1]+a[2]*b[11]+a[11]*b[2]+a[4]*b[10]+a[10]*b[4];
    c[16]+=a[2]*b[12]+a[12]*b[2]+a[5]*b[10]+a[10]*b[5];
    c[17]+=a[1]*b[13]+a[13]*b[1]+a[11]*b[10]+a[10]*b[11];
    c[18]+=a[2]*b[13]+a[13]*b[2]+a[12]*b[10]+a[10]*b[12];
    c[19]+=a[10]*b[13]+a[13]*b[10];
    double A1=A.norm1(),A2=A.norm2(),A3=A.norm3(),B1=B.norm1(),B2=B.norm2(),B3=B.norm3();
    double d=A1+A2+A3,e=B1+B2+B3;
    double f=abs(a[0])+d+A.r,g=abs(b[0])+e+B.r;
    v.r=A.r*g+B.r*f+A3*e+A2*(B2+B3)+A1*B3+f*g*roundmul+tiny;
    return v;
  }
  T div(int n)const{
    T a=*this;
    for(double &v:a.c)v/=n;
    a.r/=n; a.r+=a.norm()*roundadd+tiny;
    return a;
  }
};
inline T inv(const T& a){
  ck(a.c[0]>.5);
  double d=1/a.c[0];
  T s=T(1)-a*d;
  double v=s.norm();ck(v<.5);
  T b=T(1)+s*(T(1)+s*(T(1)+s));
  b.inflate(2.01*v*v*v*v);return b*d;
}
// exp(u) at a real binary64 point
inline T ex0(double u){
  ck(u<12);if(u< -50){T a; a.r=2e-22;return a;}
  double q=u/64,v=1;
  for(int j=20;j>=1;j--)v=1+(v*q)/j;
  for(int i=0;i<6;i++)v*=v;
  T t(v);t.r=4e-12*v+tiny;return t;
}
inline T ex(T u){
  u.check(); if(u.hi()<-10 && (u.rad()>.55||u.hi()<-46)){T b;b.r=ex0(u.hi()).hi();return b;}
  double p=u.c[0];u.c[0]=0;
  double v=u.norm();ck(v<1.);
  T f=T(1)+u*(T(1)+u.div(2)*(T(1)+u.div(3)));
  f.inflate(.126*v*v*v*v);
  return ex0(p)*f;
}
// Current closed parameter interval, scaled by 40000.
T parameter;
inline T exponent(){return parameter.div(40000);}
inline T force(T z){
  T q=z*exponent();double v=q.norm();ck(v<8);
  int stages=0;
  for(;q.norm()>=.25;stages++)q=q*.5;
  T f(1);
  for(int j=12;j>=2;j--)f=T(1)+q.div(j)*f;
  T g=(q*f)*128;
  g.inflate(1e-15);
  for(int j=0;j<stages;j++)g=g*(T(2)+g*m);
  return g;
}
struct Box {T x,H,y;};
