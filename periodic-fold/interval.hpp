// Integer endpoints with common denominator 2^P.
#pragma once
#include <gmpxx.h>
#include <algorithm>
#include <stdexcept>
#include <iostream>
#include <string>
struct I{
    static constexpr int P=224;
    static inline const mpz_class scale=mpz_class(1)<<P;
    mpz_class l,u;
    I()=default;
    I(long a):l(scale*a),u(l){}
    I(mpz_class a,mpz_class b):l(std::move(a)),u(std::move(b)){
        if(l>u)throw std::runtime_error("interval order");
    }
    static I decimal(std::string s){
        bool neg=s.at(0)=='-';
        if(neg)s.erase(0,1);
        size_t p=s.find('.');
        if(p==std::string::npos)p=s.size();
        else s.erase(p,1);
        if(s.empty()||s.find_first_not_of("0123456789")!=std::string::npos)throw std::runtime_error("decimal");
        mpz_class d,t=mpz_class(s,10)*scale,a,b;
        if(neg)t=-t;
        mpz_ui_pow_ui(d.get_mpz_t(),10,s.size()-p);
        mpz_fdiv_q(a.get_mpz_t(),t.get_mpz_t(),d.get_mpz_t());
        mpz_cdiv_q(b.get_mpz_t(),t.get_mpz_t(),d.get_mpz_t());
        return {a,b};
    }
    I& operator+=(const I&b){l+=b.l;u+=b.u;return *this;}
    I& operator-=(const I&b){mpz_class a=l-b.u;u-=b.l;l=std::move(a);return *this;}
    friend I operator+(I a,const I&b){return a+=b;}
    friend I operator-(I a,const I&b){return a-=b;}
    friend I operator-(const I&a){return {-a.u,-a.l};}
    friend I operator*(const I&a,const I&b){
        I c;
        if(a.l>=0){
            c.l=(b.l>=0?a.l:a.u)*b.l;
            c.u=(b.u>=0?a.u:a.l)*b.u;
        }else if(a.u<=0){
            c.l=(b.u>=0?a.l:a.u)*b.u;
            c.u=(b.l>=0?a.u:a.l)*b.l;
        }else if(b.l>=0){
            c.l=a.l*b.u;c.u=a.u*b.u;
        }else if(b.u<=0){
            c.l=a.u*b.l;c.u=a.l*b.l;
        }else{
            c.l=std::min(a.l*b.u,a.u*b.l);
            c.u=std::max(a.l*b.l,a.u*b.u);
        }
        mpz_fdiv_q_2exp(c.l.get_mpz_t(),c.l.get_mpz_t(),P);
        mpz_cdiv_q_2exp(c.u.get_mpz_t(),c.u.get_mpz_t(),P);
        return c;
    }
    I& operator*=(const I&b){return *this=*this*b;}
    friend I operator/(const I&a,int d){
        if(d<=0)throw std::runtime_error("integer denominator");
        I c;
        mpz_fdiv_q_ui(c.l.get_mpz_t(),a.l.get_mpz_t(),d);
        mpz_cdiv_q_ui(c.u.get_mpz_t(),a.u.get_mpz_t(),d);
        return c;
    }
    I inv()const{
        if(u<0)return -(-*this).inv();
        if(l<=0)throw std::runtime_error("zero denominator");
        static const mpz_class t=scale*scale;
        I c;
        mpz_fdiv_q(c.l.get_mpz_t(),t.get_mpz_t(),u.get_mpz_t());
        mpz_cdiv_q(c.u.get_mpz_t(),t.get_mpz_t(),l.get_mpz_t());
        return c;
    }
    friend I operator/(const I&a,const I&b){return a*b.inv();}
    friend std::ostream&operator<<(std::ostream&o,const I&a){return o<<a.l<<" "<<a.u;}
};
I scalar_exp(const I&t){
    static_assert(I::P<=256);
    if(t.l< -32*I::scale||t.u>32*I::scale)throw std::runtime_error("exp domain");
    auto point=[](const mpz_class&a){
        I x=I(a,a)/64,v(1);
        for(int i=60;i>=1;i--)v=I(1)+(x*v)/i;
        // exp(1/2) (1/2)^61 / 61! < 2^-256.
        v+=I(-1,1);
        for(int i=0;i<6;i++)v*=v;
        return v;
    };
    I a=point(t.l);
    if(t.l==t.u)return a;
    return {a.l,point(t.u).u};
}
