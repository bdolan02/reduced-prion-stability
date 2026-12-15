// Independent dyadic intervals for the changed-clock check. C++20.
#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>

inline int current_panel = -1;
[[noreturn]] void fail(int line, const char* message) {
    std::fprintf(stderr, "failure at line %d panel %d: %s\n", line, current_panel, message);
    std::exit(1);
}
#define REQUIRE(cond) do { if (!(cond)) fail(__LINE__, #cond); } while (0)
using S = __int128_t;
using U = __uint128_t;
constexpr S unit = S(1) << 96, limit = S(1) << 118;

std::string decimal(S z) {
    if (z < 0) return "-" + decimal(-z);
    std::string s;
    do {
        s = char('0' + z % 10) + s;
        z /= 10;
    } while (z);
    return s;
}

S read_integer() {
    std::string s;
    REQUIRE(bool(std::cin >> s));
    bool neg = s.at(0) == '-';
    S v = 0;
    REQUIRE(s.size() > unsigned(neg));
    for (size_t j = neg; j < s.size(); ++j) {
        REQUIRE(s[j] >= '0' && s[j] <= '9');
        v = v * 10 + (s[j] - '0');
        REQUIRE(v < limit);
    }
    return neg ? -v : v;
}

// Endpoints are integer multiples of 2^-96.
struct I {
    S a, b;
    I(S lo, S hi) : a(lo), b(hi) { REQUIRE(-limit < lo && lo <= hi && hi < limit); }
    I(int x = 0) : I(x * unit, x * unit) {}
    void emit() const { std::cout << decimal(a) << ' ' << decimal(b) << '\n'; }
};
I operator+(I x, I y) { return I(x.a + y.a, x.b + y.b); }
I operator-(I x, I y) { return I(x.a - y.b, x.b - y.a); }
I operator/(I x, int k) {
    REQUIRE(k > 0);
    return I(x.a / k - 1, x.b / k + 1);
}

// Truncation toward zero of x*y / 2^96, for capped inputs.
inline S mul(S x, S y) {
    U X = x < 0 ? -x : x, Y = y < 0 ? -y : y;
    uint64_t xl = X, xh = X >> 64, yl = Y, yh = Y >> 64;
    U low = U(xl) * yl;
    U mid = U(xh) * yl + U(yh) * xl + (low >> 64);
    U high = U(xh) * yh;
    REQUIRE(high < (U(1) << 86));
    S z = S((high << 32) + (mid >> 32));
    return (x < 0) == (y < 0) ? z : -z;
}

I operator*(I x, I y) {
    S a=x.a, b=x.b, c=y.a, d=y.b, lo, hi;
    if (a >= 0) {
        lo = mul(c >= 0 ? a : b, c);
        hi = mul(d >= 0 ? b : a, d);
    } else if (b <= 0) {
        lo = mul(d >= 0 ? a : b, d);
        hi = mul(c >= 0 ? b : a, c);
    } else if (c >= 0) {
        lo = mul(a, d);
        hi = mul(b, d);
    } else if (d <= 0) {
        lo = mul(b, c);
        hi = mul(a, c);
    } else {
        lo = std::min(mul(a,d), mul(b,c));
        hi = std::max(mul(a,c), mul(b,d));
    }
    return {lo - 1, hi + 1};
}

I exp_at(S x) {
    REQUIRE(-64 * unit <= x && x <= 64 * unit);
    I u = I(x,x) / 64, w(1);
    for (int j=30; j>=1; --j) w = I(1) + (w*u)/j;
    w = w + I(-1,1);  // 3/31! < 2^-96
    for (int j=0; j<6; ++j) w = w*w;
    return w;
}
I exp_interval(I x) { return {exp_at(x.a).a, exp_at(x.b).b}; }
