// Finite past comparison for D >= 1, y <= 1 on 1/14 <= a <= 1/13.
// Arguments rounded outwards on scale S. Verified by low_fourteenth.py.
#ifdef NDEBUG
#error Enable assertions
#endif
#include <algorithm>
#include <cassert>
#include <cstdint>

using L = long long;
using Z = __int128_t;
constexpr L S = 100000000;
constexpr Z ss = Z(S) * S;
L dn(Z a, Z b) {
  assert(a >= 0 && b > 0);
  if ((a | b) <= INT64_MAX)
    return L(a) / L(b);
  assert(a/b <= INT64_MAX);
  return L(a / b);
}
L up(Z a, Z b) { return dn(a + b - 1, b); }
L mul(L a, L b) { return dn(Z(a) * b, S); }
L hi(L a, L b) { return up(Z(a) * b, S); }
L divlo(L a, L b) { return dn(Z(a) * S, b); }
L divhi(L a, L b) { return up(Z(a) * S, b); }

L cup(Z p, Z q) { return p < 0 ? -dn(-p, q) : up(p, q); }
L logLower(L u) {
  assert(u >= S);
  L k = 0;
  while (u >= 2*S) {
    u /= 2;
    ++k;
  }
  L c = divlo(u-S, u+S), v = mul(c,c);
  return k * 69314718 + 2*c + 2*mul(c,v)/3 + 2*mul(c,mul(v,v))/5;
}
L growth(L v) {
  assert(0 <= v && v < 6 * S);
  L u = divhi(6 * S, 6 * S - v);
  for (int i = 5; i >= 1; i--)
    u = S + up(Z(u) * v, i * S);
  return u;
}
L logUpper(L u) {
  assert(u >= S);
  L k = 0;
  while (u >= 2 * S) {
    u = up(u, 2);
    ++k;
  }
  L c = divhi(u - S, u + S), v = hi(c, c);
  L w = divhi(S, 7 * (S - v));
  w = up(S, 5) + hi(v, w);
  w = up(S, 3) + hi(v, w);
  return k * 69314719 + 2 * hi(c, S + hi(v, w));
}
// Lower bound on (1-b*a)_+^(1/b). Here a bounds gamma times positive W, b bounds gamma.
L Wdecay(L b, L a) {
  L z = hi(b, a);
  if (z >= S)
    return 0;
  L t = divhi(S, 7 * (S - z));
  for (int i = 6; i >= 2; i--)
    t = up(S, i) + hi(z, t);
  L d = a + hi(a, hi(z, t));
  if (d >= 12 * S)
    return 0;
  L h = up(d, 16);
  L e = S - h + mul(h, h) / 2 - up(Z(h) * h * h, 6 * ss);
  for (int i = 0; i < 4; i++)
    e = mul(e, e);
  return e;
}
// Lower bound on (1+t)^(1/13).
L pastExp(L t) {
  L d = S + t, k = 0;
  while (d >= 2 * S) {
    d /= 2;
    k++;
  }
  L c = divlo(d - S, d + S), z = mul(c, c);
  L v = (k * 69314718 + 2 * c + 2 * mul(c, z) / 3 + 2 * mul(c, mul(z, z)) / 5) /
        13;
  return S + v + mul(v, v) / 2 + mul(v, mul(v, v)) / 6;
}
// X,y,K and i are lower endpoints for initial X,y,K,1/lambda.
// Ku,I are corresponding upper endpoints for K and 1/lambda.
// D is a lower bound on the initial D. a and b enclose gamma.
// Y is an upper bound on y, and n is a mesh parameter.
extern "C" int verify_low_mass(L b, L n, L X, L y, L K, L Ku, L i, L I, L D, L Y, L a) {
  assert(0 < b && b <= S && 4 <= n && n <= 1024 && 0 <= X && X < S && 0 < y &&
         y <= S);
  assert(S <= K && K <= Ku && Ku <= 10000 * S && 0 <= i && i <= I &&
         I <= 20 * S && S <= D && D <= 100 * S);
  const L H = dn(ss, 14 * Ku - S), u = 14 * K - S;
  const L c = X + up(Z(14 * S - y) * I, 14 * S), m = S + i;
  assert(y <= Y && Y <= S && b <= S / 5);
  assert(0 <= a && a <= b);
  const L init = logLower(divlo(D, Y));
  const L Hup = up(ss, 13 * K - S);
  L s = 0, B = 0, v = 0, W = 0;
  for (L j = 0; j < 10 * n && v < S; j++) {
    L e = pastExp(mul(u, v)), h = H + v - B;
    L x = hi(e, S - X + hi(c, B)) - mul(e - S, m);
    if (x <= 0)
      return 1;
    L delta = std::min({S - v, S / n, 2 * h / n});
    if (!delta || s > 20 * S)
      return 0;
    // Bootstrap both B <= nu and B <= B_0 + 2*(nu - nu_0).
    L h0 = h - delta;
    if (h0 <= 0)
      return 0;
    L rate = up(Z(13) * delta * S, Z(12) * h0);
    L trial = s + rate;
    if (trial > 24 * S)
      return 0;
    L tau = up(trial, 13) + logUpper(std::max(S, divhi(h0, H))) - init;
    L arg = cup(Z(b) * tau, S);
    L ew = hi(b, rate);
    if (arg >= 5 * S || ew >= S || arg < -5*S)
      return 0;
    L A = arg >= 0 ? growth(arg)
                   : divhi(S, S-arg + mul(-arg,-arg)/2 + mul(mul(-arg,-arg),-arg)/6);
    L C = cup(Z(A-S)*S,b) + cup(Z(W >= 0 ? b : a)*W,S);
    L R = Hup + v + delta;
    L cost = std::max(C, A + cup(Z(C-A)*h0,R));
    L entered = W;
    if (cost >= 0)
      W += divhi(hi(rate,cost), S-ew);
    else
      W -= dn(Z(14)*delta*(-cost),Z(13)*h0);
    if (W > 1000 * S || W < -1000 * S)
      return 0;
    L E = mul(D, Wdecay(b, hi(b,std::max({W,entered,L(0)}))));
    L d = 24 * E - 13 * hi(hi(e, c), delta);
    if (d <= 0)
      return 0;
    L B1 = B + up(Z(26) * x * delta, d);
    if (B1 >= v + delta || B1 >= B + 2 * delta)
      return 0;
    L h1 = H + v + delta - B1;
    s += up(Z(13) * delta * S * (h + h1), Z(24) * h * h1);
    if (s > trial)
      return 0;
    v += delta;
    B = B1;
  }
  return v == S;
}
