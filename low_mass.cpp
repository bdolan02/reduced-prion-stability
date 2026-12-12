// Finite past comparison for D >= 1, y <= 1 on 1/13 <= a <= 1/12.
// Arguments rounded outwards on scale S. Verified by low_thirteenth.py.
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
  assert(a >= 0 && b > 0 && a / b <= INT64_MAX);
  return L(a / b);
}
L up(Z a, Z b) { return dn(a + b - 1, b); }
L mul(L a, L b) { return dn(Z(a) * b, S); }
L hi(L a, L b) { return up(Z(a) * b, S); }
L divlo(L a, L b) { return dn(Z(a) * S, b); }
L divhi(L a, L b) { return up(Z(a) * S, b); }

// Lower bound on exp(s) (1-gamma*s)^(1/gamma).
L decayLower(L b, L s) {
  L z = hi(b, s);
  if (z >= S)
    return 0;
  L t = divhi(S, 7 * (S - z));
  for (int i = 6; i >= 2; i--)
    t = up(S, i) + hi(z, t);
  L d = hi(s, hi(z, t));
  if (d >= 12 * S)
    return 0;
  L h = up(d, 16);
  L e = S - h + mul(h, h) / 2 - up(Z(h) * h * h, 6 * ss);
  for (int i = 0; i < 4; i++)
    e = mul(e, e);
  return e;
}
// Lower bound on (1+t)^(1/12).
L pastExp(L t) {
  L d = S + t, k = 0;
  while (d >= 2 * S) {
    d /= 2;
    k++;
  }
  L c = divlo(d - S, d + S), z = mul(c, c);
  L v = (k * 69314718 + 2 * c + 2 * mul(c, z) / 3 + 2 * mul(c, mul(z, z)) / 5) /
        12;
  return S + v + mul(v, v) / 2 + mul(v, mul(v, v)) / 6;
}
// X,y,K and i are lower endpoints for initial X,y,K,1/lambda.
// Ku,I are corresponding upper endpoints for K and 1/lambda.
// D is a lower bound on the initial D. b bounds gamma from above.
extern "C" int verify_low_mass(L b, L n, L X, L y, L K, L Ku, L i, L I, L D) {
  assert(0 < b && b <= S && 4 <= n && n <= 1024 && 0 <= X && X < S && 0 < y &&
         y <= S);
  assert(S <= K && K <= Ku && Ku <= 10000 * S && 0 <= i && i <= I &&
         I <= 20 * S && S <= D && D <= 100 * S);
  const L H = dn(ss, 13 * Ku - S), u = 13 * K - S;
  const L c = X + up(Z(13 * S - y) * I, 13 * S), m = S + i;
  L s = 0, B = 0, v = 0;
  for (L j = 0; j < 8 * n && v < S; j++) {
    L e = pastExp(mul(u, v)), h = H + v - B;
    L x = hi(e, S - X + hi(c, B)) - mul(e - S, m);
    if (x <= 0)
      return 1;
    L delta = std::min({S - v, S / n, 2 * h / n});
    if (!delta || s > 20 * S)
      return 0;
    L trial = s + up(Z(12) * delta * S * (n + 6), Z(11) * h * n);
    if (trial > 24 * S)
      return 0;
    L E = mul(D, decayLower(b, trial));
    L d = 11 * E - 6 * hi(hi(e, c), delta);
    if (d <= 0)
      return 0;
    L B1 = B + up(Z(12) * x * delta, d);
    if (B1 >= v + delta)
      return 0;
    L h1 = H + v + delta - B1;
    s += up(Z(6) * delta * S * (h + h1), Z(11) * h * h1);
    if (s > trial)
      return 0;
    v += delta;
    B = B1;
  }
  return v == S;
}
