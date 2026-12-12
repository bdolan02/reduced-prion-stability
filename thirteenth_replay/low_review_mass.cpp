// Independent comparison of the fraction of the weighted past.
// For 1/13 <= a <= 1/12, 0 < y <= 1, D >= 1, D > x.
// Build with assertions and signed-overflow and undefined-behavior traps.
#ifdef NDEBUG
#error Assertions must be enabled
#endif
#include <cassert>
#include <cstdint>
using I = int64_t;
using W = __int128_t;
constexpr I S = 1000000000LL;
constexpr W SS = W(S) * S;
I narrow(W t) {
  assert(t >= -W(INT64_MAX) && t <= INT64_MAX);
  return I(t);
}
I lo(W p, W q) {
  assert(q > 0);
  return narrow(p / q - (p < 0 && p % q));
}
I hi(W p, W q) {
  assert(q > 0);
  return narrow(p / q + (p > 0 && p % q));
}
I ml(I p, I q) { return lo(W(p) * q, S); }
I mh(I p, I q) { return hi(W(p) * q, S); }
I dl(I p, I q) { return lo(W(p) * S, q); }
I dh(I p, I q) { return hi(W(p) * S, q); }
I plog(I t) {
  // Lower bound for log(t), t>=1, using powers of two and 2atanh.
  assert(t >= S);
  I p = 0;
  while (t >= 2 * S) {
    t /= 2;
    p++;
  }
  I z = dl(t - S, t + S), w = ml(z, z), v = S / 15;
  for (int k = 13; k >= 1; k -= 2)
    v = S / k + ml(w, v);
  return 2 * ml(z, v) + p * 693147180;
}
I ep(I v) {
  // Lower bound on exp(v)-1 for nonnegative arguments.
  assert(v >= 0);
  I d = S;
  for (int k = 5; k >= 2; k--)
    d = S + ml(d, v) / k;
  return ml(d, v);
}
I eu(I v) {
  // Upper bound on exp(v) for 0<=v<7.
  assert(0 <= v && v < 7 * S);
  I d = hi(7 * SS, 7 * S - v);
  for (int k = 6; k >= 1; k--)
    d = S + hi(W(d) * v, k * S);
  return d;
}
I phi(I s, I g, I q) {
  // min(1,exp(s)(1-g*q*s)_+^(1/g)), rounded down.
  assert(0 <= q && q <= S && g > 0);
  I t = mh(s, q), u = mh(t, g);
  if (u >= S)
    return 0;
  I v = dh(u, 2 * S - u), w = mh(v, v);
  if (w >= S)
    return 0;
  I A = hi(SS, 11 * (S - w));
  for (int k = 9; k >= 1; k -= 2)
    A = hi(S, k) + mh(A, w);
  I l = hi(2 * W(t) * A, 2 * S - u) - s;
  if (l >= 16 * S)
    return 0;
  if (l <= 0)
    return S;
  I z = dl(S, eu(hi(l, 4)));
  z = ml(z, z);
  return ml(z, z);
}
struct Bounds {
  I X, U, y, L, R, g, D;
  I h0, u, a, q;
  // Lower bound for (1+a*v)^(1/12)-1, with a=13*K_lower-1.
  // This coefficient applies only here. The actual u is bounded
  // from above by the u field (13*K_upper-1).
  I power(I v) const { return ep(plog(S + ml(a, v)) / 12); }
  // Check the right endpoint of the lower chord estimate for y_s/y.
  bool enough(I v, I b, I e) const {
    if (v >= b)
      return true;
    I h = S - mh(u, b - v);
    return h > 0 && ml(S + e, h) > S;
  }
  // Bound x_s by 1 + X*(T-1) at b, T increasing affine in b.
  I upper(I b, I e) const {
    I r = mh(S + e, b), p = r - e;
    I z = p - ml(y, ml(S + e, b)) / 13;
    I T = p + dh(z, z < 0 ? R : L);
    return S + mh(T - S, T < S ? X : U);
  }
  I slope(I e) const { return mh(U, mh(S + e, S + dh(S - y / 13, L))); }
  bool run(I n) const {
    assert(1 <= n && n <= 512);
    I step = S / n;
    assert(step * n == S);
    I b = 0, s = 0, e = 0;
    for (I j = 0; j < n; j++) {
      I v = j * step;
      I M = upper(b, e);
      if (M <= 0)
        return true;
      I C = slope(e), next = power(v + step);
      I h = h0 + v - b;
      if (h <= 0)
        return false;
      I dt = hi(12 * SS, W(11) * n * h);
      bool ok = false;
      for (int k = 0; k < 7; k++) {
        if (s + dt > 40 * S)
          return false;
        I E = ml(D, phi(s + dt, g, q));
        if (E <= S / 10000)
          return false;
        I den = 11 * n * E;
        I z = dh(12 * C, den);
        if (z >= 3 * S)
          return false;
        // Use (exp(z)-1)/z <= (6+z)/(6-2z).
        I d = hi(W(12) * S * M * (6 * S + z), W(den) * (6 * S - 2 * z));
        I H = h + step - d;
        if (H <= 0 || !enough(v + step, b + d, next))
          return false;
        // Integrate the chord of the reciprocal of the affine H bound.
        I inc = hi(6 * SS * (h + H), W(11) * n * h * H);
        if (inc < dt) {
          s += inc;
          b += d;
          e = next;
          ok = true;
          break;
        }
        dt = inc + 1 + (inc - dt) / 3;
      }
      if (!ok)
        return false;
    }
    return true;
  }
};
// X and U are endpoints of X=1-x. L,R bound lambda*X, y,Y bound y.
// alpha and g are the exponent endpoints. D is the denominator lower bound.
extern "C" int mass(I X, I U, I L, I R, I y, I Y, I alpha, I g, I D, I n) {
  assert(0 <= X && X <= U && U <= S && L >= 0 && L <= R);
  assert(y > 0 && y <= Y && Y <= S && alpha >= 0 && alpha <= g && 0 < g &&
         g <= S);
  assert(D >= S);
  if (L < S / 10000 || R > 500 * S || y < S / 1000 || D > 100 * S)
    return 0;
  I K = dh(S + R, y), k = dl(S + L, Y);
  assert(K >= k && k >= S);
  if (K > 5000 * S)
    return 0;
  I u = 13 * K - S, h0 = dl(S, u), a = 13 * k - S;
  I q = dh(S, S + ep(ml(alpha, plog(dl(D, Y)))));
  Bounds B{X, U, y, L, R, g, D, h0, u, a, q};
  return B.run(n) ? 1 : 0;
}
