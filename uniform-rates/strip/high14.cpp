// Closed rectangles for 1 <= t < infinity. See FOURTEENTH.md. Compile with
// assertions and -ftrapv.
#ifdef NDEBUG
#error Assertions must be enabled.
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <tuple>
#include <utility>
#include <vector>
using namespace std;
using L = long long;
using Z = __int128_t;
constexpr L K0=14, N0=K0-1, D2=K0-2;
constexpr L S = 100000000, Q = 1000000000000;
constexpr Z ss = Z(S) * S;
L dn(Z a, Z b) {
  assert(a >= 0 && b > 0);
  if ((a | b) <= INT64_MAX)
    return L(a) / L(b);
  assert(a / b <= INT64_MAX);
  return L(a / b);
}
L up(Z a, Z b) {
  assert(a >= 0);
  return dn(a + b - 1, b);
}
L mul(L a, L b) {
  assert(a >= 0 && b >= 0);
  if ((a | b) < (1LL << 32))
    return static_cast<uint64_t>(a) * b / S;
  return dn(Z(a) * b, S);
}
L hi(L a, L b) {
  assert(a >= 0 && b >= 0);
  if ((a | b) < (1LL << 32))
    return (static_cast<uint64_t>(a) * b + (S - 1)) / S;
  return up(Z(a) * b, S);
}
L divlo(L a, L b) { return dn(Z(a) * S, b); }
L divhi(L a, L b) { return up(Z(a) * S, b); }
L rootceil(Z v) {
  assert(v >= 0);
  L l = 0, u = 1;
  while (Z(u) * u < v)
    u *= 2;
  while (u - l > 1) {
    L m = (u + l) / 2;
    if (Z(m) * m >= v)
      u = m;
    else
      l = m;
  }
  return u;
}
struct Pair {
  L lo, hi;
};
// Return Q times 2 atanh(a/b), using rounding in both directions.
Pair series(L a, L b) {
  assert(0 <= 2 * a && 2 * a <= b && b > 0);
  L v = dn(Z(a) * Q, b), V = up(Z(a) * Q, b);
  L w = dn(Z(v) * v, Q), W = up(Z(V) * V, Q);
  L s = 0, h = 0;
  for (int i = 1; i <= 49; i += 2) {
    s += 2 * v / i;
    h += up(2 * V, i);
    v = dn(Z(v) * w, Q);
    V = up(Z(V) * W, Q);
  }
  return {s, h + 1};
}
Pair nlog(L x) {
  assert(0 < x && x <= S);
  static map<L, Pair> memo;
  auto it = memo.find(x);
  if (it != memo.end())
    return it->second;
  static Pair two = series(1, 3);
  L y = x, k = 0;
  while (y * 2 < S) {
    y *= 2;
    ++k;
  }
  Pair a = series(S - y, S + y);
  return memo[x] = {a.lo + k * two.lo, a.hi + k * two.hi};
}
// Upper bound on I_1 (second=false) or I_2, including limits.
L integral(L X, L w, bool second) {
  L x = S - X, u = S - w;
  Z k = ss - Z(x) * u;
  if (k == 0)
    return S / 2;
  if (!x || (second && !u))
    return 0;
  if (!second) {
    L a = X ? up(Z(S) * nlog(x).hi, X) : Q;
    L b = w ? (u ? dn(Z(u) * nlog(u).lo, w) : 0) : Q;
    return min(S, up(ss * x * (a - b), k * Q));
  }
  L h = up(ss * (nlog(x).hi + nlog(u).hi), k);
  return min(S, up(Z(S) * x * u * (h - Q), k * Q));
}
struct Point {
  L lo, hi_y, F, f, eta, P, log_l, log_u, gl, gu;
};
Point endpoint(L t, int j) {
  static map<pair<L, int>, Point> memo;
  auto key = make_pair(t, j);
  auto it = memo.find(key);
  if (it != memo.end())
    return it->second;
  assert(S <= t && t <= 5 * S);
  L l = S, h = S;
  for (int i = 1; i <= K0; i++) {
    l = mul(l, t);
    h = hi(h, t);
  }
  L c = j * (S / 10000);
  L F = mul(t, c), f = hi(t, c), eta = S;
  if (t == S)
    return memo[key] = {l, h, F, f, eta, K0 * S / 2, 0, 0, F / K0, up(f, K0)};
  Pair r{};
  if (t > 3 * S) {
    Pair a = series(t - 2 * S, t + 2 * S), b = series(1, 3);
    r = {a.lo + b.lo, a.hi + b.hi};
  } else
    r = series(t - S, t + S);
  L P = min(K0 * S, up(Z(K0) * l * S, l - S) - dn(Z(Q) * S, r.hi));
  L gl = dn(Z(F) * r.lo * S, Z(h - S) * Q),
    gu = up(Z(f) * r.hi * S, Z(l - S) * Q);
  return memo[key] = {
             l,  h, F, f, eta, P, dn(Z(r.lo) * S, Q), up(Z(r.hi) * S, Q),
             gl, gu};
}
L taylor(L x) { return S + mul(x, S / 2 + mul(x, S / 6 + mul(x, S / 24))); }
L growth(L v) {
  assert(0 <= v && v < 6 * S);
  L u = divhi(6 * S, 6 * S - v);
  for (int i = 5; i >= 1; i--)
    u = S + up(Z(u) * v, i * S);
  return u;
}
struct Bounds {
  L F, eta, P, g, gly, ghy, q, G, y, Y;
};
Bounds bounds(L l, L r, int j, L a, L b) {
  auto c = endpoint(l, j), d = endpoint(r, j);
  L s = K0 * c.log_l, v = K0 * d.log_u;
  L gain = dn(Z(5*K0) * a * a * s, 60 * ss + Z(hi(a, v)) * hi(a, v));
  L P = max(max(c.eta, d.eta), d.P - K0 * a / 2 - gain);
  L low = taylor(mul(a, s));
  L gly = mul(mul(c.gl, c.lo), low);
  L g = max(divlo(gly, d.hi_y), mul(mul(d.gl, low), divlo(c.F, d.f)));
  L G = mul(mul(c.F, c.log_l), low);
  L q = 0, ghy = 0;
  if (b <= S / 4) {
    L u = hi(b, v);
    q = growth(u);
    L tail = divhi(6 * S, 6 * S - u);
    for (int i = 5; i >= 2; i--)
      tail = S + up(Z(tail) * u, i * S);
    ghy = hi(hi(d.gu, d.hi_y), tail);
  }
  return {c.F, max(c.eta, d.eta), P, g, gly, ghy, q, G, c.lo, d.hi_y};
}

L qratio(L b, L q, L D) {
  if (D <= S)
    return divhi(q, D);
  L t = dn(Z(2) * b * (D - S), D + S);
  return max(S, divhi(q, S + t + mul(t, t) / 2));
}
// Lower bound on (1+t)^(1/(K0-1)) via powers of two.
L pastExp(L t) {
  L d = S + t, k = 0;
  while (d >= 2 * S) {
    d /= 2;
    k++;
  }
  L c = divlo(d - S, d + S);
  L v = (k * 69314718 + 2 * c + 2 * mul(c, mul(c, c)) / 3) / N0;
  return S + v + mul(v, v) / 2;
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
// Lower bound on (1-b*a)_+^(1/b). Here a bounds W, b bounds gamma.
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
// Expanding back to lag s. Strong uses y_s>=y, weak uses y_s>=1.
bool lag(L b, L q, L n, L X, L U, L y, L Y, L K, L kl, L rl, L R, L D, L Z1,
         bool strong) {
  if (!Z1 || !D || rl < 1000 || R > 100 * S || K > 40 * S || D > 500 * S)
    return false;
  const L H = min(100 * S, dn(ss, K0 * K - S)),
          u = max(L(0), (kl >= S ? K0 : N0) * kl - S);
  if (H < 1000)
    return false;
  const L i = dn(ss * S, Z(Y) * R), I = up(ss * S, Z(y) * rl);
  L slope = y <= K0 * S ? up(Z(K0 * S - y) * I, K0 * S)
                        : -dn(Z(y - K0 * S) * i, K0 * S);
  L c = U + slope, m = S + i;
  if (c <= 0 || c > 50 * S || m > 50 * S)
    return false;
  auto ratio = [&](L Z0) {
    if (Z0 >= S)
      return qratio(b, q, Z0);
    L loss = up(Z(b) * (S - Z0), Z0);
    return divhi(q, max(Z0, S - loss));
  };
  L g = ratio(Z1), g2 = ratio(D);
  // When Y<D_1 the actual ratio (y/z)^gamma can be below 1.
  L base2=growth(hi(b,69314719)),base3=growth(hi(b,109861229));
  L sh = Z1>Y ? dn(Z(2)*S*(Z1-Y),Z1+Y) : 0;
  if (g > 100 * S || g2 > 100 * S)
    return false;
  bool second = strong && (Z1 < S || D > Z1);
  L s = 0, B = 0, v = 0, W = 0, W2 = 0;
  // B, s and both deficits are upper bounds. Every trial cap is checked.
  L e = S, prev = S;
  for (L j = 0; j < 7 * n && v < S; j++) {
    L h = H + v - B;
    if (h < 10)
      return false;
    L T = B > S ? U : X;
    L x = hi(e, S - T + hi(max(L(0), T + slope), B)) - mul(e - S, m);
    if (x <= 0)
      return true;
    L delta = min({S - v, S / n, 5 * h / n});
    if (!delta || s > 15 * S)
      return false;
    L cap = hi(delta, prev + up(3 * S, n)) + 1;
    L old = W, old2 = W2;
    bool done = false;
    for (int attempt = 0; attempt < 6; attempt++) {
      W = old;
      W2 = old2;
      // The reciprocal chord controls lag inside the trial step.
      L h2 = h + delta - cap;
      if (h2 <= 0)
        return false;
      L trial = s + up(Z(N0) * delta * S * (h + h2), Z(2*D2) * h * h2);
      if (trial > 20 * S)
        return false;
      L h0 = min(h, h2);
      L rate = up(Z(N0) * delta * S, Z(D2) * h0);
      L ew = hi(b, rate),
        ex = hi(b, up(trial, N0) + logUpper(max(S, divhi(h0, H))));
      if (ew >= S || ex >= 5 * S)
        return false;
      L A = growth(ex);
      auto phi = [&](L &w, L G, bool first) {
        L C = hi(G, A);
        if (first && sh) {
          L u=up(trial,N0)+logUpper(max(S,divhi(h0,H)));
          C=growth(hi(b,max(0LL,u-sh)));
        }
        L W0=hi(b,w),value=max(C-S+W0,hi(b,C));
        if (C-S+W0<hi(b,C)){
          for (L k : {2LL,3LL}){
            L Hk=hi(C,k==2?base2:base3);
            L d=up(Z(b)*Hk,k*S);
            value=min(value,max(d,Hk-S+W0-dn(Z(b)*(k-1)*Hk,k*S)));
          }
        }
        w += divhi(hi(rate,value), S-ew);
        return w > 20 * S ? L(0) : Wdecay(b, w);
      };
      L E = mul(Z1 >= S && strong ? D : Z1, phi(W, g, true));
      L st = hi(b, trial), factor = S + st + mul(st, st) / 2;
      if (Z1 < S)
        E = min(E, mul(factor, max(L(0), Z1 - hi(st, q))));
      if (second) {
        L E2 = mul(D, phi(W2, g2, false));
        E = max(E, min(E2, mul(factor, max(L(0), D - hi(st, max(Y, D))))));
      }
      L d = 2*D2 * E - N0 * hi(hi(e, c), delta);
      if (d <= 0)
        return false;
      L B1 = B + up(Z(2*N0) * x * delta, d);
      if (B1 >= B + cap) {
        cap = (B1 - B) + (B1 - B - cap) / 3 + 2;
        continue;
      }
      prev = divhi(B1 - B, delta);
      L h1 = H + v + delta - B1;
      L delta_s = up(Z(N0) * delta * S * (h + h1), Z(2*D2) * h * h1);
      if (s + delta_s > trial)
        return false;
      e = pastExp(mul(u, v + delta));
      if (B1 >= v + delta) {
        L excess = divhi(B1 - v - delta, H);
        if (excess >= S)
          return false;
        L value = mul(e, S - excess);
        if (strong ? value <= S : mul(y, value) <= S)
          return false;
      }
      s += delta_s;
      v += delta;
      B = B1;
      done = true;
      break;
    }
    if (!done)
      return false;
  }
  return v == S;
}

using Box = array<Pair, 4>;
struct Row {
  L a, b, low, high, c, M;
  vector<L> values;
};
struct Segment {
  L L0, L1, V0, V1, M, low, high;
};
Segment step;
L linear(L t, bool upper) {
  auto [l, r, p, q, m, u, v] = step;
  Z y = Z(r - t) * p + Z(t - l) * q;
  return upper ? up(y, r - l) : dn(y, r - l);
}

int check(Box z, int j) {
  auto [X, U] = z[0];
  auto [l, r] = z[1];
  auto [w, W] = z[2];
  auto [a, b] = z[3];
  auto [F, eta, P, g, gly, ghy, q, G, y, Y] = bounds(l, r, j, a, b);
  assert(P >= eta);
  L x = S - U, x1 = S - X;
  auto [lt, ht, pa, pb, M, lo, top] = step;
  if (lo && Z(W) * S * S < Z(S - W) * mul(lo, X) * g)
    return 6;
  L gup = ghy ? divhi(ghy, y) : up(hi(j * (S / 10000), r), K0);
  if (top && Z(w) * S * S > Z(S - w) * hi(top, U) * gup)
    return 6;
  if (lo) {
    L r0 = mul(mul(lo, X), g);
    w = max(w, divlo(r0, S + r0));
  }
  if (top) {
    L r1 = hi(hi(top, U), gup);
    W = min(W, divhi(r1, S + r1));
  }
  if (w > W)
    return 6;
  L I1 = integral(X, W, false), I2 = integral(X, w, true);
  L A = up(Z(eta) * I1 + Z(P - eta) * I2, S) - dn(Z(g) * (S - W), W);
  L E = dn(Z(F) * ss, Z(K0) * W * U);
  // Correct A and G. The denominator coefficient B uses the original G.
  L shift = 0, penalty = 0;
  if (pa || pb) {
    if (top && Z(K0)*(S + hi(top,U)) <= y) return 4;
    assert(lo > 0 && g > 0);
    L il = divhi(S, lo), iu = top ? divlo(S, top) : 0;
    if (w)
      il = min(il, up(Z(hi(U, gup)) * (S - w), w));
    if (W < S)
      iu = max(iu, dn(Z(mul(X, g)) * (S - W), W));
    if (y>K0*S) il=min(il,divhi(K0*U,y-K0*S));
    if (il < iu)
      return 6;
    L T = hi(j * (S / 10000), r);
    L block = divhi(hi(x1, hi(T, U + divhi(il, g))), K0 * mul(M, mul(M, M)));
    L psi = max(linear(l, true), linear(r, true));
    L psilo = min(linear(l, false), linear(r, false));
    L z = min(X, M), z1 = divlo(z, M), chi = mul(z1, mul(z1, z1));
    if (pa <= pb) {
      L v = dn(Z(pb - pa) * l, K0 * (ht - lt));
      shift = mul(mul(chi, v), mul(x, E));
    } else {
      L v = up(Z(pa - pb) * r, K0 * (ht - lt));
      L z2 = divhi(min(U, M), M), chihi = hi(z2, hi(z2, z2));
      L bound = hi(min(U, M), block);
      if (X && w)
        bound = min(bound, hi(chihi, hi(x1, up(Z(T) * ss, Z(K0) * w * X))));
      shift = -hi(v, bound);
    }
    assert(X >= M || U <= M);
    if (U <= M) {
      L de = dn(Z(3) * x * mul(F, X + divlo(iu, gup)), K0 * hi(M, hi(M, M)));
      shift += mul(mul(de, psilo), X + iu) / K0;
      penalty = up(hi(hi(3 * block, psi), max(L(0), hi(Y - S, il) - X)), N0);
    }
  }
  A -= shift;
  L G1 = G - penalty;
  bool neg = G1 <= -S;
  if (!neg && A <= S)
    return 1;
  L L1 = A + G1;
  if (!neg && Z(4) * x * L1 * E > Z(S) * (A - S) * (4 * E + L1))
    return 2;
  // Jensen slopes give an affine upper bound on A.
  L d1 = dn(Z(4) * ss * ss, Z(3) * (S + x1) * (S + x1) * (2 * S - w));
  L t1 = S + hi(x1, S - w), d2 = dn(Z(2) * ss * S, Z(3) * t1 * t1);
  L J = min(I1,integral(X, w, false));
  assert(I1 >= J);
  L slope = mul(eta, d1) + mul(P - eta, mul(d2, S - w));
  A -= min((eta * (I1 - J)) / S + dn(Z(g) * S * (W - w), Z(W) * W),
           mul(P - eta, mul(d2, mul(x, W - w))));
  if (!neg && A <= S)
    return 1;
  if (!x)
    return 0;
  L A0 = max(S, A - mul(slope, x1 - x));
  L v = max(divhi(max(0LL, A - S), x1), divhi(A0 - S, x));
  L1 = max(A0, S + mul(x, v)) + G1;
  if (!neg) {
  L p = divlo(L1, 4 * E + L1);
  L gain = mul(mul(E, min(a, S / 5)), mul(p, mul(p, p))) * 7 / 2;
  if (v < dn(Z(4) * E * L1, 4 * E + L1) + gain)
    return 2;
  }
  L B = dn(Z(G) * ss, Z(W) * U);
  L C = L1 <= B ? L1 : B + divlo(L1 - B, Y);
  if (C <= -E || !E)
    return 0;
  // D bounds D_1 from below. D0 bounds D itself.
  L D;
  if (C <= v) {
    Z discriminant = Z(v)*v+Z(4)*E*(v-C);
    D = divlo(2*(E+C),2*E+v+rootceil(discriminant));
  } else {
    assert(v>0);
    D=divlo(C,v);
  }
  for (int m = 0; m < 3 && D > S; m++) {
    L h = mul(E, S + dn(Z(a) * (D - S), D + S));
    L c = 81 * C - 10 * h, e = 81 * h, v1 = 81 * v - 6 * h;
    L u = v1 + 4 * e - c;
    Z disc = Z(u) * u - Z(4) * (c + 2 * e) * (2 * e - v1);
    if (disc < 0)
      return 3;
    L edge = u + rootceil(disc);
    if (edge <= 0)
      return 3;
    D = max(D, divlo(2 * (c + 2 * e), edge));
  }
  if (W >= S || !gly || !X)
    return 0;
  L V = up(ss * W, Z(S - W) * gly);
  if (top)
    V = min(V, divhi(hi(top, U), y));
  L K = V + up(ss, y);
  if (K0 * K <= S)
    return 4;
  if (b > S / 4 || !q || !w || !ghy || K > 40 * S)
    return 0;
  if (max({U - X, W - w, r - l, b - a}) > S / 8)
    return 0;
  L R = divhi(V, X);
  L vl = max(dn(Z(w) * ss, Z(S - w) * ghy), divlo(mul(lo, X), Y)),
    kl = vl + dn(ss, Y);
  L rl = max(divlo(vl, U), divlo(lo, Y));
  if (top)
    R = min(R, divhi(top, y));
  L D0 = max({D, x, v && L1>0 ? divlo(L1, v):0LL});
  if (v >= L1 && D0 < S && E+L1>0) {
    Z dis = Z(v) * v + Z(4) * E * (v - L1);
    D0 = max(D0, divlo(2 * (E + L1), 2 * E + v + rootceil(dis)));
  }
  if (v < L1) {
    assert(!neg);
    Z disc = Z(v) * (L1 + 4 * E) - Z(4) * L1 * E;
    if (disc < 0)
      return 2;
    L f = divlo(L1 + 4 * E, 4 * E + rootceil(disc));
    D0 = max(D0, mul(f, f));
  }
  L width = max(U - X, W - w);
  L H = width > S / 35     ? 12
        : width > S / 85   ? 20
        : width > S / 190  ? 40
        : width > S / 400  ? 72
        : width > S / 1000 ? 128
                           : 384;
  if (lag(b, q, H, X, U, y, Y, K, kl, rl, R, D0, D, true))
    return 5;
  if (y > S && lag(b, q, H, X, U, y, Y, K, kl, rl, R, D0, D, false))
    return 5;
  return 0;
}
#include <iostream>
#include <sstream>
#include <string>
bool run(Row &p, L index) {
  const auto &[al, be, lo, rh, c, M, copy] = p;
  const auto &vals = p.values;
  L a = al * S / 1000, b = be * S / 1000;
  assert(0 <= a && a < b && b <= S && M > 0 && M < S && c >= 35000 &&
         c <= 100000);
  assert(vals.size() >= 1 && vals.size() <= 401);
  assert(vals.front() == 0 && vals.back() == 0);
  Z volume = 0;
  array<L, 7> counters{};
  L leaves = 0;
  int cnt = 0;
  for (int idx = 0; idx < 400;) {
    int j = idx + 1;
    auto val = [&](size_t i) { return i < vals.size() ? vals[i] : 0LL; };
    if (!val(idx) && !val(j))
      while (j < 400 && !val(j + 1) && j - idx < 25)
        j++;
    L l = S + S * idx / 100, r = S + S * j / 100;
    step = {l, r, val(idx), val(j), M, lo * S, rh * S};
    vector<Box> todo;
    for (auto v : {Pair{0, M}, Pair{M, S}}) {
      if (b > S / 4 && a < S / 4) {
        todo.push_back(Box{{v, {l, r}, {0, S}, {S / 4, b}}});
        todo.push_back(Box{{v, {l, r}, {0, S}, {a, S / 4}}});
      } else
        todo.push_back(Box{{v, {l, r}, {0, S}, {a, b}}});
    }
    while (!todo.empty()) {
      Box z = todo.back();
      todo.pop_back();
      int code = check(z, c);
      array<L, 4> d;
      for (int i = 0; i < 4; i++)
        d[i] = z[i].hi - z[i].lo;
      if (code) {
        counters[code]++;
        leaves++;
        volume += Z(d[0]) * d[1] * d[2] * d[3];
        continue;
      }
      d[1] = 6 * d[1] * S / z[1].lo;
      d[3] = z[3].lo >= S / 4 ? 0 : d[3];
      int k = int(max_element(d.begin(), d.end()) - d.begin());
      L m = (z[k].hi + z[k].lo) / 2;
      if (d[k] < 600 || leaves >= 1200000 || m <= z[k].lo || m >= z[k].hi) {
        printf("Unresolved %lld %d at %lld leaves", index, idx, leaves);
        for (auto pp : z)
          printf(" %lld", pp.lo);
        printf("\n");
        fflush(stdout);
        cnt++;
        break;
      }
      Box other = z;
      z[k].hi = other[k].lo = m;
      todo.push_back(other);
      todo.push_back(z);
    }
    if (cnt > 0 || leaves >= 1200000)
      return false;
    idx = j;
  }
  if (cnt)
    return false;
  assert(volume == ss * (b - a) * (4 * S));
  printf("Profile %lld", index);
  for (int i = 1; i <= 6; i++)
    printf(" %lld", counters[i]);
  printf(" %lld\n", leaves);
  fflush(stdout);
  return true;
}
void tail() {
  assert(series(1,2).hi<=109861229*(Q/S));
  assert(35 * (112+18) > 27 * 2 * 81);
  vector<array<Pair, 2>> todo;
  todo.push_back({{{0, S}, {0, S}}});
  Z area = 0;
  L leaves = 0;
  while (!todo.empty()) {
    auto z = todo.back();
    todo.pop_back();
    auto [X, U] = z[0];
    auto [w, W] = z[1];
    L A = integral(X, W, false) + N0 * integral(X, w, true);
    L E = dn(Z(35) * ss * S, Z(2*K0) * W * U), L1 = A + 27 * S;
    if (A <= S || Z(4) * (S - U) * L1 * E > Z(S) * (A - S) * (4 * E + L1)) {
      leaves++;
      area += Z(U - X) * (W - w);
      continue;
    }
    int k = (U - X >= W - w ? 0 : 1);
    L m = (z[k].lo + z[k].hi) / 2;
    assert(leaves < 100000 && m > z[k].lo && m < z[k].hi);
    auto other = z;
    z[k].hi = other[k].lo = m;
    todo.push_back(other);
    todo.push_back(z);
  }
  assert(area == ss);
  printf("Tail t >= 5, total %lld\n", leaves);
}

int main() {
  assert(series(1, 3).lo >= 69314718 * (Q / S) &&
         series(1, 3).hi <= 69314719 * (Q / S));
  L line = 0, upper = 0;
  bool ok = true;
  string v;
  while (getline(cin, v)) {
    istringstream a(v);
    Row p;
    if (!(a >> p.a >> p.b >> p.low >> p.high >> p.c >> p.M))
      return 1;
    
    assert(0<=p.a && p.a<p.b && p.b<=1000);
    upper = p.high;
    assert(p.low >= 0 && (upper == 0 || upper > p.low));
    p.M *= S / 10000;
    L x;
    while (a >> x) {
      assert(x >= 0);
      p.values.push_back(x * (S / 10000));
    }
    assert(a.eof());
    if(!run(p,line))ok=false;
    line++;
  }

  assert(cin.eof() && line>0);
  tail();
  return ok?0:1;
}
