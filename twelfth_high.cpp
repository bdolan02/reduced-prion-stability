// Closed rectangles for 1 <= t < infinity. Compile with assertions and -ftrapv.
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
constexpr L S = 100000000, Q = 1000000000000;
constexpr Z ss = Z(S) * S;
L dn(Z a, Z b) {
  assert(a >= 0 && b > 0 && a / b <= INT64_MAX);
  return L(a / b);
}
L up(Z a, Z b) {
  assert(a >= 0);
  return dn(a + b - 1, b);
}
L mul(L a, L b) { return dn(Z(a) * b, S); }
L hi(L a, L b) { return up(Z(a) * b, S); }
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
// Upper bound on I_1 or I_2, including limiting endpoints.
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
  assert(S <= t && t <= 13 * S / 4);
  L l = S, h = S;
  for (int i = 1; i <= 12; i++) {
    l = mul(l, t);
    h = hi(h, t);
  }
  const L start[] = {4000, 4400, 4850, 5100, 5250};
  L k = max(j / 2 - 1, 0);
  L c = start[j / 2] * (S / 1000) + k * min(t - S, S / 20);
  L F = mul(t, c), f = hi(t, c), eta = j % 2 ? S : S + divhi(k * t, c);
  if (t == S)
    return memo[key] = {l, h, F, f, eta, 12 * S / 2, 0, 0, F / 12, up(f, 12)};
  Pair r{};
  if (t > 3 * S) {
    Pair a = series(t - 2 * S, t + 2 * S), b = series(1, 3);
    r = {a.lo + b.lo, a.hi + b.hi};
  } else
    r = series(t - S, t + S);
  L P = min(12 * S, up(Z(12) * l * S, l - S) - dn(Z(Q) * S, r.hi));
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
// P bounds 12 ell. The fields gly,ghy enclose g*y when lag is used.
struct Bounds {
  L F, eta, P, g, gly, ghy, q, G, y, Y;
};
Bounds bounds(L l, L r, int j, L a, L b) {
  auto c = endpoint(l, j), d = endpoint(r, j);
  L s = 12 * c.log_l, v = 12 * d.log_u;
  L gain = dn(Z(60) * a * a * s, 60 * ss + Z(hi(a, v)) * hi(a, v));
  L P = max(max(c.eta, d.eta), d.P - 6 * a - gain);
  L low = taylor(mul(a, s));
  L gly = mul(mul(c.gl, c.lo), low);
  L g = max(divlo(gly, d.hi_y), mul(mul(d.gl, low), divlo(c.F, d.f)));
  L G = mul(mul(c.F, c.log_l), low);
  L q = 0, ghy = 0;
  if (b <= S / 5) {
    L u = hi(b, v);
    q = growth(u);
    L tail = divhi(6 * S, 6 * S - u);
    for (int i = 5; i >= 2; i--)
      tail = S + up(Z(tail) * u, i * S);
    ghy = hi(hi(d.gu, d.hi_y), tail);
  }
  return {c.F, max(c.eta, d.eta), P, g, gly, ghy, q, G, c.lo, d.hi_y};
}

// Bound exp(s)(1-b*q*s)^(1/b) from below.
L lagDecay(L b, L q, L s) {
  L a = hi(q, s), z = hi(b, a);
  if (z >= S)
    return 0;
  L t = divhi(S, 7 * (S - z));
  for (int i = 6; i >= 2; i--)
    t = up(S, i) + hi(z, t);
  L d = a - s + hi(a, hi(z, t));
  if (d >= 12 * S)
    return 0;
  L h = up(d, 16);
  L e = S - h + mul(h, h) / 2 - up(Z(h) * h * h, 6 * ss);
  for (int i = 0; i < 4; i++)
    e = mul(e, e);
  return e;
}
L qratio(L b, L q, L D) {
  if (D <= S)
    return divhi(q, D);
  L t = dn(Z(2) * b * (D - S), D + S);
  return max(S, divhi(q, S + t + mul(t, t) / 2));
}
// Lower bound on (1+t)^(1/11) with downward log reduction.
L pastExp(L t) {
  L d = S + t, k = 0;
  while (d >= 2 * S) {
    d /= 2;
    k++;
  }
  L c = divlo(d - S, d + S);
  L v = (k * 69314718 + 2 * c + 2 * mul(c, mul(c, c)) / 3) / 11;
  return S + v + mul(v, v) / 2;
}
// Integrate in consumed mass v. B and s are upper bounds at the
// current mass. D, Z1 are lower bounds for D and D_1. A failed
// comparison (including any small divisor) only requests subdivision.
bool lag(L b, L q, L n, L X, L y, L Y, L K, L kl, L rl, L R, L D, L Z1,
         bool debug) {
  if (!Z1 || !D || rl < 1000 || R > 100 * S || K > 40 * S || D > 500 * S)
    return false;
  const L H = min(100 * S, dn(ss, 12 * K - S)), u = max(L(0), 11 * kl - S);
  if (H < 1000)
    return false;
  const L i = dn(ss * S, Z(Y) * R), I = up(ss * S, Z(y) * rl);
  // x+c_true*B <= 1-X_min+c*B while B <= 1.
  L c = X + (y <= 12 * S ? up(Z(12 * S - y) * I, 12 * S)
                         : -dn(Z(y - 12 * S) * i, 12 * S));
  c = max(c, L(0));
  L m = S + i, g = qratio(b, q, Z1);
  L g2 = qratio(b, q, D), rho = max(S, divhi(Y, D));
  if (g > 100 * S || c > 50 * S || m > 50 * S)
    return false;
  L s = 0, B = 0, v = 0;
  for (L j = 0; j < 5 * n && v < S; j++) {
    L e = pastExp(mul(u, v)), h = H + v - B;
    L x = hi(e, S - X + hi(c, B)) - mul(e - S, m);
    if (x <= 0)
      return true;
    L delta = min({S - v, S / n, 2 * h / n});
    if (!delta || s > 15 * S)
      return false;
    L trial = s + up(Z(11) * delta * S * (n + 6), Z(10) * h * n);
    if (trial > 20 * S)
      return false;
    // First estimate from Z1, second from the frozen denominator.
    L E = mul(Z1 >= S ? D : Z1, lagDecay(b, g, trial));
    if (D >= S && D > Z1 && rho <= 10000 * S) {
      L w = hi(b, trial), u1 = hi(w, rho);
      if (u1 < S) {
        L e2 = mul(S - u1, S + w + mul(w, w) / 2);
        E = max(E, mul(D, min(e2, lagDecay(b, g2, trial))));
      }
    }
    // Affine comparison and reciprocal chord for elapsed time.
    L d = 20 * E - 11 * hi(hi(e, c), delta);
    if (d <= 0)
      return false;
    L B1 = B + up(Z(22) * x * delta, d);
    if (debug)
      printf("step %lld mass %lld B1 %lld trial %lld E %lld x %lld\n", j, v, B1,
             trial, E, x);
    if (B1 >= v + delta)
      return false;
    L h1 = H + v + delta - B1;
    s += up(Z(11) * delta * S * (h + h1), Z(20) * h * h1);
    if (s > trial)
      return false;
    v += delta;
    B = B1;
  }
  return v == S;
}

using Box = array<Pair, 4>;
int check(Box z, int j, bool debug = false) {
  auto [X, U] = z[0];
  auto [l, r] = z[1];
  auto [w, W] = z[2];
  auto [a, b] = z[3];
  auto [F, eta, P, g, gly, ghy, q, G, y, Y] = bounds(l, r, j, a, b);
  assert(P >= eta);
  L x = S - U, x1 = S - X;
  L I1 = integral(X, W, false), I2 = integral(X, w, true);
  L A = up(Z(eta) * I1 + Z(P - eta) * I2, S) - dn(Z(g) * (S - W), W);
  if (A <= S)
    return 1;
  L E = dn(Z(F) * ss, Z(12) * W * U);
  L L1 = A + G;
  if (Z(4) * x * L1 * E > Z(S) * (A - S) * (4 * E + L1))
    return 2;
  // Jensen lower bounds on two slopes. Interpolate first in w.
  L d1 = dn(Z(4) * ss * ss, Z(3) * (S + x1) * (S + x1) * (2 * S - w));
  L t1 = S + hi(x1, S - w), d2 = dn(Z(2) * ss * S, Z(3) * t1 * t1);
  L J = integral(X, w, false);
  assert(I1 >= J);
  L slope = mul(eta, d1) + mul(P - eta, mul(d2, S - w));
  A -= min((eta * (I1 - J)) / S + dn(Z(g) * S * (W - w), Z(W) * W),
           mul(P - eta, mul(d2, mul(x, W - w))));
  if (A <= S)
    return 1;
  if (!x)
    return 0;
  L A0 = max(S, A - mul(slope, x1 - x));
  L v = max(divhi(A - S, x1), divhi(A0 - S, x));
  L1 = A0 + G;
  L p = divlo(L1, 4 * E + L1);
  L gain = mul(mul(E, min(a, S / 5)), mul(p, mul(p, p))) * 7 / 2;
  if (v < dn(Z(4) * E * L1, 4 * E + L1) + gain)
    return 2;
  L B = dn(Z(G) * ss, Z(W) * U);
  L C = L1 <= B ? L1 : B + divlo(L1 - B, Y);
  if (!C || !E)
    return 0;
  // D here bounds D_1. Below, D0 bounds the full denominator.
  L D = divlo(C, v);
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
  L K = V + up(ss, y);
  if (12 * K <= S)
    return 4;
  if (b > S / 5 || !q || !w || !ghy || K > 40 * S)
    return 0;
  if (max({U - X, W - w, r - l, b - a}) > S / 8)
    return 0;
  L R = divhi(V, X);
  L vl = dn(Z(w) * ss, Z(S - w) * ghy), kl = vl + dn(ss, Y);
  L rl = divlo(vl, U);
  L D0 = max(D, divlo(L1, v));
  if (v < L1) {
    Z disc = Z(v) * (L1 + 4 * E) - Z(4) * L1 * E;
    if (disc < 0)
      return 2;
    L f = divlo(L1 + 4 * E, 4 * E + rootceil(disc));
    D0 = max(D0, mul(f, f));
  }
  L width = max(U - X, W - w);
  L H = width > S / 24     ? 8
        : width > S / 60   ? 16
        : width > S / 120  ? 32
        : width > S / 300  ? 64
        : width > S / 1000 ? 128
                           : 256;
  if (debug)
    printf("A=%lld E=%lld C=%lld D=%lld D0=%lld K=%lld r=%lld R=%lld q=%lld "
           "H=%lld\n",
           A, E, C, D, D0, K, rl, R, q, H);
  if (lag(b, q, H, X, y, Y, K, kl, rl, R, D0, D, debug))
    return 5;
  return 0;
}
bool run(int low, int top, int j) {
  L l = low * S / 100, r = top * S / 100;
  vector<Box> todo;
  L band[] = {0, 25, 45, 65, 85, 1000};
  assert(S <= l && l < r && r <= 13 * S / 4);
  assert((j % 2 == 0 && r <= 21 * S / 20) || (j % 2 == 1 && l >= 21 * S / 20));
  L lo = band[j / 2] * (S / 1000), h = band[j / 2 + 1] * (S / 1000);
  if (h == S) {
    todo.push_back(Box{{{0, S}, {l, r}, {0, S}, {S / 5, S}}});
    todo.push_back(Box{{{0, S}, {l, r}, {0, S}, {lo, S / 5}}});
  } else
    todo.push_back(Box{{{0, S}, {l, r}, {0, S}, {lo, h}}});
  Z volume = 0;
  array<L, 6> counters{};
  L leaves = 0;
  while (!todo.empty()) {
    Box z = todo.back();
    todo.pop_back();
    int code = check(z, j);
    array<L, 4> d;
    for (int i = 0; i < 4; i++)
      d[i] = z[i].hi - z[i].lo;
    if (code) {
      counters[code]++;
      leaves++;
      volume += Z(d[0]) * d[1] * d[2] * d[3];
      continue;
    }
    d[1] = 3 * d[1] * S / z[1].lo;
    if (z[3].lo >= S / 5)
      d[3] = 0;
    int k = int(max_element(d.begin(), d.end()) - d.begin());
    L m = (z[k].hi + z[k].lo) / 2;
    if (d[k] < 500 || leaves >= 1000000 || m <= z[k].lo || m >= z[k].hi) {
      printf("Unresolved %d to %d at %lld leaves, scale %lld\n", low, top,
             leaves, S);
      for (auto p : z)
        printf(" %lld %lld\n", p.lo, p.hi);
      check(z, j, true);
      fflush(stdout);
      return false;
    }
    Box other = z;
    z[k].hi = other[k].lo = m;
    todo.push_back(other);
    todo.push_back(z);
  }
  assert(volume == ss * (h - lo) * (r - l));
  printf("Profile %d ", j / 2);
  printf("Band %d/100 to %d/100 direct, Cauchy, quadratic, k, lag, total", low,
         top);
  for (int i = 1; i <= 5; i++)
    printf(" %lld", counters[i]);
  printf(" %lld\n", leaves);
  fflush(stdout);
  return true;
}

// For t >= 13/4, F >= 13 and log(t) >= 2*(9/17+(9/17)^3/3) > 15/13.
void tail() {
  assert(2 * 13 * (9 * 3 * 17 * 17 + 9 * 9 * 9) > 15 * 3 * 17 * 17 * 17);
  vector<array<Pair, 2>> todo;
  todo.push_back({{{0, S}, {0, S}}});
  Z area = 0;
  L leaves = 0;
  while (!todo.empty()) {
    auto z = todo.back();
    todo.pop_back();
    auto [X, U] = z[0];
    auto [w, W] = z[1];
    L A = integral(X, W, false) + 11 * integral(X, w, true);
    L E = dn(Z(13) * ss * S, Z(12) * W * U), L1 = A + 15 * S;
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
  printf("Tail t >= 13/4, total %lld\n", leaves);
}
int main() {
  assert(series(1, 3).lo >= 69314718 * (Q / S));
  int grid[] = {100, 105, 110, 115, 120, 125, 130, 140, 160, 200, 250, 325};
  for (int j = 0; j < 5; j++)
    for (int i = 0; i < 11; i++)
      if (!run(grid[i], grid[i + 1], 2 * j + (i >= 1)))
        return 1;
  tail();
  return 0;
}
