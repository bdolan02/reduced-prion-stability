// Closed rectangles for 1 <= t <= 3. Compile with assertions and -ftrapv.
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

#include <utility>
#include <vector>
using namespace std;
using L = long long;
static_assert(sizeof(L) == 8);
using Z = __int128_t;
constexpr L S = 100000000, Q = 1000000000000;
constexpr Z ss = Z(S) * S;
// Quotients of nonnegative integers. Products use signed 128-bit arithmetic.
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
// Range reduction for -log(x/S). The series argument is at most 1/3.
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
// Closed forms for I1 and I2. Only upper endpoints are needed here.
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
// Lower/upper y, lower/upper F, upper eta and P, log t, then F log(t)/(y-1).
struct Point {
  L lo, hi_y, F, f, eta, P, log_l, log_u, gl, gu;
};
Point endpoint(L t, int j) {
  static map<pair<L, int>, Point> memo;
  auto key = make_pair(t, j);
  auto it = memo.find(key);
  if (it != memo.end())
    return it->second;
  assert(S <= t && t <= 3 * S);
  L l = S, h = S;
  for (int i = 1; i <= 11; i++) {
    l = mul(l, t);
    h = hi(h, t);
  }
  L F, f, eta;
  if (j == 0) {
    F = f = 6 * t - 2 * S;
    eta = divhi(6 * t, F);
  } else {
    L u = min(t, 13 * S / 10) - 21 * S / 20;
    L c = 86 * S / 21 + 11 * u / 20;
    L C = up(86 * S, 21) + up(11 * u, 20);
    F = mul(c, t);
    f = hi(C, t);
    eta = j == 1 ? S + up(Z(11) * t * S, 20 * c) : S;
  }
  if (t == S)
    return memo[key] = {l, h, F, f, eta, 11 * S / 2, 0, 0, F / 11, up(f, 11)};
  Pair r = series(t - S, t + S);
  L P = min(11 * S, up(Z(11) * l * S, l - S) - dn(Z(Q) * S, r.hi));
  L gl = dn(Z(F) * r.lo * S, Z(h - S) * Q),
    gu = up(Z(f) * r.hi * S, Z(l - S) * Q);
  return memo[key] = {
             l,  h, F, f, eta, P, dn(Z(r.lo) * S, Q), up(Z(r.hi) * S, Q),
             gl, gu};
}
// Bound (exp(x)-1)/x from below and exp(v) from above, both at scale S.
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
// The t interval is [l,r], the gamma interval is [a,b].
Bounds bounds(L l, L r, int j, L a, L b) {
  auto c = endpoint(l, j), d = endpoint(r, j);
  L s = 11 * c.log_l, v = 11 * d.log_u;
  L gain = dn(Z(55) * a * a * s, 60 * ss + Z(hi(a, v)) * hi(a, v));
  L P = d.P - 11 * a / 2 - gain;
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

// Backwards comparison. X above means 1-x. Here x is an upper bound on x,
// D is a lower bound on D1, [r,R] encloses lambda/y, and H is steps per unit.
bool lag(L b, L q, L H, L r, L R, L x, L y, L Y, L K, L D) {
  if (D <= 0 || r <= 0 || q <= 0 || R > 100 * S || K > 50 * S)
    return false;
  assert(b <= S / 5);
  if (D > S)
    q = max(S, divhi(q, S + dn(Z(b) * (D - S), D + S)));
  else
    q = divhi(q, D);
  L cap = S + up(ss * S, Z(y) * r), m = S + dn(ss * S, Z(Y) * R);
  L v = x, g = S, I = 0, B = D, es = S;
  L step = S + S / H + S / (2 * H * H) + S / (6 * H * H * H);
  for (L i = 1; i <= 9 * H; i++) {
    // Underestimate B(s) by a cubic in the increment at this step.
    L denom = H * S - hi(b, q) * (i - 1);
    if (denom <= q)
      return false;
    L delta = divhi(q, denom);
    L gain = mul(S - b, mul(delta, delta)) / 2;
    L factor = S - delta + gain - up(Z(delta) * delta * delta, 6 * ss);
    if (factor <= 0)
      return false;
    B = mul(B, factor);
    es = mul(es, step);
    L E = mul(es, B);
    if (B < 100 || E < 100 || r < 1000)
      return false;
    // x_s derivative is bounded above by a(C x_s - m).
    L C = S + up(ss * S, Z(r) * B);
    if (C >= 10 * H * S)
      return false;
    L d = hi(C, v) - m;
    L U = v + (d <= 0 ? d / (11 * H) : up(Z(d) * S, 10 * H * S - C));
    L M = min(cap, max(v, U));
    // g bounds exp(-s/10) y_s/y from below. I bounds its integral.
    L A = 9 * S / 10 - divhi(M, E);
    if (A <= -H * S || Z(y) * g * (H * S + min(A, L(0))) <= H * ss * S)
      return false;
    if (U <= 0)
      return true;
    I += dn(Z(g) * (2 * H * S + A), 2 * H * H * S);
    if (11 * S + 10 * I > 121 * K)
      return true;
    const L pos = max(A, L(0));
    g = dn(Z(g) * (2 * H * H * ss + Z(2) * H * S * A + Z(pos) * pos),
           2 * H * H * ss);
    v = min(cap - divlo(g, 11 * R), U);
    if (v <= 0)
      return true;
  }
  return false;
}

// Coordinates are X, t, w and gamma. Zero requests further subdivision.
using Box = array<Pair, 4>;
int check(Box z, int j, bool debug = false) {
  auto [X, U] = z[0];
  auto [l, r] = z[1];
  auto [w, W] = z[2];
  auto [a, b] = z[3];
  auto [F, eta, P, g, gly, ghy, q, G, y, Y] = bounds(l, r, j, a, b);
  assert(P >= eta);
  L I1 = integral(X, W, false), I2 = integral(X, w, true);
  L A = up(Z(eta) * I1 + Z(P - eta) * I2, S) - dn(Z(g) * (S - W), W);
  if (A <= S)
    return 1;
  L E = dn(Z(F) * ss, Z(11) * W * U);
  L L1 = A + G, x = S - U;
  Z T = Z(S) * (A - S);
  if (Z(4) * x * L1 * E > T * (4 * E + L1))
    return 2;
  L B = dn(Z(G) * ss, Z(W) * U);
  L C = L1 <= B ? L1 : B + divlo(L1 - B, Y);
  if (x == 0 || !C || !E)
    return 0;
  L v = up(T, x);
  // At r=1/D1 <= 1 the quadratic has to be nonpositive.
  L D = divlo(C, v);
  for (int m = 0; m < 2 && D > S; m++) {
    L e = m == 0 ? E : mul(E, S + dn(Z(a) * (D - S), D + S));
    L u = v + 4 * e - C;
    Z disc = Z(u) * u - Z(4) * (C + 2 * e) * (2 * e - v);
    if (disc < 0)
      return 3;
    L edge = u + rootceil(disc);
    if (edge <= 0)
      return 3;
    D = max(D, divlo(2 * (C + 2 * e), edge));
  }
  if (W >= S || !gly || !X)
    return 0;
  // V bounds lambda X/y. The filter identity forces k/y > 1/11.
  L V = up(ss * W, Z(S - W) * gly);
  L K = V + up(ss, y);
  if (11 * K <= S)
    return 4;
  if (b > S / 5 || !q || !w || !ghy || K > 50 * S)
    return 0;
  if (max({U - X, W - w, r - l, b - a}) > S / 8)
    return 0;
  L R = divhi(V, X);
  L rl = dn(Z(w) * ss * S, Z(S - w) * ghy * U);
  L width = max(U - X, W - w);
  L H = width > S / 24    ? 4
        : width > S / 60  ? 8
        : width > S / 125 ? 16
        : width > S / 400 ? 32
                          : 64;
  if (debug)
    printf("A=%lld E=%lld C=%lld D=%lld K=%lld r=%lld R=%lld q=%lld H=%lld\n",
           A, E, C, D, K, rl, R, q, H);
  if (lag(b, q, H, rl, R, S - X, y, Y, K, D))
    return 5;
  return 0;
}

bool run(int low, int top, int j) {
  L l = low * S / 100, r = top * S / 100;
  vector<Box> todo;
  todo.push_back(Box{{{0, S}, {l, r}, {0, S}, {0, S}}});
  // All cuts retain both copies of the common face.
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
    d[1] = 2 * d[1] * S / z[1].lo;
    if (z[3].lo >= S / 5)
      d[3] = 0;
    int k = int(max_element(d.begin(), d.end()) - d.begin());
    L m = (z[k].hi + z[k].lo) / 2;
    if (d[k] < 500 || leaves >= 8000000 || m <= z[k].lo || m >= z[k].hi) {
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
  assert(volume == ss * S * (r - l));
  printf("Band %d/100 to %d/100 direct, Cauchy, quadratic, k, lag, total", low,
         top);
  for (int i = 1; i <= 5; i++)
    printf(" %lld", counters[i]);
  printf(" %lld\n", leaves);
  fflush(stdout);
  return true;
}
int main() {
  static_assert(S % 100 == 0 && S % 10 == 0 && Q == 1000000000000);
  bool ok = true;
  int grid[] = {100, 105, 112, 120, 130, 150, 180, 220, 300};
  for (int i = 0; i < 8; ++i)
    ok = run(grid[i], grid[i + 1], i == 0 ? 0 : i < 4 ? 1 : 2) && ok;
  return ok ? 0 : 1;
}
