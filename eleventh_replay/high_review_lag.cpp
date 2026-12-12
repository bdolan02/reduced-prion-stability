// Optional fixed-point lag accelerator for high_review.py.
// Build clang++ -std=c++17 -O3 -ftrapv -shared -fPIC high_review_lag.cpp -o
// high_review_lag.so
#ifdef NDEBUG
#error Enable assertions.
#endif
#include <algorithm>
#include <cassert>
#include <climits>
#include <cstdint>

using ll = std::int64_t;
using wide = __int128_t;
constexpr ll S = 1000000000;
constexpr wide T = wide(S) * S;
constexpr wide U = T * S;
constexpr ll STEP = S / 500;

static ll narrow(wide x) {
  assert(INT64_MIN < x && x <= INT64_MAX);
  return static_cast<ll>(x);
}
static ll ceildiv(wide x, wide y) {
  assert(y > 0);
  return narrow(x / y + (x > 0 && x % y != 0));
}
static ll floordiv(wide x, wide y) {
  assert(y > 0 && x >= 0);
  return narrow(x / y);
}

static ll powfloor(ll x, ll degree) {
  ll value = S;
  while (degree > 0) {
    if (degree % 2)
      value = floordiv(wide(value) * x, S);
    degree /= 2;
    if (degree)
      x = floordiv(wide(x) * x, S);
  }
  return value;
}

extern "C" int verify_lag(ll n, ll N, ll q, ll r, ll R, ll D, ll x, ll y, ll Y,
                          ll K) {
  if (n < 5 || n > 1000000 || N < 4 || N > 64 || q < S || r < 10000 || R < r ||
      D < 10000 || x <= 0 || x > S || y < S || Y < y || K <= 0)
    return 0;
  if (D > S) {
    const ll l = floordiv(wide(2) * S * (D - S), D + S);
    q = std::max(S, ceildiv(wide(q) * n * S, n * S + l));
  } else
    q = ceildiv(wide(q) * S, D);
  q = ceildiv(q, STEP) * STEP;
  const ll m = S + floordiv(U, wide(Y) * R);
  const ll cap = S + ceildiv(U, wide(y) * r);
  const ll step = S + S / N + S / (2 * N * N) + S / (6 * N * N * N) +
                  S / (24 * N * N * N * N);
  const ll h = N * S;
  ll e = S, v = x, G = S, area = 0;
  for (ll i = 1; i <= 10 * N; ++i) {
    const ll f = S - ceildiv(wide(i) * q, n * N);
    if (f <= 0)
      break;
    const ll raw = powfloor(f, n);
    e = floordiv(wide(e) * step, S);
    const ll B = floordiv(wide(raw) * D, S);
    const ll E = floordiv(wide(floordiv(wide(e) * raw, S)) * D, S);
    if (!B || !E || wide(B) * r < 1000000000)
      break;
    const ll c = S + ceildiv(U, wide(B) * r);
    if (c > 100000 * S || v > 100000 * S)
      break;
    const ll d = ceildiv(wide(c) * v, S) - m;
    ll upper = cap;
    if (d <= 0)
      upper = v + ceildiv(wide(d) * (22 * h + c), 242 * N * h);
    else if (c < 30 * h)
      upper = v + ceildiv(wide(d) * (60 * h + c), 20 * N * (30 * h - c));
    const ll M = std::min(cap, std::max(v, upper));
    const ll A = 9 * S / 10 - ceildiv(wide(S) * M, E);
    if (A <= -h || wide(y) * G * (h + std::min(A, ll(0))) <= N * U)
      break;
    if (upper <= 0)
      return 1;
    const wide p = A > 0 ? wide(A) * A : 0;
    area += floordiv(G * (6 * wide(h) * h + 3 * wide(A) * h + p),
                     6 * wide(N) * h * h);
    if (11 * S + 10 * area > wide(121) * K)
      return 1;
    G = floordiv(G * (2 * wide(h) * h + 2 * wide(A) * h + p), 2 * wide(h) * h);
    const ll diff = ceildiv(T, y) - G / 11;
    v = std::min(upper, S + ceildiv(wide(diff) * S, diff > 0 ? r : R));
    if (v <= 0)
      return 1;
  }
  return 0;
}
