"""Optional floating-point predictors for the lower rows, outside the proof."""
from math import exp


def field(z, r):
    x, H, y = z
    E = exp(x)
    K = 32768 * exp(y)
    return ((H - E / 128 - K) / (1 + K / 128),
            1 - H / 128 - E + E / 16384,
            128 * (exp(r * (x - y) / 6400) - 1))


def shift(z, v, h):
    return tuple(a + h * b for a, b in zip(z, v))


def rk4(z, h, r):
    a = field(z, r)
    b = field(shift(z, a, h * .5), r)
    c = field(shift(z, b, h * .5), r)
    d = field(shift(z, c, h), r)
    v = tuple(i + 2 * j + 2 * k + l for i, j, k, l in zip(a, b, c, d))
    return shift(z, v, h / 6)


def time_guess(r, h=0, t=0):
    z = (-1, -4.05 + h, -9.502495 + .52 * h + t)
    s = 1 / 128
    for j in range(3000):
        u = rk4(z, s, r)
        if z[0] > -1 >= u[0] and u[1] < 0:
            step = s * (z[0] + 1) / (z[0] - u[0])
            u = rk4(z, step, r)
            return j * s + step - (u[0] + 1) / field(u, r)[0]
        z = u
    raise ValueError(r)


def rows():
    edges = [*range(0, 50, 5), *range(50, 100, 10), *range(100, 501, 20)]
    for a, b in zip(edges, edges[1:]):
        r = (a + b) / 200
        d = .0001
        f = time_guess(r)
        h = (time_guess(r, d) - time_guess(r, -d)) / (2 * d)
        t = (time_guess(r, 0, d) - time_guess(r, 0, -d)) / (2 * d)
        w = (time_guess(r + d) - time_guess(r - d)) / (2 * d)
        yield (a, b, *(round(v * 100000) for v in (f, h, t, w)))


if __name__ == "__main__":
    for row in rows():
        print("{%3d,%3d,%7d,%7d,%7d,%7d}," % row)
