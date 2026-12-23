"""A simultaneous test of long stay runs anywhere in the ternary prime grid."""

from collections import Counter
from dataclasses import dataclass
from math import isqrt
from time import process_time

import gmpy2 as gp

from grid_sphere_three import rotations
from grid_sphere_threeproof import K, S

SCALE = 2**72
G = 2 * K // 3 - 4
PRECISION = 54


def power(n):
    """Return a, b for (1 + sqrt(-2))^n."""
    if not n:
        return gp.mpz(1), gp.mpz(0)
    a, b = power(n // 2)
    x, y = a * a - 2 * b * b, 2 * a * b
    return (x - 2 * y, x + y) if n % 2 else (x, y)


def inverse(value, n, modulus):
    """Lift the inverse of a unit through powers of three."""
    if n <= 20000:
        return gp.invert(value, modulus)
    previous = (n + 1) // 2
    q = gp.mpz(3) ** previous
    c = inverse(value % q, previous, q)
    return c * (2 - c * value % modulus) % modulus


def reverse(normal):
    alpha, beta, gamma = normal
    return (
        (alpha + 2 * beta, beta - 4 * alpha, 3 * gamma),
        (alpha + 2 * beta, 3 * gamma, beta - 4 * alpha),
        (alpha + 2 * beta, 3 * gamma, 4 * alpha - beta),
    )


def valuation(x):
    assert x
    n = 0
    while x % 3 == 0:
        x //= 3
        n += 1
    return n


@dataclass(frozen=True)
class Window:
    """Integers reduced modulo 3^precision, plus the low real projection bounds."""

    modulus: int
    a: int
    b: int
    u: int
    v: int
    p: int
    floor_x: int
    floor_y: int
    sign: int

    def cell(self, i, j):
        u = (self.u + self.a * i - 2 * self.b * j) % self.modulus
        v = (self.v + self.b * i + self.a * j) % self.modulus
        p = (self.p + self.sign * (self.b * i - self.a * j)) % self.modulus
        return u, v, p


def projections(g, precision):
    """Center the two necessary progressions for the target 2t²+1=0."""
    assert 1 <= precision <= g
    q = gp.mpz(3) ** g
    a, b = power(g)
    assert a * a + 2 * b * b == q
    x = inverse(2 * a, g + 1, 3 * q)
    x = (x + q * (x % 3)) % (3 * q)
    y = inverse(4 * b, g + 1, 3 * q)
    y = (y - q * (y % 3)) % (3 * q)
    quotient, rem = divmod(2 * a * x - 1, q)
    assert rem == 0 and quotient % 3 == 1
    assert 4 * b * y % (3 * q) == 2 * q + 1
    u, rem = divmod(a * x - 2 * b * y, q)
    assert rem == 0
    v, rem = divmod(b * x + a * y, q)
    assert rem == 0
    low = 3**precision
    a_low, b_low, u_low, v_low, x_low, r_low = [
        int(t % low) for t in (a, b, u, v, x, quotient)
    ]
    sign = (-1) ** g
    z_step = (2 * x_low**2 - r_low) * pow(4 * b_low * x_low, -1, low)
    p = sign * (z_step - v_low) % low
    assert p % 3 == 0 and (v_low - 2 * u_low) % 3 == 0
    # Independently impose the original quadratic test on the base cell.
    z = (sign * (-2 * b * x + q * v) + q * p) % (q * low)
    assert (2 * z * z + 1) % (q * low) == 0
    return Window(
        low,
        a_low,
        b_low,
        u_low,
        v_low,
        p,
        int(SCALE * x // q),
        int(SCALE * y // q),
        sign,
    )


def cells(window, deficit):
    # For deficit=2k-3g the bound on (X/q)^2+2(Y/q)^2 is 5*3^deficit.
    assert deficit >= 0
    radius = 5 * 3**deficit
    bound = isqrt(radius) + 3
    shifts = range(-3 * (bound // 3), bound + 1, 3)
    for i in shifts:
        dx = max(0, abs(window.floor_x + i * SCALE) - 1)
        if dx * dx > radius * SCALE * SCALE:
            continue
        for j in shifts:
            dy = max(0, abs(window.floor_y + j * SCALE) - 1)
            if dx * dx + 2 * dy * dy <= radius * SCALE * SCALE:
                yield i, j


def square_fit(d, rhs, modulus, bound):
    """Necessary square when one end of a run is short."""
    if modulus <= bound:
        return True
    z = (rhs * pow(d, -1, modulus)) % modulus
    return z <= bound and isqrt(z) ** 2 == z


def classify(u, v, p, d, length, precision):
    """Require a possible prefix height or a possible suffix coordinate."""
    if (v - 2 * u) % 9:
        return "prefix"
    if not p:
        return "open"
    e = valuation(p)
    if not d:
        return "open"
    order = valuation(d)
    if order % 2:
        return "odd valuation"
    m = order // 2
    if length - m < precision or 2 * e >= precision:
        return "open"
    # Use the last g stays of a run. A following switch gives a unit gamma.
    unit = d // 9**m
    if unit % 3 != 2:
        return "unit"
    p_unit = p // 3**e
    if m >= 1 and square_fit(unit, 5 * p * p, 3 ** (precision - order), 5 * 9**m // 2):
        return "open"
    h = m - e
    if h >= 1 and square_fit(unit, 2 * p_unit * p_unit, 3 ** (precision - order), 9**h):
        return "open"
    return "short end"


def run(k, s, g, precision):
    assert g + precision <= s and k - g >= 2 * precision and precision >= 2
    start = process_time()
    w = projections(g, precision)
    print("Window", w, "CPU", process_time() - start)
    counts = Counter()
    unresolved = []
    max_e = max_order = 0
    for i, j in cells(w, 2 * k - 3 * g):
        u, v, p = w.cell(i, j)
        d = (2 * p * p - u * u - 2 * v * v) % w.modulus
        if p and d:
            max_e = max(max_e, valuation(p))
            max_order = max(max_order, valuation(d))
        reason = classify(u, v, p, d, k - g, precision)
        counts[reason] += 1
        if reason == "open":
            unresolved.append((i, j))
    print(
        "Cells, classification, max orders, total CPU",
        sum(counts.values()),
        counts,
        max_e,
        max_order,
        process_time() - start,
    )
    print("Unresolved", len(unresolved), unresolved[:12])
    return w, unresolved


def verify():
    prefixes = [[(5, 1, 3)]]
    suffixes = [[(0, 1, 0)]]
    for _ in range(7):
        prefixes.append([child for p in prefixes[-1] for child in rotations(*p)])
        suffixes.append([child for normal in suffixes[-1] for child in reverse(normal)])
    total = hits = 0
    for g in range(1, 9):
        q = 3**g
        a, b = map(int, power(g))
        win = projections(g, g)
        x0 = pow(2 * a * (1 - q), -1, 3 * q)
        y0 = pow(4 * b * (1 + q), -1, 3 * q)
        for i, ps in enumerate(prefixes, 1):
            for x, t, y in ps:
                mid = (x, t, y)
                for _ in range(g):
                    mid = rotations(*mid)[0]
                for h, ls in enumerate(suffixes[: 9 - i]):
                    for alpha, beta, gamma in ls:
                        z = alpha * mid[0] + beta * mid[1] + gamma * mid[2]
                        u = x * beta - 2 * t * alpha
                        v = x * alpha + t * beta
                        p = y * gamma
                        X = a * u + 2 * b * v
                        Y = a * v - b * u
                        assert z == (-1) ** g * (-2 * b * X + q * v) + q * p
                        total += 1
                        target = (2 * z * z + 1) % (3 * q) == 0
                        assert target == any(
                            (X - s * x0) % (3 * q) == (Y - s * y0) % (3 * q) == 0
                            for s in (-1, 1)
                        )
                        if not target:
                            continue
                        hits += 1
                        sign = 1 if (X - x0) % (3 * q) == 0 else -1
                        r = (sign * X - x0) // q
                        s = (sign * Y - y0) // q
                        wu, wv, wp = win.cell(r, s)
                        assert (wu, wv) == (sign * u % q, sign * v % q)
                        assert ((2 * z * z + 1) % (q * q) == 0) == (wp == sign * p % q)
                        assert (
                            2 * p * p - u * u - 2 * v * v
                        ) == 5 * 9**i * gamma**2 + 2 * 9**h * y * y - 5 * 9 ** (i + h)
                        if (
                            h
                            and gamma % 3
                            and 2 * max(i, h) > 2 * min(i, h + valuation(y)) + 1
                        ):
                            assert valuation(2 * p * p - u * u - 2 * v * v) == 2 * min(
                                i, h + valuation(y)
                            )
    # Test the short-end rule on guaranteed actual paths of both shapes.
    modulus = 3**PRECISION
    checks = 0
    for i, h in ((2, 128), (129, 1), (145, 7), (9, 140), (70, 70)):
        for seed in range(91):
            x, t, y = 5, 1, 3
            alpha, beta, gamma = 0, 1, 0
            for j in range(i - 1):
                x, t, y = rotations(x, t, y)[(seed // (1 + j % 9) + j) % 3]
            for j in range(h):
                digit = 1 if j == h - 1 else (seed // (1 + j % 11) + j) % 3
                alpha, beta, gamma = reverse((alpha, beta, gamma))[digit]
            p = y * gamma % modulus
            u = (x * beta - 2 * t * alpha) % modulus
            v = (x * alpha + t * beta) % modulus
            d = (2 * p * p - u * u - 2 * v * v) % modulus
            assert classify(u, v, p, d, i + h, PRECISION) == "open"
            checks += 1
    print("Direct rotation checks, target hits, endpoint controls", total, hits, checks)


if __name__ == "__main__":
    verify()
    window, remaining = run(K, S, G, PRECISION)
    assert not remaining
