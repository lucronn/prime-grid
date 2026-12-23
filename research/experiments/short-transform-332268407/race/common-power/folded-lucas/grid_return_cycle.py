"""Exact controls for signed returns along the Proth squaring orbit."""
from math import isqrt

LAG = 1260
ODD = (1 << LAG) - 1


def prime(n):
    return n >= 2 and all(n % x for x in range(2, isqrt(n) + 1))


def cube_bound(m, d):
    """Any proper factor that is 1 mod 2^t would make n >= 1 + 2^(3t)."""
    t = (m + d.bit_length() + 2) // 3
    assert 2 * t <= m
    return t


def check_large():
    s, r, q = 1_073_751_551, 2_147_503_103, 4_295_006_207
    assert 2 * s + 1 == r and 2 * r + 1 == q
    assert all(prime(p) for p in (s, r, q))
    assert pow(3, r, q) == 1 and pow(2, s, r) == 1
    assert ODD % r
    m = 332_192_809
    d = 434818908825321968531557486033157259984812169854990855
    assert ODD % d == 0 and d % 3 == 2 and d.bit_length() == 179 < m
    # Lower and upper decimal bounds for log10(2).
    assert (m + 178) * 30102999566 > 100_000_053 * 10**11
    assert (m + 179) * 30102999567 < 100_000_054 * 10**11
    assert (1 + d * pow(2, m, q)) % q == 0
    assert all((1 + d * pow(2, m, x)) % x for x in range(3, 16_412, 2))
    assert m + LAG < s
    print("Counterexample m, d bits, tail strictly below, period at least",
          m, d.bit_length(), cube_bound(m, d), s)


def orbit(start, n, end):
    values = [start]
    for _ in range(end):
        values.append(values[-1] ** 2 % n)
    return values


def distinct_up_to_sign(values, n):
    return len({min(x, n - x) for x in values}) == len(values)


def check_small():
    primes = composites = no_return = indistinguishable = 0
    for m in range(9, 19):
        first = 5 if m % 2 else 1
        bits = 3 * (m // 2) - m
        for d in range(first, 1 << bits, 6):
            if ODD % d:
                continue
            t = cube_bound(m, d)
            n = 1 + (d << m)
            truth = prime(n)
            x = orbit(3, n, m + LAG)
            y = orbit(pow(3, ODD, n), n, m)
            assert all(x[i + LAG] == x[i] * y[i] % n for i in range(m + 1))
            assert truth == (y[m - 1] == n - 1)
            late = x[m + LAG] == x[m]
            early = x[t - 1 + LAG] == x[t - 1]
            assert truth == (late and not early)
            clean = distinct_up_to_sign(x[:m], n) and distinct_up_to_sign(y[:m], n)
            if truth:
                primes += 1
                assert clean
            else:
                composites += 1
                no_return += not late
                indistinguishable += clean and not late
    print("Reduced primes, composites, never return, also clean signed pairs",
          primes, composites, no_return, indistinguishable)


if __name__ == "__main__":
    check_large()
    check_small()
