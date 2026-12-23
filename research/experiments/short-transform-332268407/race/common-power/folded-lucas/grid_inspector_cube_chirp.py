"""Single-orbit scalar chirps on the quartic grid."""

import resource
from collections import Counter
from math import isqrt

from flint import arb, ctx, nmod_mat

from grid_inspector_union import ARCHIVE, VARIABLE


def valuation(n, p):
    assert n
    count = 0
    while n % p == 0:
        count += 1
        n //= p
    return count


def full_scale():
    assert 4 * (2 ** min(ARCHIVE) - len(ARCHIVE)) ** 2 > 3 * 4 ** min(ARCHIVE)
    assert all(r % 3 for r in VARIABLE) and all(k % 2 for k in ARCHIVE)
    bottom = 2 * (3 + 2 * sum(ARCHIVE))
    assert bottom == 332_192_814
    ternary = 52_397_581
    bits = ternary * arb(3).log() / arb(2).log()
    assert 83_048_201 < bits and 7 + 4 * bits < bottom
    limits = []
    for ell in range(3, 12012, 2):
        if any(ell % p == 0 for p in range(3, isqrt(ell) + 1, 2)):
            continue
        r = valuation(ell * ell - 1, 2)
        power, extra = (6, 1) if ell == 3 else (4, 5)
        j = (bottom - extra) // power - r - 4
        assert power * (j + r + 4) + extra <= bottom
        limits.append((j + 1, ell, r))
    assert len(limits) == 1439
    assert limits[0] == (55_365_462, 3, 3)
    assert min(limits[1:]) == (83_048_185, 8191, 14)
    print(
        "Parity log2 nodes, mod 3 and other odd minima",
        bits.str(13),
        limits[0],
        min(limits[1:]),
    )


def count(t):
    n = isqrt(t) + 1
    result = 0
    for u in range(-n, n + 1):
        y = t - u - 4 * u * u
        if y > 0:
            result += isqrt(y) ** 2 == y
    return result


def witnesses():
    checked = 0
    for ell in (2, 3, 5, 7, 11, 13):
        radix = 3 if ell == 2 else 2
        r = valuation(ell * ell - 1, radix)
        for j in range(3):
            for x in range(1, radix**r):
                if x % radix == 0:
                    continue
                # Small probes use the actual empty radius modulo the local ring.
                modulus = radix ** (j + r)
                n = 16
                for k in ARCHIVE:
                    n = n * (pow(2, k, modulus) - 1) ** 2 % modulus
                target = (n * n + radix**j * x) % modulus
                p = 97 if ell == 2 and j == 0 and x == 2 else 17
                exponent = {2: 4, 3: 6}.get(ell, 2)
                for s in range(1, 2**14, 2):
                    t, remainder = divmod(p * s**exponent - 1, 16)
                    if remainder or t % modulus != target:
                        continue
                    if ell >= 5 and any(
                        s % (d * d) == 0 for d in range(3, isqrt(s) + 1, 2)
                    ):
                        continue
                    assert count(t) % ell
                    checked += 1
                    break
                else:
                    raise AssertionError("Missing witness")
    print("Local shells with direct nonzero counts", checked)


def rank_control(n, ell, alpha, beta):
    # Write omega^2 = alpha + beta * omega in the residue field.
    radix = 3 if ell == 2 else 2
    r = valuation(ell * ell - 1, radix)
    period = radix**r
    roots = []
    x, y = 1, 0
    for _ in range(period):
        roots.append((x, y))
        x, y = alpha * y % ell, (x + beta * y) % ell
    assert len(set(roots)) == period and (x, y) == (1, 0)

    shells = Counter(
        u + 4 * u * u + v * v - n * n
        for u in range(-n // 2, n // 2)
        for v in range(1, n + 1)
    )
    layers = set()
    for d, c in shells.items():
        if d and c % ell:
            j = valuation(d, radix)
            layers.add((j, (d // radix**j) % period))
    m = period * radix ** max(j for j, x in layers)
    while m <= 2 * max(map(abs, shells)):
        m *= radix
    # Columns are the individual chirps and their multiples by omega.
    mat = nmod_mat(2 * m, 2 * m, ell)
    trace = [0] * (2 * m)
    for i in range(m):
        a = pow(ell**2, i, period * m)
        values = [0] * (2 * m)
        for d, c in shells.items():
            power, pos = divmod(a * d, m)
            x, y = roots[power % period]
            values[2 * pos] += c * x
            values[2 * pos + 1] += c * y
        for k in range(0, 2 * m, 2):
            x, y = values[k : k + 2]
            mat[k, 2 * i] = x % ell
            mat[k + 1, 2 * i] = y % ell
            mat[k, 2 * i + 1] = alpha * y % ell
            mat[k + 1, 2 * i + 1] = (x + beta * y) % ell
            trace[k] += x
            trace[k + 1] += y
    assert [s % ell for s in trace] == [shells[0] * m % ell] + [0] * (2 * m - 1)
    expected = int(shells[0] % ell != 0) + sum(
        m // (period * radix**j) for j, x in layers
    )
    assert mat.rank() == 2 * expected
    return m, expected


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (5, 6))
    ctx.prec = 128
    ctx.threads = 1
    full_scale()
    witnesses()
    for n in (2, 4, 6, 8):
        print(
            "Radius, (nodes, rank) for 2,3,5",
            n,
            [rank_control(n, *args) for args in ((2, 1, 1), (3, 1, 2), (5, 2, 0))],
        )
