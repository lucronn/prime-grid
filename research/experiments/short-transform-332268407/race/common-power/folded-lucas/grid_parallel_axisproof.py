"""Bounds and direct two-axis tests for grid_parallel_axisproof.md."""
from collections import defaultdict
from math import factorial, gcd, isqrt
from time import process_time

from flint import arb, ctx, fmpz

from grid_flat_transfer import mertens
from grid_strip_holdout import small_primes


M = 166_096_410
A = 3_145_728
B = 162_950_672
LX = A - 4
LY = B - A - 1
R = 512


def parameters():
    ln2 = arb(2).log()
    assert M % 2 == A % 2 == B % 2 == 0 and A >= 6
    assert (LX, LY, LX + LY) == (3_145_724, 159_804_943, 162_950_667)
    assert M > A + B + 1
    assert (M + A + B) * ln2 > 100_000_000 * arb(10).log()
    assert (M + A + B + 1) * ln2 < 100_000_001 * arb(10).log()
    assert B - A > 2 * R + 4 and M // 2 > 2 * R + 4
    assert M + B + R + 4 < 2**29
    assert 18 + 36 + 9 < 2**6
    assert (arb(A + 1) * arb(2)**(-2 * R - 70)).exp() < 1 + arb(2)**-128
    print("free x bits, free y bits, distinct label count exponent", LX, LY, LX + LY)


def bound(d):
    z_bits = d + 2 * R + 70
    assert d + 3 * R + 70 < LX and 69 * z_bits + 200 < LY
    ln2 = arb(2).log()
    upper = mertens(z_bits * ln2, 1)
    mu = (upper / 3).log()
    truncation = mu**70 / factorial(70)
    rounding = 70 * arb(2)**(69 * z_bits - LY)
    rho = 3 / upper - truncation - rounding - arb(2)**-64
    assert rho > 0
    p = 6 * (1 + arb(2)**-128) / (rho * LY * ln2)
    success = 1 - (1 - p)**14
    necessary = (arb("0.5").log() / (1 - p).log()).ceil().unique_fmpz()
    print("D, z bits, rho, p, 14-draw cap, necessary draws", d, z_bits,
          float(rho), float(p), float(success), int(necessary))
    return success


def audit():
    parameters()
    for d in (512 + 161, 3_019 + 161, 512 + 3 * 512 + 36,
              1_000_000 + 3 * 512 + 36, 2_300_000):
        bound(d)
    assert bound(2_165_958) < arb("0.5") < bound(2_165_959)


def fraction(w, a, b, c, shift):
    """Represent u+shift*v as (f+g*r)/d on au+bv=c, r=Wa*u."""
    if a == 0:
        assert b == 1
        return shift * w * c * c - 1, 0, w * c
    if b == 0:
        assert a == 1
        return w * c * c - shift, 0, w * c
    return shift * a * w * c, b - shift * a, w * a * b


def probe(w, a, b, c, shift, exponent, t):
    """Numerator and norm for (3^exponent (u+shift*v)^2)^(2t) - 1."""
    f, g, d = fraction(w, a, b, c, shift)
    left, right = 3**(2 * exponent * t), 0
    for _ in range(4 * t):
        # r^2 = W C r + W a b
        cross = right * g
        left, right = (left * f + w * a * b * cross,
                       left * g + right * f + w * c * cross)
    denom = d**(4 * t)
    left -= denom
    norm = left * left + w * c * left * right - w * a * b * right * right
    assert norm
    return left, right, denom, norm


def reduced():
    m = 28
    w = 1 << m
    rows = [2**8 + 3 + 6 * x for x in range(16)]
    cols = [2**16 + 3 + 6 * y for y in range(128)]
    cells = [(u, v) for u in rows for v in cols]
    ns = [1 + w * u * v for u, v in cells]
    assert ns == sorted(set(ns))
    primes = {n for n in ns if fmpz(n).is_prime()}
    assert primes == {n for n in ns if pow(3, (n - 1) // 2, n) == n - 1}
    assert max(ns) < w * w and all(n % 24 == 17 for n in ns)
    divisors = tuple(small_primes(256))
    screened = {n for n in ns if all(n % p for p in divisors)}
    normals = [(a, b) for a in range(3) for b in range(-2, 3)
               if (a or b > 0) and gcd(a, b) == 1]
    singular = []
    rejected = set()
    checks = line_count = 0
    for a, b in normals:
        lines = defaultdict(list)
        for u, v in cells:
            lines[a * u + b * v].append((u, v))
        line_count += len(lines)
        for c, positions in lines.items():
            if a * b:
                disc = (c << (m // 2 - 1))**2 + a * b
                assert isqrt(disc)**2 != disc
            # Two deliberately vanishing restrictions, one row and one diagonal.
            for shift in (0, 1):
                f, g, d = fraction(w, a, b, c, shift)
                f -= d * (rows[0] + shift * cols[0])
                if not f and not g:
                    singular.append((a, b, shift))
            exponent = 1 + 2 * (c % 4)
            for shift in range(1, 4):
                for t in range(1, 5):
                    left, right, denom, norm = probe(w, a, b, c, shift, exponent, t)
                    for u, v in positions:
                        n = 1 + w * u * v
                        r = w * a * u
                        base = 3**exponent * (u + shift * v)**2
                        diff = pow(base, 2 * t, n) - 1
                        common = gcd(diff, n)
                        assert gcd(denom, n) == 1
                        assert (left + right * r - denom * diff) % n == 0
                        assert norm % common == 0
                        if common != 1:
                            assert n not in primes
                            rejected.add(n)
                        checks += 1
    assert singular == [(1, 0, 0), (1, 1, 1)]
    assert checks == len(normals) * len(cells) * 12
    print("cells, primes, directions, lines, norm checks", len(cells), len(primes),
          len(normals), line_count, checks)
    print("screened through 256, all hits, extra hits, singular controls",
          len(screened), len(rejected), len(rejected & screened), singular)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 192
    start = process_time()
    audit()
    reduced()
    print("CPU seconds", round(process_time() - start, 3))
