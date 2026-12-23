"""Unweighted square-content parity by a real quadratic norm and dyadic sections."""

from collections import Counter
from itertools import product
from math import comb, gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz

from quadratic_line_cubes import first_term
from quadratic_line_start import K_BITS
from quadratic_real_companion import conj, mul
from quadratic_section import affine_box, solve_h


def section(rhs, y0, step, modulus):
    """Solve x² = rhs+2y² mod 2M, x=1 mod 4, at y=y0+step*j."""
    target = rhs+2*y0*y0-1
    assert target % 8 == 0
    x0 = 1+4*solve_h(0, 2, target//8, modulus//4)
    slope = 2*y0*step*pow(x0, -1, modulus) % modulus
    return x0, slope


def sections(n, stats):
    """Recover (scale, |x|, y) without requiring a content or divisibility oracle."""
    assert n % 8 in (1, 7)
    cutoff = int(fmpz(n*n).root(7))
    x_max, y_max = isqrt(2*n), isqrt(n//2)
    first_y = 2 if n % 8 == 1 else 1
    for scale in range(1, cutoff+1, 2):
        top, last_y = x_max//scale, y_max//scale
        r = max(1, (2*last_y.bit_length()+2)//3)
        step, modulus = 2 << r, 2 << (2*r)
        rhs = n*pow(scale**2, -1, 2*modulus) % (2*modulus)
        stats["scales"] += 1
        for y0 in range(first_y, min(last_y, step)+1, 2):
            stats["prefixes"] += 1
            x0, slope = section(rhs, y0, step, modulus)
            size = 1+(last_y-y0)//step
            empty = True
            for j, x in affine_box(x0, slope, modulus, -top, top, size, stats):
                empty = False
                y = y0+step*j
                stats["box hits"] += 1
                if abs(x) > 2*y and scale**2*(x*x-2*y*y) == n:
                    stats["small-scale solutions"] += 1
                    yield scale, abs(x), y
            stats["empty prefixes"] += empty
    for y in range(first_y, y_max//(cutoff+1)+1, 2):
        for x in range(2*y+1, x_max//(cutoff+1)+1, 2):
            stats["large-scale probes"] += 1
            value = x*x-2*y*y
            scale = isqrt(n//value)
            if scale > cutoff and scale**2*value == n:
                stats["large-scale solutions"] += 1
                yield scale, x, y


def literal(n, stats):
    limit = isqrt(n//2)
    start = 2 if n % 8 == 1 else 1
    for scale in range(1, limit//start+1, 2):
        square = scale*scale
        base = n//square
        for y in range(start, limit//scale+1, 2):
            stats["literal probes"] += 1
            x = isqrt(base+2*y*y)
            if x > 2*y and square*(x*x-2*y*y) == n:
                yield scale, x, y


def rotations(factors, stats, square=False):
    """Local columns are the exponents on I, conjugate I, J, conjugate J."""
    def rotate(row):
        return tuple((c, d, b, a) for a, b, c, d in row)

    def reflect(row):
        return tuple((b, a, c, d) for a, b, c, d in row)

    choices = []
    for _, e in factors:
        choices.append([(a, b, c, e-a-b-c) for a in range(e+1)
                        for b in range(e-a+1) for c in range(e-a-b+1)])
    rows = set(product(*choices))
    assert len(rows) == prod(comb(e+3, 3) for _, e in factors)
    fixed = short = total = 0
    while rows:
        row = next(iter(rows))
        orbit = {row}
        for _ in range(3):
            row = rotate(row)
            orbit.add(row)
        assert orbit <= rows
        rows -= orbit
        total += 1
        short += len(orbit) < 4
        if reflect(row) in orbit:
            fixed += 1
            if not square:
                assert all(a == b for a, b, _, _ in row) or all(c == d for _, _, c, d in row)
    assert bool(short) == square
    if not square:
        assert (total-fixed) % 2 == 0
        stats["rotation orbits"] += total
        stats["reflection fixed"] += fixed
    return fixed, short


def root_checks():
    cases = wrong = 0
    for r in range(1, 5):
        step, modulus = 2 << r, 2 << (2*r)
        for parity in (0, 1):
            for rhs in range(1-2*parity, 2*modulus-2*parity, 8):
                roots = {x*x % (2*modulus): x for x in range(1, modulus, 4)}
                assert len(roots) == modulus//4
                for y0 in range(parity, step, 2):
                    x0, slope = section(rhs, y0, step, modulus)
                    for j in range(1 << r):
                        y = y0+step*j
                        actual = roots[(rhs+2*y*y) % (2*modulus)]
                        assert (x0+slope*j) % modulus == actual
                        wrong += x0 != actual
                        cases += 1
    assert wrong
    print("Dyadic checks, constant-lift errors", cases, wrong)


def check(n, factors, stats):
    before = process_time()
    found = sorted(sections(n, stats))
    stats["section CPU"] += process_time()-before
    before = process_time()
    expected = sorted(literal(n, stats))
    stats["literal CPU"] += process_time()-before
    assert found == expected
    fixed, _ = rotations(factors, stats)
    assert fixed == len(found)
    tau4 = prod(comb(e+3, 3) for _, e in factors)
    assert tau4 % 4 == 0
    target = tau4//4 % 2
    assert fixed % 2 == target
    contents = [gcd(x, y) for scale, x, y in found if scale == 1]
    good = sum(isqrt(g)**2 == g for g in contents)
    pairs = 0
    for divisor in range(1, isqrt(n)+1):
        if n % divisor == 0:
            g = gcd(divisor, n//divisor)
            pairs += isqrt(g)**2 == g
    assert good == pairs and good % 2 == target
    stats["labels"] += 1
    stats["imprimitive coordinates"] += sum(g > 1 for g in contents)
    stats["unfiltered failures"] += len(contents) % 2 != target
    stats["primitive failures"] += contents.count(1) % 2 != target
    stats["false marks"] += target and sum(e for _, e in factors) > 1
    return fixed, target


def synthetic():
    stats = Counter()
    for n in range(3, 4097, 2):
        if isqrt(n)**2 == n:
            continue
        factors = [(int(p), int(e)) for p, e in fmpz(n).factor()]
        if all(p % 8 in (1, 7) for p, _ in factors):
            check(n, factors, stats)
    # 17 times 7 squared is already in the full small range.
    assert check(17*7**4, [(17, 1), (7, 4)], stats)[1] == 1
    _, short = rotations([(7, 2), (17, 2)], stats, square=True)
    assert all(stats[key] for key in ("primitive failures", "unfiltered failures",
                                      "small-scale solutions", "large-scale solutions"))
    print("Small split integers and fourth-power control", dict(stats))
    print("Short orbits at the square of 7 times 17", short)


def lines():
    for k, z in product((4, 5, 6), (1, 2)):
        a = 2*4**k-1
        t0 = first_term(z) if k % 3 == 0 else max(
            t for t in range(1, 18, 2) if (a*a-2*(z*t)**2) % 9 == 2)
        count = 1+((4**k//2-1)//z-t0)//18
        yield a, z, t0, 1 << (count.bit_length()-1)
    yield 511, 1, 1, 8


def line_checks():
    stats = Counter()
    for a, z, t0, period in lines():
        values = []
        for i in range(period):
            d = z*(t0+18*i)
            n = a*a-2*d*d
            factors = [(int(p), int(e)) for p, e in fmpz(n).factor()]
            assert n % 9 == 2 and all(p % 8 in (1, 7) for p, _ in factors)
            values.append(check(n, factors, stats))
            stats["imprimitive inputs"] += gcd(a, d) > 1
        for start, stride in ((0, 1), (period-1, 3), (period//2, 5)):
            for length in (1, period//2, period):
                hits = [values[(start+stride*i) % period] for i in range(length)]
                assert sum(x for x, _ in hits) % 2 == sum(y for _, y in hits) % 2
                stats["wrapped checks"] += 1
    assert stats["imprimitive inputs"] and stats["large-scale solutions"]
    print("Seven small lines", dict(stats))


def size_bound():
    bits = 4*K_BITS+1
    h = 2*bits//7
    c = (bits-1)//2-h
    r = 2*c//3
    # All odd scales in [2^(h-1), 2^h) have at least 2^c as y bound.
    assert 7*h <= 2*bits and r+1 <= c
    assert 8*320*10**9*365*86400 < 2**67
    print("Scale, height, prefix and one-bit stream-years exponents", h, c, h-2+r, h-2+r-67)


def residue_collision():
    def prime_norm(points):
        for x, y in points:
            p = x*x-2*y*y
            if p > 2**25 and all(p % d for d in range(2, isqrt(p)+1)):
                return (x, y), p
        raise AssertionError("No prime norm in the prescribed range")

    alpha, p = prime_norm((144*s+127, 1568) for s in range(45, 61))
    pi, q = prime_norm((144*j+1, 144) for j in range(64, 256))
    assert p != q and p % 9 == 2 and q % 144 == 1
    partners = [mul(alpha, u) for u in (mul(pi, pi), (q, 0), mul(conj(pi), conj(pi)))]
    assert len(set(partners)) == 3
    for x, y in partners:
        assert x > 2*y > 0 and x*x-2*y*y == p*q*q
        assert (x % 144, y % 144) == (alpha[0] % 144, alpha[1] % 144)
    assert [gcd(x, y) for x, y in partners] == [1, q, 1]
    print("Congruent input, extra prime element, norms and three representatives",
          alpha, pi, p, q, partners)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    residue_collision()
    root_checks()
    synthetic()
    line_checks()
    size_bound()
    print("CPU excluding imports", process_time()-start)
