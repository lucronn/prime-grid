"""Shared projective root covers for the octic CM and mod-16 conditions."""

from math import gcd, isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz, fmpz_mod_poly_ctx, nmod_poly

from proth_cm58genus import Y_BITS
from proth_eta_strassen import interval
from proth_shared import root_product


def support(modulus, value):
    """Take each primary component meeting value to its full multiplicity."""
    return gcd(modulus, pow(value, modulus.bit_length(), modulus))


def quadratics(ring, values):
    if len(values) == 1:
        b4 = values[0]
        return ring([-4*b4*b4, -396*b4, 1])
    cut = len(values)//2
    return quadratics(ring, values[:cut])*quadratics(ring, values[cut:])


def evaluate(poly, points, modulus):
    product = 1
    for value in poly.multipoint_evaluate(points):
        product = product*int(value) % modulus
    return support(modulus, product)


def grid(modulus, height):
    """Classify the prime support, assuming height < p <= height²."""
    ring = fmpz_mod_poly_ctx(modulus)
    squares = [a*a for a in range(1, height+1)]
    fourths = [a*a for a in squares]
    eighths = [a*a for a in fourths]
    z = evaluate(root_product(ring, [2*b for b in squares]), squares, modulus)
    octic = evaluate(quadratics(ring, fourths), fourths, modulus)
    cyclo = evaluate(root_product(ring, [-b for b in eighths]), eighths, modulus)
    return modulus//gcd(z, octic), modulus//cyclo


def cover(labels):
    """Return two products of rejected prime powers, shared across labels."""
    upper = isqrt(max(labels))
    total = prod(labels)
    remaining = support(total, interval(0, upper, total)[0])
    cm_bad = cyclo_bad = 1
    rows = []
    while remaining > 1:
        height = isqrt(upper-1)+1
        assert 2 <= height < upper
        small = support(remaining, interval(0, height, remaining)[0])
        band = remaining//small
        if band > 1:
            cm, cyclo = grid(band, height)
            cm_bad *= cm
            cyclo_bad *= cyclo
            rows.append((height, upper, band.bit_length()))
        remaining, upper = small, height
    print("Shared modulus bits, nonempty bands", total.bit_length(), rows)
    return [(gcd(n, cm_bad) == 1, gcd(n, cyclo_bad) == 1) for n in labels]


def direct(p):
    t = nmod_poly([0, 1], p)
    octic = t**8-396*t**4-4
    cyclo = t**8+1
    cm = fmpz(2).jacobi(p) == 1 and (pow(t, p, octic)-t).gcd(octic).degree() > 0
    return cm, (pow(t, p, cyclo)-t).gcd(cyclo).degree() > 0


def controls():
    labels = [1+58*(s << u)**2 for u in range(3, 6)
              for s in range(1, 256, 2) if s % 3]
    start = process_time()
    tests = cover(labels)
    split = process_time()
    truths = [pow(3, (n-1)//2, n) == n-1 for n in labels]
    end = process_time()
    repeated = 0
    seen = {}
    for n, pair, prime in zip(labels, tests, truths, strict=True):
        factors = fmpz(n).factor()
        repeated += any(e > 1 for _, e in factors)
        for p, _ in factors:
            if p not in seen:
                seen[p] = direct(int(p))
        assert pair == tuple(all(seen[p][j] for p, _ in factors) for j in range(2))
        assert prime == bool(fmpz(n).is_prime())
        assert not prime or all(pair)
    print("Labels, distinct primes, repeated cases, primes, CM and mod-16",
          len(labels), len(seen), repeated, sum(truths),
          sum(cm for cm, _ in tests), sum(c for _, c in tests))
    print("CPU cover and base three", split-start, end-split)


def ranges():
    """Measure the least interval and projective heights on small split primes."""
    limit = 1 << 14
    for index, mode in enumerate(("CM octic", "mod-16")):
        heights = []
        for p in range(3, limit, 2):
            if not fmpz(p).is_prime() or fmpz(-58).jacobi(p) != 1:
                continue
            if not direct(p)[index]:
                continue
            if mode == "CM octic":
                roots = [x for x in range(1, p//2+1) if (x**8-396*x**4-4) % p == 0]
            else:
                roots = [x for x in range(1, p//2+1) if (x**8+1) % p == 0]
            assert len(roots) == 4
            height = min(max(b, min(b*x % p, -b*x % p))
                         for b in range(1, isqrt(p)+1) for x in roots)
            assert height <= isqrt(p)
            heights.append((p, roots[0], height))
        print(mode, "count and worst interval, projective", len(heights),
              max(heights, key=lambda row: row[1]), max(heights, key=lambda row: row[2]))


def bounds():
    log2 = arb(2).log()
    bits = 8*Y_BITS+9
    assert bits*log2 < 2**30
    assert 370000*log2/16 - 16000 - 5 > 24
    assert (1-arb(224)/(840*Y_BITS*log2))/16 > arb(1)/17
    print("Strict log2 sample bounds", Y_BITS-370000-27, Y_BITS-35)
    for j in (100, 200, 9_322_244):
        b = j+31
        a = b*log2
        tail = arb(2*bits)/((1 << 31)*b)
        error = arb(112)/840*(1/a+3/(2*a*a))
        z = arb(b)/Y_BITS*(error+tail).exp()
        cap = 1-(1-z)**12 + arb(1056)*arb(2)**(-b)
        assert cap < arb(1)/2
        print("Samples log2, cutoff exponent, conditional 12-attempt cap", j, b, cap.str(14))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 144
    start = process_time()
    controls()
    ranges()
    bounds()
    print("Internal CPU", process_time()-start)
