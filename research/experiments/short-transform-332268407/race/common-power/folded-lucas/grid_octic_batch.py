"""Bound explicit CRT sharing in the octic grid and check pair gcds by elimination."""

from collections import Counter
from itertools import combinations, product
from math import comb, gcd
from time import process_time

from flint import ctx, fmpz_poly

from grid_octic import COUNT, FIRST, LAST, LIMIT, R, STEP, offsets, roots, screen, value
from grid_strip_holdout import small_primes

BITS = 332_192_809
PAIR_BITS = 1_650
COMMON = 3*R+2
MEDIAN = 6_462_746
ANNUAL = 8*320_000_000_000*36525*864
CONTENT = 2**30*7**12
SPAN = COUNT-1
EIGHT_BITS = 45


def off_diagonal():
    """Interpolate Res(Q(X), Q(tX)) / (28 (1-t)^8) using integer differences."""
    x = fmpz_poly([0, 1])
    q = fmpz_poly(list(reversed(list(value(x)))))
    assert q.discriminant() == 81*CONTENT
    column = []
    for t in range(2, 59):
        term, rem = divmod(int(q.resultant(q(t*x))), 28*(t-1)**8)
        assert rem == 0
        column.append(term)
    result = fmpz_poly([0])
    basis = fmpz_poly([1])
    factorial = 1
    for index in range(57):
        term, rem = divmod(column[0], factorial)
        assert rem == 0
        result += basis*term
        basis *= x-(2+index)
        factorial *= index+1
        column = [b-a for a, b in zip(column, column[1:])]
    assert result.degree() == 56 and result(1) == q.discriminant()
    assert [(p.degree(), e) for p, e in result.factor()[1]] == [(8, 1)]*7
    assert result(1+STEP*x).content() == CONTENT

    # Bernstein coefficients of (1-t) R(t,1), multiplied by the binomials.
    poly = (1-x)*result
    for j in range(58):
        weight = sum(int(poly[i])*comb(57-i, j-i) for i in range(j+1))
        assert (weight > 0 if j < 57 else weight == 0)
        assert 57*weight <= comb(57, j)*result(1)
    assert 81*LAST**57 < STEP*57*2**PAIR_BITS
    print("Resultant degree, shifted content, pair cap in bits", result.degree(), CONTENT, PAIR_BITS)
    return [int(a) for a in reversed(list(result))]


def short_gcd(coeff, v, w, exponent):
    """Evaluate the positive homogeneous eliminant before reducing 2^exponent."""
    delta, rem = divmod(w-v, STEP)
    assert delta > 0 and rem == 0
    homogeneous = coeff[0]
    power = 1
    for c in coeff[1:]:
        power *= w
        homogeneous = homogeneous*v+c*power
    quotient, rem = divmod(homogeneous, CONTENT)
    h = delta*quotient
    assert rem == 0 and 0 < h < 2**PAIR_BITS
    d = pow(2, exponent, h)
    return gcd(h, value(d*v % h), value(d*w % h))


def scaled(coeff):
    pairs = shared = 0
    for exponent in (27, 42, 63):
        direct = {v: value(v << exponent) for v in range(11, 900, STEP)}
        for v, w in combinations(direct, 2):
            g = short_gcd(coeff, v, w, exponent)
            assert g == gcd(direct[v], direct[w])
            pairs += 1
            shared += int(g > 1)
    assert (pairs, shared) == (6048, 119)
    print("Scaled pairs, nontrivial gcds", pairs, shared)


def signs(sums):
    a, b, c, d = sums
    return a+b+c+d, a-b+c-d, a+b-c-d, a-b-c+d


def eight_bound():
    high = 0
    for sums in product((2*FIRST, 2*LAST), repeat=4):
        total, delta, theta, both = signs(sums)
        height = 81*total**2+108*delta**2+648*theta**2+24*both**2
        high = max(high, height)
    assert high**2 < 12**2*2**(3*EIGHT_BITS)
    print("Maximum squared-height numerator, eight-root cap in bits", high, EIGHT_BITS)


def check_eight(p, labels, modulus):
    """Identify conjugate pairs from their ratios, then check the three zeros."""
    d = pow(2, R, modulus)
    sums = {}
    theta = delta = None
    for v in labels:
        t = v*d % modulus
        assert value(t) % modulus == 0
        r = (1-2*t*t)*pow(t*(2-t), -1, modulus) % modulus
        s = -(r*r+2)*pow(r, -1, modulus) % modulus
        z = (2*r*pow(s, -1, modulus)+1) % modulus
        assert (s*s-2) % modulus == (z*z+3) % modulus == 0
        if theta is None:
            theta, delta = s, z
        e = 1 if s == theta else -1
        f = 1 if z == delta else -1
        assert (s-e*theta) % modulus == (z-f*delta) % modulus == 0
        sums[e, f] = sums.get((e, f), 0)+v
    h = signs([sums[e, f] for e, f in product((1, -1), repeat=2)])
    total, nu, eps, both = h
    hits = 0
    for e, f in product((1, -1), repeat=2):
        x = 9*total-6*f*delta*nu+18*e*theta*eps+2*e*f*delta*theta*both
        hits += int(x % modulus == 0)
    assert hits == 3 and total % p != 0


def real_pairs(coeff, sieving, p):
    flags = screen(sieving)
    bands = [[FIRST+STEP*j for j in range(i, COUNT, p) if flags[j]] for i in offsets(p)]
    assert all(bands)
    labels = sorted(v for band in bands for v in band)
    print("Next eligible prime, band counts, total", p, list(map(len, bands)), len(labels))
    check_eight(p, [band[0] for band in bands], p)
    # Lift eight roots to obtain an independent test at p^2 outside the label interval.
    derivative = value(fmpz_poly([0, 1])).derivative()
    lifted = []
    for t in roots(p):
        k = -(value(t)//p)*pow(int(derivative(t)), -1, p) % p
        lifted.append((t+k*p)*pow(2, -R, p*p) % (p*p))
    check_eight(p, lifted, p*p)
    counts = Counter(short_gcd(coeff, v, w, R) for v, w in combinations(labels, 2))
    assert len(labels) == 65 and counts == {p: comb(65, 2)}
    print("Production gcd frequencies", counts)
    return int(flags.sum())


def pair_width(n):
    return n*BITS-PAIR_BITS*comb(n, 2)


def capacity(limit):
    # A group containing more labels would contain the first impossible subset.
    n = 1
    while pair_width(n) <= limit:
        n += 1
    return n-1


def report(name, width):
    print(name, "bits", width, "max writes/year", ANNUAL//width,
          "years for full and common squares",
          *(round(width*b/ANNUAL, 4) for b in (BITS-1, COMMON)))


def costs(tax, survivors):
    assert BITS < 8*(R+27)+4 and FIRST > 2**27 and LAST < 2**29
    assert LIMIT**2 > SPAN and STEP == 14 and R % 3 == 0
    print("Repeated-class correction", tax)
    for n in (MEDIAN, survivors):
        print("Candidates", n)
        report("Product", n*BITS)
        report("At most eight classes", n*BITS//8-tax)
        report("Eight-root norm", (n*BITS-8*tax-2**(1+EIGHT_BITS))//7)
        for gb in (16, 80):
            cap = capacity(gb*8*10**9)
            report(f"{gb} GB, at most {cap} labels", n*(BITS-PAIR_BITS*(cap-1)//2))
    for b in (BITS-1, COMMON):
        print("Squares, one-year upper limit on candidates", b, capacity(ANNUAL//b))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    start = process_time()
    ctx.threads = 1
    coeff = off_diagonal()
    scaled(coeff)
    eight_bound()
    sieving = []
    first_extra = None
    tax = 0
    for p in small_primes(SPAN):
        if p <= 7 or p % 48 not in (1, 7):
            continue
        if p <= LIMIT:
            sieving.append(p)
        else:
            if first_extra is None:
                first_extra = p
            tax += (SPAN//p)*p.bit_length()
    assert first_extra == 1_048_609 and tax == 15_420_914
    survivors = real_pairs(coeff, sieving, first_extra)
    costs(tax, survivors)
    print("CPU seconds", round(process_time()-start, 3))


if __name__ == "__main__":
    main()
