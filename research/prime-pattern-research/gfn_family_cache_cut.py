"""Discrete count of cache collisions and charged point-to-point messages."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, isqrt, prod

from gfn_discovery_ordinary import plan as second
from gfn_discovery_parity_check import N
from gfn_discovery_parity_kernel import plan as first


OUTPUT = F(1001, 1000)
PAIR = F(401, 100)
SMALL = 1 << 40
QMIN = 810_000_000
QMAX = 1_104_000_000


def lower_log(x):
    """Round log2(x) down to 1/256, with integer comparisons only."""
    num, den = x.numerator**256, x.denominator**256
    b = (num//den).bit_length()-1
    assert (den << b) <= num < (den << (b+1))
    return F(b, 256)


def strip():
    """Bound the V and W lattice counts jointly, for both supported input widths."""
    assert N == 2**21
    upper = 2**159
    assert 2*QMAX**2 < 2**62 and 2**158 > 2**96 * QMAX**2
    assert 1+F(8, 65536)+F(2*10_800_829, 2**158) < OUTPUT
    # At most 2^(8N) possible subgroup indices. Each prime dividing
    # C^N+1 has a unit of order 2N, so exceeds 2^22.
    assert (159*N+1) < 22*8*N
    root = isqrt(N)+1
    for width in (1, 2):
        # Box length width*C. Write B=C/Q. Here r is the N-th root
        # of the image index, and r <= sqrt(N) * width*B/2.
        b = 2**96
        small = (width+F(1, b))*(2*OUTPUT+F(N*SMALL, b))
        large = (2*width*OUTPUT/SMALL + (width+2*OUTPUT)*N/b
                 + F(N*N*root*width, 2*b))
        assert large < F(1, 2**36)
        assert small + 256*large < PAIR*width/2
        # For k>=3, use one inequality for all indices. Normalize by
        # C^N after allowing width^N aliases per residue.
        exponents = []
        for k in (3, 4, 5):
            q = QMIN**k
            base = (2*width*OUTPUT*upper/q**2 + (width+2*OUTPUT)*N/q
                    + F(N*N*root*width, 2*q))
            rate = lower_log(1/(256*base))
            assert rate > 7
            exponents.append(float(rate))
        print("Width, small cost, scaled large cost, collision exponents",
              width, float(small), float(256*large), exponents)
    # Require a simultaneous short-transcript error probability below
    # 2^-55. Cauchy gives success squared <= 2^(b+1)*(4.01/Q)^N.
    assert 55*2**55 < 2**64
    # Per-edge messages cross exactly nine directed two-owner cuts.
    # Each scalar field enters ten pair products. Round the joint
    # lower log only once to obtain a uniform traffic guarantee.
    st = 5450 * 2**316
    rate = (lower_log(F(st**10, 1)/PAIR**55)-F(55*129, N))/9
    print("Grid bits per digit, MiB, 32-bit words", float(rate),
          float(rate/4), float(rate/32))
    assert rate > 352
    for p in (first(), second()):
        qs = [q for q, *_ in p.fields]
        pairs = [F(x*y, 1)/PAIR for x, y in combinations(qs, 2)]
        assert prod(pairs) == (p.s*p.t)**10/PAIR**55
        lower = (lower_log(prod(pairs))-F(55*129, N))/9
        assert lower >= rate
        print("d, weakest pair, largest pair, MiB", p.d, float(lower_log(min(pairs))),
              float(lower_log(max(pairs))), float(lower/4))


def residue(v, c, modulus):
    return sum(x*c**i for i, x in enumerate(v)) % modulus


def tiny():
    """Group all finite shifts by index and independently count congruent pairs."""
    checks = Counter()
    for n, c, d, q in ((2, 4, 2, 3), (2, 8, 2, 3), (4, 4, 2, 3), (2, 12, 4, 7), (2, 8, 2, 2)):
        p = c**n+1
        assert gcd(p, 12*d*q) == 1
        full = list(product(range(-c, c), repeat=n))
        vcap = (2*c-1)//(2*q)
        wcap = 2*c//q
        deltas = list(product(range(-vcap, vcap+1), repeat=n))
        shifts = Counter(residue(w, c, p) for w in
                         product(range(-wcap, wcap+1), repeat=n))
        # The raw input supplies at most 2^n representatives. Enumerate
        # residue classes directly before imposing the endpoint restriction.
        assert len(Counter(residue(x, c, p) for x in full)) == p
        for v in deltas:
            if not any(v):
                continue
            u = residue(v, c, p)
            image = {u*y % p for y in range(p)}
            index = p//len(image)
            assert index == gcd(u, p)
            checks["proper subgroups"] += index > 1
            exact = index*sum(shifts[t] for t in image)
            # Compare a direct run over possible old classes and both multipliers.
            for a in (1, 3):
                count = sum(shifts[4*a*d*u*(y+q*u) % p] for y in range(p))
                assert count == exact
                checks["exact counts"] += 1
            checks["missed kernel"] += exact != sum(shifts[t] for t in image)
            wrapped = (-v[-1],) + v[:-1]
            assert residue(wrapped, c, p) == u*c % p
            checks["signed wraps"] += residue(v[-1:]+v[:-1], c, p) != u*c % p
    assert min(checks.values()) > 0
    print(dict(checks))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions")
    strip()
    tiny()
