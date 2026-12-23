"""Exact Pell norm gaps, rational spacing, and the cost of fitting a small cofactor."""

from collections import Counter
from fractions import Fraction as Q
from math import gcd, isqrt, prod
from random import Random

from binary_rank import timed
from character import jacobi
from cubic_short import BITS, TICKETS, X, draw_bank
from dyadic import N_BITS
from eta import BOUND, SUPPLY
from probe import HI, LO
from root_descent import auxiliaries
from signed_root import factors
from structure import primes_through


def short_root(value, ell, q):
    """Tonelli–Shanks with the auxiliary prime supplying the nonresidue -q."""
    odd = ell-1
    power = (odd & -odd).bit_length()-1
    odd >>= power
    anchor = pow(-q, odd, ell)
    x = pow(value, (odd+1)//2, ell)
    residual = x*x*pow(value, -1, ell) % ell
    while residual != 1:
        order = 0
        test = residual
        while test != 1 and order < power:
            test = test*test % ell
            order += 1
        assert order < power
        correction = pow(anchor, 1 << (power-order-1), ell)
        x = x*correction % ell
        anchor = correction*correction % ell
        residual = residual*anchor % ell
        power = order
    assert x*x % ell == value % ell
    return x


def preparation():
    times = Counter()
    counts = Counter()
    with timed(times, "sample"):
        bank = draw_bank(32, Random(20261216), counts)
        assert len(set(bank)) == 32 and min(bank) > BOUND
    with timed(times, "auxiliaries"):
        menu = auxiliaries()
        fixed = []
        for ell in bank:
            q = next(p for p in menu if jacobi(ell, p) == -1)
            assert jacobi(-q, ell) == -1
            fixed.append((ell, q, pow(2, N_BITS, ell)))
    with timed(times, "short orientations"):
        for k in range(1, 47, 3):
            for ell, q, step in fixed:
                minus_n = (1-k*step) % ell
                sign = jacobi(minus_n, ell)
                assert sign
                counts["positive" if sign == 1 else "negative"] += 1
                value = minus_n if sign == 1 else -q*minus_n % ell
                short_root(value, ell, q)
    for ell in primes_through(127)[1:]:
        q = next(p for p in menu if jacobi(ell, p) == -1)
        for value in {i*i % ell for i in range(1, ell)}:
            root = short_root(value, ell, q)
            assert {root, ell-root} == {x for x in range(ell) if x*x % ell == value}
            counts["tiny roots"] += 1
    print("preparation", dict(counts), "auxiliaries", Counter(row[1] for row in fixed))
    print("seconds", dict(times))


def pell_check():
    counts = Counter()
    for q in range(1, 25):
        for a in range(max(2, q), 81, q):
            d = a*a-q
            n = d//q
            h, t = 2*a*a//q-1, 2*a//q
            assert h*h-d*t*t == 1 and (a-1)**2 < d < a*a
            counts["parameters"] += 1
            for y in range(1, 2*a//q+3):
                center = isqrt(d*y*y)
                for x in range(max(0, center-2), center+4):
                    norm = x*x-d*y*y
                    if norm < 0:
                        assert -norm >= 2*a-q-1
                        counts["negative equality"] += -norm == 2*a-q-1
                    elif norm < 2*a+q+1:
                        assert isqrt(norm)**2 == norm or q*isqrt(norm//q)**2 == norm
                    counts["positive equality"] += norm == 2*a+q+1
                    for sign in (-1, 1):
                        u, v = h*x+sign*d*t*y, h*y+sign*t*x
                        assert u*u-d*v*v == norm and (u-x) % n == 0
                    counts["near points"] += 1
            # A rectangular grid checks reductions several unit jumps away.
            if a <= 24:
                for x in range(33):
                    for y in range(33):
                        if x == y == 0:
                            continue
                        norm = x*x-d*y*y
                        u, v = x, y
                        while True:
                            new_x, new_y = abs(h*u-d*t*v), abs(h*v-t*u)
                            if new_y >= v:
                                break
                            u, v = new_x, new_y
                            counts["reductions"] += 1
                        assert u*u-d*v*v == norm
                        if norm < 0:
                            assert q*d*v*v <= a*a*(-norm) and -norm >= 2*a-q-1
                        else:
                            assert q*v*v <= norm
                            assert not v or u == a*v or norm >= 2*a+q+1
                        counts["rectangle"] += 1
    print("Pell controls", dict(counts))


def spacing():
    counts = Counter()
    failures = {}
    for n in (127, 175, 511, 1023):
        for q in (1, 2, 7):
            for d in (-q*n, q*n):
                for modulus in [1 << j for j in range(11)]+[9, 25, 45]:
                    strict = {}
                    unoriented = {}
                    relaxed = {}
                    for c in range(1, 64):
                        if gcd(c, modulus) != 1:
                            continue
                        inverse = pow(c, -1, modulus)
                        center = d*c*c
                        width = isqrt(16*modulus**2*abs(d)-1)
                        if center+width < 1:
                            continue
                        lo = isqrt(max(0, center-width-1))+1
                        hi = isqrt(center+width)
                        for a in range(lo, hi+1):
                            norm = a*a-center
                            if not norm or norm % modulus or gcd(a, c) != 1:
                                continue
                            root = a*inverse % modulus
                            band = c.bit_length()
                            key = band, root
                            assert (root*root-d) % modulus == 0
                            point = a, c
                            if key in relaxed:
                                failures.setdefault("large norm", (d, modulus, relaxed[key], point))
                            relaxed[key] = point
                            counts["larger bound"] += 1
                            if 16*norm*norm >= modulus**2*abs(d):
                                continue
                            assert key not in strict
                            strict[key] = point
                            if band in unoriented:
                                failures.setdefault("no orientation", (d, modulus, unoriented[band], point))
                            unoriented[band] = point
                            counts["strict"] += 1
                    counts["grids"] += 1
    assert len(failures) == 2
    print("spacing", dict(counts), failures)


def square_parts():
    total = checks = 0
    for s in range(1, 257):
        fs = factors(s)
        total += 2**len(fs)
        assert 2**len(fs) == sum(gcd(m, s//m) == 1 for m in range(1, s+1) if s % m == 0)
        if s <= 12:
            for j in range(5):
                modulus = (s*s) << j
                for d in (1, -7, 7, 14, -15, 21, 175):
                    if gcd(s, 175) > 1 and d == 175:
                        continue
                    roots = sum((x*x-d) % modulus == 0 for x in range(modulus))
                    assert roots <= 4*2**len(fs)
                    checks += 1
    assert total <= sum(256//m for m in range(1, 257))
    print("square-part sum and root counts", total, checks)


def finite_prices():
    m = (N_BITS-1)//2
    assert N_BITS == 2*m+1 and BITS == 192
    menu = auxiliaries()
    assert len(menu) == 96 and menu[-1] < 4096
    log_x = BITS*HI
    mass = Q(3, 32)*(X*LO/4-log_x)-(1 << (BITS//2))*log_x
    assert mass > Q(16, 1000)*X
    # w(t)<0.385; rounded-down tickets only reduce any divisor's numerator.
    assert 4*10**6 < 27*385**2
    assert Q(385, 1000)*X < 25*(mass-Q(2*134*X, TICKETS))
    log_f = prod(menu).bit_length()*HI
    bias = 100*((Q(2, 3)*log_f+2+log_x)*(1 << (BITS//2))+2)/X
    failure = 32*(Q(1, 2**95)+bias+Q(2*13400, TICKETS))
    assert failure < Q(1, 2**74)
    print("auxiliary cutoff, product bits, all-draw failure", menu[-1],
          prod(menu).bit_length(), float(failure))
    assert 1+32*HI < 24
    print("cofactor exponent, Pell denominator exponent", m-194, (m-192)//2)
    for height in (192, N_BITS+32, 1 << 40):
        for choices in (1, 98, 1 << 30):
            slots = 4*(N_BITS+1)*height*32*SUPPLY*choices
            risk = slots*25*(m-2)*HI/X
            stripped = risk*(1 << 32)*24
            print("height, auxiliary choices, raw and stripped union", height, choices,
                  float(risk), float(stripped))
            if height == N_BITS+32 and choices == 98:
                assert risk < Q(1, 2**67) and stripped < Q(1, 2**30)
                assert risk*3**31 < Q(31, 10**7)
                print("all squarefree subproducts", float(risk*3**31))
            if height == N_BITS+32 and choices == 1 << 30:
                assert risk < Q(1, 2**44) and stripped < Q(1, 2**7)


if __name__ == "__main__":
    preparation()
    pell_check()
    spacing()
    square_parts()
    finite_prices()
