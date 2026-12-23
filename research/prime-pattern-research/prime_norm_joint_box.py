"""Local feasibility, exact toy coverage and Fourier tests for bounded norm pairs."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb, gcd, isqrt, prod

import numpy as np
from flint import fmpz

from prime_cache_edges import actual_points
from prime_norm_saturated import positive_six


FORMS = ((4, 3), (1, 6))
PRIMES = (5, 7, 11, 13, 17, 19)


def local_powers():
    stats = Counter()
    for p, depth in ((2, 9), (3, 5), *((p, 2) for p in PRIMES)):
        for a, b in FORMS:
            previous = {}
            for e in range(1, depth+1):
                q = p**e
                x, y = np.ogrid[:q, :q]
                values = (a*x*x+b*y*y) % q
                primitive = (x % p != 0) | (y % p != 0)
                represented = np.bincount(values[primitive], minlength=q)
                if p >= 5:
                    expected = p-(1 if pow(-a*b, (p-1)//2, p) == 1 else -1)
                    units = represented[np.arange(q) % p != 0]
                    assert np.all(units == expected*(q//p))
                    stats["unit residues"] += len(units)
                else:
                    targets = represented[np.arange(q) % gcd(q, 96) == 31 % gcd(q, 96)]
                    assert np.all(targets >= q)
                    stats["ramified targets"] += len(targets)
                for n in (31, 127, 223):
                    if n % p == 0:
                        continue
                    mask = values == n % q
                    transform = np.fft.fft2(mask)
                    assert abs(transform[0, 0]-represented[n % q]) < 1e-7
                    bound = 2 if p >= 5 else 2**18
                    assert np.all(np.abs(transform)**2 <= bound**2*q*np.gcd(np.gcd(x, y), q)+1e-5)
                    stats["frequencies"] += q*q
                    if e > 1 and p != 2:
                        assert np.allclose(transform[::p, ::p], p*previous[n], rtol=0, atol=1e-7)
                        stats["smooth lifts"] += (q//p)**2
                    if p == 2 and e >= 4:
                        h = q//2
                        good = np.fft.fft2(mask[:h, :h])
                        assert np.allclose(transform[::2, ::2], 4*good, rtol=0, atol=1e-7)
                        stats["two lifts"] += h*h
                    previous[n] = transform
                if p >= 5:
                    stats["nonunit differs"] += represented[0] != expected*(q//p)
    assert stats["nonunit differs"]
    print("local powers", dict(stats))


def mixed_boxes():
    cases = wrong = 0
    for m in (12, 24, 45, 72, 96, 120, 144, 240, 360):
        x, y = np.ogrid[:m, :m]
        for a, b in FORMS:
            for n in (31, 127, 223, 15):
                mask = (a*x*x+b*y*y-n) % m == 0
                transform = np.fft.fft2(mask)
                for start, end, width in ((-13, 1, 1), (m-3, m-7, 11), (7, -8, m),
                                          (1, -m, m+1), (m+9, -19, 2*m+3)):
                    u = np.arange(start, start+width)
                    v = np.arange(end, end+width)
                    lhs = np.bincount(u % m, minlength=m)
                    rhs = np.bincount(v % m, minlength=m)
                    total = np.fft.ifft(lhs) @ transform @ np.fft.ifft(rhs)
                    direct = np.count_nonzero((a*u[:, None]**2+b*v**2-n) % m == 0)
                    assert abs(total-direct) < 1e-7
                    wrong += mask.sum()*width**2 != direct*m*m
                    cases += 1
    assert wrong
    print("mixed boxes, constant-only errors", cases, wrong)


def strike_tests():
    primes = (7, 11, 13, 17)
    period = prod(primes)
    width = 5
    trials = common = violated_independence = 0
    for step in (1, 7):
        active = [p for p in primes if step % p]
        hist = Counter()
        clipped = Counter()
        for a in range(period):
            base = 31+96*a
            mask = 0
            for i in range(width):
                n = base+96*step*i
                if any(n % p == 0 for p in active):
                    mask |= 1 << i
            if step == 7 and base % 7 == 0:
                assert all((base+96*step*i) % 7 == 0 for i in range(width))
                common += 1
            hist[mask] += 1
            if a < 701:
                clipped[mask] += 1
        delta = prod(1-F(1, p) for p in active)
        for chosen in range(1 << width):
            j = chosen.bit_count()
            avoid = prod(1-F(j, p) for p in active)
            missed = sum(count for mask, count in hist.items() if not mask & chosen)
            hit = sum(count for mask, count in hist.items() if mask & chosen == chosen)
            assert missed == period*avoid
            assert hit <= period*(1-delta)**j
            violated_independence += hit != period*(1-delta)**j
            short = sum(count for mask, count in clipped.items() if not mask & chosen)
            for order in (2, 4):
                errors = sum(j**k*comb(len(active), k) for k in range(order+1))
                gap = sum(F(j**order, prod(group)) for group in combinations(active, order))
                assert abs(short-701*avoid) <= errors+701*gap
                trials += 1
    assert violated_independence and common == period//7
    print("strike comparisons, common starts, incorrect product equalities",
          trials, common, violated_independence)


def witness():
    modulus = 480
    for j in range(1_000_000, 1_001_000):
        n = 31+96*j
        if gcd(n, prod(PRIMES)) != 1 or fmpz(n).is_prime():
            continue
        if actual_points([n]) and positive_six(n):
            continue
        upper = isqrt(n//7)
        coords = range(upper-39, upper+1)
        pairs = []
        for a, b in FORMS:
            match = next(((x, y) for x in coords for y in coords
                          if (a*x*x+b*y*y-n) % modulus == 0), None)
            if match is None:
                break
            pairs.append(match)
        if len(pairs) == 2:
            norms = [a*x*x+b*y*y for (a, b), (x, y) in zip(FORMS, pairs)]
            assert all(97*n < 100*r < 100*n for r in norms)
            print("false near-label", n, pairs, norms,
                  "true counts", len(actual_points([n])), positive_six(n))
            return
    raise AssertionError("missing false witness")


def physical():
    q = 2**17
    assert F("2.719")*4096*F("4.31")/q < F(1, 2)
    assert 1036*q+1 < 166096820-q
    assert F(79, 80)**4095 < F(1, 2**73)
    loss = 6/F(".803")*2**33*(F(1, 2**73)+F(1, 2**100))
    assert loss < F(1, 2**36)
    assert loss+6/F(".803")*(F(1, 2**21)+F(1, 2**100)) < F(".0000036")
    bits = 214_000_007
    omega = (bits+F(48, 210)*2**25/F(".693147")+52*25)/25
    assert omega < 9_004_000
    assert 4+4*3002 < 20000*F(".693147") and 3002**2 > 9_004_001
    side = 166_096_420-2**20-32
    slack = 2*side-F(3*bits, 2)-9_004_000-20_000-36-60-24
    assert slack > 71000
    print("prime and short window risk, omega upper and margin bits",
          float(loss), float(omega), float(slack))


if __name__ == "__main__":
    physical()
    strike_tests()
    witness()
    local_powers()
    mixed_boxes()
