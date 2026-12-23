"""Large-offset correction, wheel compatibility and the tenth-power budget."""

from collections import Counter
from fractions import Fraction as F
from math import ceil, floor, gcd

from cf_sieve import prime_quotients
from quadratic_line_radius_strip_anchored import labels, marker, norm_pairs, symbol
from quadratic_line_radius_strip_cubic_proof import log_bounds
from quadratic_line_radius_strip_ternary_line import median
from structure import primes_through


def corrections():
    stats = Counter()
    example = None
    for p in primes_through(401):
        if p % 24 != 13:
            continue
        for v in range(1, p+5, 2):
            if v == p:
                continue
            base = p+3*v*v
            count = norm_pairs(base, p)
            assert count >= 1
            if 2*v < p:
                assert count == 1
                stats["below half"] += 1
                stats["new range"] += 3*v*v >= p
            elif v < p:
                assert count == 1
                stats["upper half"] += 1
            else:
                assert count == 2
                stats["multiple past prime"] += 1
                if example is None:
                    example = p, v, count
            if p <= 61:
                assert norm_pairs(p*p*base, p) == count
                stats["scaled"] += 1
            stats["total"] += 1
    print("Correction pairs", dict(stats), "first failure past half", example)


def children():
    stats = Counter()
    for p in (13, 37, 61):
        for v in range(1, p//2+1, 2):
            if v % 3 == 0 or 3*v*v < p:
                continue
            for e in ((1, 2, 3) if p == 13 else (1,)):
                total = p**(2*e)*(p+3*v*v)
                actual = set()
                expected = set()
                for u, n in labels(total):
                    if u % 3:
                        signed = min(u % 9, -u % 9)
                        if marker(n):
                            expected ^= {signed}
                            if u % p:
                                actual ^= {signed}
                        stats["positions"] += 1
                for w, n in labels(total//(p*p)):
                    if w % 3 and marker(n):
                        expected ^= {min(p*w % 9, -p*w % 9)}
                chosen = p**e*v
                correction = {min(chosen % 9, -chosen % 9)}
                assert actual == expected ^ correction
                if e == 3:
                    assert actual == correction
                stats["child sets"] += 1
                stats["changed by raw sums"] += actual != correction
    print("Direct child checks", dict(stats))


def local():
    trials = singular = 0
    for q in primes_through(251)[2:]:
        if q == 7:
            continue
        present = []
        for p in range(1, q):
            scale = pow(p, 10, q)
            trials += 1
            singular += (scale*p-1) % q == 0
            for v in range(q):
                total = scale*(p+3*v*v)
                if symbol(3*total, q) == -1 and symbol(3*(total-1), q) == 1:
                    present.append(p)
                    break
        if q == 5:
            assert present == [1, 3, 4]
        else:
            assert len(present) == q-1
    print("Local unit classes, singular inputs", trials, singular)


def seven():
    # Verify the exceptional screen and its Hensel choices independently.
    lifts = periods = kept = roots = 0
    for p in range(1, 7*49, 7):
        for root in (3, 4):
            v, modulus = root, 7
            for _ in range(5):
                digit = (-(p+3*v*v)//modulus)*pow(6*v, -1, 7) % 7
                v += digit*modulus
                modulus *= 7
                assert (p+3*v*v) % modulus == 0
            good = [v+h*modulus for h in range(7)
                    if (p+3*(v+h*modulus)**2) % (7*modulus)]
            assert len(good) == 6
            lifts += len(good)
            total = p**10*(p+3*good[0]**2)
            assert total % 7**6 == 0 and total % 7**7
            root_set = set()
            for u in range(1, 2*49+1, 2):
                n = total-3*u*u
                assert (n % 7 != 0) == (gcd(u, 7) == 1)
                kept += n % 7 != 0
                if n % 49 == 2:
                    root_set.add(u % 49)
                periods += 1
            assert root_set == {9, 40}
            roots += len(root_set)
    print("Exact lifts, positions, kept, desired residues", lifts, periods, kept, roots)


def budget():
    small, large = 28_000_000, 28_000_001
    assert 11*large-332_192_810 == -24_192_799
    width = 166_096_405-5*large-6
    assert 166_096_406-5*small < small-1
    assert 3*51**2 > 7500 and 3*54**2 < 8800
    assert 8*7**6 < 2**20
    _, hi3 = log_bounds(F(3))
    lo2, hi2 = log_bounds(F(2))
    lift = 880_000
    lift_bits = 1+int(lift*hi3/lo2)
    modulus = 24_678_263+20+lift_bits
    assert width-modulus-1 > 23_000
    assert F(13, 16)**512 * 2**21 < F(1, 2**130)
    assert 12_349_271+9+2*26+4-small//2 < -1_600_000
    correction = 1/(2*(23*lo2)**2)
    low = F("1.781")*23*(1-correction)*(1-F(1, 2**120))/large
    high = F("1.782")*23*(1+correction)*(1+F(1, 2**120))/small
    assert 23*hi2 < 16
    tests = median(high), median(low)
    seconds = F((small-100)**2, 4*320_000_000_000)
    print("Width floor, lift bits, modulus cap, spare bits",
          width, lift_bits, modulus, width-modulus-1)
    print("Auxiliary half odds, seconds per test, streaming years",
          tests, float(seconds), float(seconds*tests[0]/31_557_600))


def lift_limits():
    counts, sums = prime_quotients(24)
    deficit = sum(counts[2**j]-counts[2**(j-1)]
                  - F(sums[2**j]-sums[2**(j-1)], 2**j)
                  for j in range(3, 25))
    lo2, hi2 = log_bounds(F(2))
    _, hi3 = log_bounds(F(3))
    lower = floor(24_678_263-2*deficit)
    upper = ceil(24_678_263-deficit/hi2)
    assert (lower, upper) == (24_135_344, 24_286_631)
    print("Wheel bounds", lower, upper)
    for e in range(1, 6):
        bits = ceil(F(166_096_407, e+1))
        width = 166_096_405-e*(bits+1)-6
        lift = floor((width-upper-20-1-1024)*lo2/hi3)
        assert bits//2 > 12_349_280+1_400_000
        assert (2*e+1)*(bits+1)-332_192_810 < -24_000_000
        assert lift*hi3 < (width-upper-20-1024)*lo2
        print("Power, log prime floor, log interval floor, lift", 2*e, bits, width, lift)
    assert 14*lower > 332_192_811
    assert 4*(69_863_443-1) > 209_590_328


if __name__ == "__main__":
    corrections()
    children()
    local()
    seven()
    budget()
    lift_limits()
