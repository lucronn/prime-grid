"""Parity on anchored triangular queries, including known composite slices."""

from collections import Counter
from itertools import product
from math import gcd, isqrt, prod

from flint import fmpz

from quadratic_line_radius_strip_ternary_line import pairs, trial
from structure import primes_through


def symbol(a, p):
    x = pow(a, (p-1)//2, p)
    return -1 if x == p-1 else x


def square(n):
    return n >= 0 and isqrt(n)**2 == n


def marker(n):
    return int(fmpz(n).divisor_sigma(0))//2 % 2


def labels(total):
    for u in range(1, isqrt((total-1)//3)+1, 2):
        yield u, total-3*u*u


def norm_pairs(total, p, avoid=1):
    count = 0
    for v, n in labels(total):
        if gcd(v, avoid) == 1 and n % p == 0 and square(n//p):
            count += 1
    return count


def anchored():
    stats = Counter()
    for primes in ((5,), (7,), (13,), (37,), (7, 13), (7, 13, 19),
                   (5, 7, 13), (7, 13, 37)):
        wheel = prod(primes)
        protected = all(any(symbol(-3*p, q) == -1 for q in primes)
                        for p in primes if p % 24 == 13)
        for powers in product((1, 2), repeat=len(primes)):
            base = prod(p**e for p, e in zip(primes, powers))
            extra = (-base) % 3
            accepted = 0
            while accepted < 2:
                total = 8*base*extra
                extra += 3
                if gcd(total//(8*base), wheel) != 1:
                    continue
                accepted += 1
                assert total % 24 == 16
                direct = 0
                for u, n in labels(total):
                    if gcd(u, wheel) == 1:
                        direct ^= marker(n)
                        stats["kept"] += 1
                prediction = 0
                for p in primes:
                    if p % 24 == 13:
                        prediction ^= norm_pairs(total, p, wheel//p) % 2
                assert direct == prediction
                if protected:
                    assert not direct
                stats["protected"] += protected
                stats["queries"] += 1
                stats["odd"] += direct
                stats["mixed"] += min(powers) != max(powers)
    print("Anchor comparisons", dict(stats))


def covers():
    small = primes_through(601)[2:]
    for name, checks in (("compatible", [q for q in small if q % 3 == 1]),
                         ("split", [q for q in small if symbol(3, q) == 1])):
        inert = [[symbol(-3*x, q) == -1 for x in range(q)] for q in checks]
        latest = count = 0
        for p in range(13, 2**24+1, 24):
            count += 1
            for q, table in zip(checks, inert):
                if table[p % q]:
                    latest = max(latest, q)
                    break
            else:
                raise AssertionError((name, p))
        print("Inert cover", name, count, "last needed", latest)


def local():
    lifted = choices = 0
    for q in primes_through(251)[2:]:
        c = 2 if q == 7 else 1
        if q == 13:
            options = [0]
        else:
            options = [(c+3*u*u) % q for u in range(1, q)
                       if symbol(3*(c+3*u*u), q) == -1]
            assert len(options) >= (q-3)//2
        assert options
        choices += len(options)
        if q <= 31:
            for j in range(q):
                total = options[0]+j*q
                roots = [u for u in range(q*q) if (3*u*u-total+c) % (q*q) == 0]
                assert len(roots) == 2 and roots[0] % q
                lifted += 1
    for a in range(1, 7):
        power = 3**a
        for h in range(0, power, 3):
            assert sum((u*u-1-h) % power == 0 for u in range(power)) == 2
            lifted += 1
    r = next(p for p in range(2**24+1, 2**24+1000, 2)
             if trial(p) and symbol(-39, p) == -1)
    assert r < 2**25 and 3+24_678_267+2*26-25_000_000 < -320_000
    assert 166_096_401-160_087_465-1+1_077_870 > 7_086_800
    print("Local choices, lifted equations, inert prime", choices, lifted, r)


def eligible(b):
    return b % 6 == 5 and symbol(b, 13) == -1


def transfer():
    stats = Counter()
    for b in range(5, 4097, 6):
        if not eligible(b):
            continue
        total = 104*b
        expected = pairs(b) % 2
        representations = sum(square(8*b-39*w*w)
                              for w in range(1, isqrt(8*b//39)+1, 2))
        assert representations % 2 == expected
        wheel = all(symbol(3*total, p) == -1 for p in (5, 7, 11))
        parity = removed = upper = 0
        for u, n in labels(total):
            bit = marker(n)
            if wheel:
                assert (gcd(n, 5*7*11*13) == 1) == (u % 13 != 0)
            if u % 13:
                parity ^= bit
                if 2*n > total:
                    upper ^= bit
            else:
                removed += bit
            stats["labels"] += 1
        assert parity == expected and removed == representations
        stats["totals"] += 1
        stats["odd"] += parity
        stats["odd composite input"] += parity and not trial(b)
        stats["changed at half"] += upper != parity
        stats["TF13"] += wheel
        stats["TF13 odd"] += wheel and parity
        stats["TF13 changed"] += wheel and upper != parity
        stats["multiple removals"] += removed > 1
    print("Discriminant -39", dict(stats))


def scaled():
    stats = Counter()
    example = None
    for ell in primes_through(83):
        if not eligible(ell):
            continue
        for r in (17, 19, 37, 61, 109):
            if ell == r:
                continue
            total = 104*ell*r*r
            kept = copied = 0
            for u, n in labels(total):
                if u % 13 == 0:
                    continue
                if u % r:
                    kept ^= marker(n)
                else:
                    assert n % (r*r) == 0 and n > r*r
                    copied ^= marker(n)
                    stats["known composites"] += 1
                stats["labels"] += 1
            correction = norm_pairs(104*ell, r, 13) % 2
            assert kept == correction and kept ^ copied == 1
            if kept:
                assert r % 24 == 13 and symbol(r, 13) == 1 and symbol(ell, r) == -1
                if example is None:
                    example = (ell, r, total)
            stats["scaled"] += 1
            stats["inert"] += symbol(-39, r) == -1
            stats["primitive odd"] += kept
            stats["copied odd"] += copied
    print("Scaled queries", dict(stats), "first exception", example)


if __name__ == "__main__":
    anchored()
    covers()
    local()
    transfer()
    scaled()
