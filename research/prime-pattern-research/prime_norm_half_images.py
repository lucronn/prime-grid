"""Local images and the real length of a projected signed norm search."""

from collections import Counter
from fractions import Fraction as F
from math import gcd, isqrt, prod

import numpy as np

from character import jacobi
from prime_norm_half_jump import first, second
from prime_norm_half_occupied import packed_primes
from prime_norm_half_rounds import WHEEL
from structure import primes_through


SCALE = 2**64


def norm_residue(p):
    return {5: 2, 7: 3}.get(p, 1)


def character(n, p):
    t = pow(n, (p-1)//2, p)
    return -1 if t == p-1 else t


def unit_image(c, p, n):
    split = 1 if p % 3 == 1 else -1
    if c % p == 0:
        assert split == 1
        return p-1
    return (p-split+1+character(3*c*n, p))//2


def at_two(a, b, t):
    if (a-b) % 2:
        return 2**t
    if t == 1:
        return 1
    if (a-b) % 4:
        return 2**(t-2)
    return (2**(t-2)+4+(t % 2 == 0))//3


def at_three(b):
    return 2 if b % 3 == 0 else 3


def directions(limit):
    for a in range(isqrt(limit//12)+1):
        for abs_b in range(isqrt(limit-12*a*a)+1):
            if gcd(a, abs_b) != 1:
                continue
            b = abs_b
            if a % 2 and b % 2 and (a-b) % 4:
                b = -b
            yield a, b


def geometry2(a, b):
    """Square of the limiting factor outside the primes at least five."""
    c = b*b+12*a*a
    return F(c, 3)*F(at_three(b), 3)**2/(1 if (a-b) % 2 else 144)


def height(c, p):
    image = unit_image(c, p, norm_residue(p))
    return 2*image, p-1 if p % 3 == 1 else p+1


def prefix(c, primes, limit=None):
    lower = upper = SCALE
    for p in primes:
        num, den = height(c, p)
        assert den <= num <= 2*den
        if num != den:
            lower = lower*num//den
            upper = (upper*num+den-1)//den
            if limit is not None and lower > limit:
                return lower, None
    return lower, upper


def permitted(limit2):
    # Every omitted direction has geometric square at least c/972.
    for a, b in directions(int(972*limit2)):
        geo = geometry2(a, b)
        if geo < limit2:
            yield (a, b), geo


def tuned():
    # For free unit choices above seven only primes dividing c cost a factor two.
    best = F(1)
    scores = []
    for (a, b), geo in permitted(best):
        c = b*b+12*a*a
        h = prod(F(*height(c, p)) for p in (5, 7))
        for p in primes_through(c):
            if p > 7 and c % p == 0:
                h *= 2
        scores.append((geo*h*h, (a, b)))
    scores.sort()
    print("tuned first scores", [(point, float(sq)**.5) for sq, point in scores[:4]])
    return scores[0]


def finalists():
    # Bound the missing tail for the incumbent from the wheel density.
    small = primes_through(4096)[2:]
    tail = prod(F(p-1, p) for p in small)/(3*WHEEL)
    assert tail > 1
    upper2 = min(geometry2(a, b)*(F(prefix(12*a*a+b*b, small)[1], SCALE)*tail**2)**2
                 for a, b in ((1, 1), (1, -3), (0, 1)))
    kept = {}
    count = 0
    for (a, b), geo in permitted(upper2):
        count += 1
        c = b*b+12*a*a
        cap = isqrt(int(upper2*SCALE**2/geo))
        low, high = prefix(c, small, cap)
        if high is not None:
            kept[a, b] = low, high
    print("cut", float(upper2)**.5, int(972*upper2), "candidates", count,
          "kept", len(kept), "first", list(kept)[:12])
    return kept


def check_local():
    stats = Counter()
    pairs = [(a, b) for a in range(7) for b in range(-9, 10) if gcd(a, b) == 1]
    for t in range(1, 12):
        q = 2**t
        inverse = {second(s) % q: s for s in range(q)}
        for target in (0, 1, -1, 17):
            graph = [(r, inverse[(target-first(r)) % q]) for r in range(q)]
            for a, b in pairs:
                image = {(a*r+b*s) % q for r, s in graph}
                assert len(image) == at_two(a, b, t)
                stats["dyadic"] += 1
    for p in primes_through(61)[1:]:
        for n in sorted({1} if p == 3 else {1, 2, 3, p-1}):
            graph = [(r, s) for r in range(p) for s in range(p)
                     if (32*(first(r)+second(s))+31-n) % p == 0]
            for a, b in pairs:
                image = {(a*r+b*s) % p for r, s in graph}
                if p == 3:
                    assert len(image) == at_three(b)
                    stats["three"] += 1
                    continue
                c = b*b+12*a*a
                assert len(image) == unit_image(c, p, n)
                squares = {j*j % p for j in range(p)}
                raw = {ell for ell in range(p)
                       if (c*n-3*(16*ell+4*a+3*b)**2) % p in squares}
                if c % p == 0:
                    bad = -(4*a+3*b)*pow(16, -1, p) % p
                    assert raw-image == {bad}
                    raw.remove(bad)
                    stats["split exception"] += 1
                assert raw == image
                stats["odd"] += 1
    print("local comparisons", dict(stats))


def check_clips():
    stats = Counter()
    for t, odd, target in ((3, (5, 7), 3), (4, (5,), 3), (5, (7,), 0)):
        q = 2**t*3*prod(odd)
        n = 31+32*target
        assert gcd(n, q) == 1
        graph = [(r, s) for r in range(q) for s in range(q)
                 if (first(r)+second(s)-target) % q == 0]
        for a, b in directions(128):
            c = b*b+12*a*a
            predicted = at_two(a, b, t)*at_three(b)*prod(unit_image(c, p, n) for p in odd)
            projections = {(a*r+b*s) % q for r, s in graph}
            assert len(projections) == predicted
            # Each modular graph point has every exact projected lift.
            u, v = next((i, j) for i in range(-16, 17) for j in range(-16, 17)
                        if a*i+b*j == 1)
            for ell in projections:
                line = [(u*ell+b*j, v*ell-a*j) for j in range(q)]
                feasible = [j for j, (r, s) in enumerate(line)
                            if (first(r)+second(s)-target) % q == 0]
                assert feasible
                gaps = [y-x for x, y in zip(feasible, feasible[1:]+[q+feasible[0]])]
                divisor = gcd(4, b-a)
                assert max(gaps) <= (q//divisor if b % 3 == 0 else 2*q//(3*divisor))
                stats["exact lines"] += 1
                stats["short gaps"] += max(gaps) > 1
                # Clip one unit below the first admissible norm on this line.
                z = b-9*a+4*(b*u-12*a*v)*ell
                nearest = min(abs((z+4*c*j+2*c*q) % (4*c*q)-2*c*q) for j in feasible)
                stats["empty end chords"] += nearest > 0
            stats["CRT"] += 1
    assert stats["empty end chords"]
    print("clip comparisons", dict(stats))


def exp_bound(x, upper):
    assert 0 <= x <= 4
    term = total = F(1)
    for j in range(1, 33):
        term = term*x/j
        total += term
    return total+term*x*2/33 if upper else total


def sqrt_bound(x, upper):
    root = isqrt(int(x*SCALE**2))
    return F(root+int(upper), SCALE)


def wheel_scores(kept):
    points = sorted(set(kept) | {(1, 0), (0, 1), (1, 1), (1, -3)})
    primes = packed_primes(2**25)
    assert len(primes) == 2063689
    split = 65536
    small = primes_through(split)
    assert list(primes[:len(small)]) == small
    digits = 2**53
    results = []
    checks = 0
    for a, b in points:
        c = 12*a*a+b*b
        assert c < split
        lo, hi = prefix(c, small[2:])
        period = 12*c
        signs = np.array([jacobi(3*c, r) if r % 2 else 0 for r in range(period)], dtype=np.int8)
        for p in small[2:]+list(primes[len(small)::2039]):
            assert signs[p % period] == character(3*c, p)
            checks += 1
        total = count = 0
        for start in range(len(small), len(primes), 65536):
            block = np.asarray(primes[start:start+65536], dtype=np.int64)
            selected = block[signs[block % period] == 1]
            denom = selected+2*(selected % 3 == 2)
            total += int(np.sum((2*digits)//denom))
            count += len(selected)
        log_lo = F(total, digits)
        log_hi = F(total+count, digits)+F(1, 2*(split-1)**2)
        geo = geometry2(a, b)
        lower = sqrt_bound(geo, False)*F(lo, SCALE)*exp_bound(log_lo, False)
        upper = sqrt_bound(geo, True)*F(hi, SCALE)*exp_bound(log_hi, True)
        results.append((lower, upper, (a, b)))
    results.sort()
    assert results[0][1] < results[1][0]
    for low, high, pair in results:
        print("normalized", pair, int(low*10**8), int(high*10**8)+1)
    print("independent character checks", checks)
    return results


def physical(tuned_score, fixed_scores):
    (fixed_lo, fixed_hi, point), (next_lo, _, _) = fixed_scores[:2]
    tuned_sq, tuned_point = tuned_score
    assert point == tuned_point == (1, 1)
    assert tuned_sq == F(13, 108) and next_lo > F("2.21")
    tuned_lo = sqrt_bound(tuned_sq, False)
    tuned_hi = sqrt_bound(tuned_sq, True)
    assert F("5.3924") < fixed_lo/tuned_hi < fixed_hi/tuned_lo < F("5.3925")
    # Use the directed mean in the occupied-keys computation.
    common_lo = F(".999992314219386399")*2*sqrt_bound(F(3), False)/F("3.14159265359")
    common_hi = F(".999992314219386400")*2*sqrt_bound(F(3), True)/F("3.14159265358")
    total_lo = total_hi = 0
    for u in (1, F(1, 2), F(1, 2)):
        top = F(255, 256)*(u-F(1, 2**22))+F(1, 2**27)
        total_lo += sqrt_bound(top-F(1, 2**55), False)
        total_hi += sqrt_bound(top+F(1, 2**55), True)
    for name, lo, hi in (("fixed", fixed_lo, fixed_hi), ("tuned", tuned_lo, tuned_hi)):
        low = common_lo*total_lo*lo*(1-F(1, 2**400))
        high = common_hi*total_hi*hi*(1+F(1, 2**400))
        print(name, "three-row coefficient times 10^6", int(low*10**6), int(high*10**6)+1)
    assert 16*13*2**28*4 < 2**38
    assert F(2**14, 18*16) > 4
    assert 166096420-3-2063687 == 164032730


if __name__ == "__main__":
    check_local()
    check_clips()
    physical(tuned(), wheel_scores(finalists()))
