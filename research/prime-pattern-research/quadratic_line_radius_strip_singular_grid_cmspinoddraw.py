"""A sign-reduced Hilbert theta query and small complete parity checks."""

from collections import Counter, defaultdict
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddmass import character, representations, theta
from quadratic_line_radius_strip_singular_grid_cmspintail import divisors, factors


def terms(limit):
    by_weight = defaultdict(list)
    seen = set()
    for a in range(1, isqrt(limit)+1, 2):
        bound = isqrt((limit-a*a)//2)
        for c in range(-bound, bound+1):
            n = a*a+2*c*c
            assert (n, a*c) not in seen
            seen.add((n, a*c))
            by_weight[n].append(a*c)
    return by_weight


def coefficients(by_weight, y):
    full = Counter()
    positive = Counter()
    for j, seconds in by_weight.items():
        if 5*j >= 4*y:
            continue
        for v in seconds:
            for u in by_weight.get(4*y-5*j, ()):
                x = u+5*v
                full[x] += 1
                if u >= 0 and v >= 0:
                    positive[x] += 1
    return full, positive


def check_range(by_weight, raw, lower, upper):
    counts = Counter()
    example = None
    for y in range(lower, upper+1, 4):
        if y % 5 == 0:
            continue
        full, positive = coefficients(by_weight, y)
        radius = isqrt(2*y*y)
        assert all(abs(x) <= radius and x % 2 for x in full)
        reference = {}
        for x in range(1-4*((radius+1)//4), radius+1, 4):
            n = 2*y*y-x*x
            g = gcd(y, x)
            assert 4*full[x] == raw[y, x]
            expected = sum(character(-5, j, False)*representations(n//(j*j), 2)
                           for j in divisors(g))
            assert full[x] == expected
            reference[x] = expected
            counts["labels"] += 1
            counts["negative"] += x < 0
            counts["common"] += g > 1
            if n % 5 not in (2, 3):
                assert full[x] == 0
                counts["rejected"] += 1
                continue
            prime = n >= 2 and all(n % d for d in range(2, isqrt(n)+1))
            marked = full[x] % 2
            if prime:
                assert marked == 1
                counts["prime"] += 1
            if marked and not prime:
                assert sum(e % 2 for p, e in factors(n)) == 1
                counts["false"] += 1
            original = representations(n, 2) % 2
            if original != marked:
                counts["changed"] += 1
                example = example or (y, x, n, g, original, marked)
        for k in (3, 5, 7, 9):
            mask = (1 << k)-1
            computed = Counter()
            control = Counter()
            for x, count in full.items():
                computed[x & mask] += count
                control[x & mask] += positive[x]
            for b in range(1, 1 << k, 4):
                expected = sum(t for x, t in reference.items() if x & mask == b)
                assert computed[b] == expected
                counts["bins"] += 1
                counts["nonnegative only"] += (control[b] ^ expected) & 1
                counts["both signs"] += expected & 1
    assert all(counts[k] for k in ("prime", "false", "changed", "nonnegative only", "both signs"))
    print("Centers, counts and changed example", lower, upper, dict(counts), example)


if __name__ == "__main__":
    data = theta(128)
    groups = terms(4*128)
    check_range(groups, data, 4, 64)
    check_range(groups, data, 68, 128)
