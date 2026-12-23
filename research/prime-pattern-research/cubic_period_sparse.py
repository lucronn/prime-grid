"""Small-conductor checks and a certified high-order stress case for period gcds."""

from collections import Counter
from itertools import combinations, permutations, product
from math import gcd
from time import perf_counter

from cubic_resolvent import split_root
from dyadic import N_BITS
from eta import BOUND


def stress_prime():
    step = 6 << 100
    start = ((1 << 191)-7+step-1)//step
    for h in range(start | 1, start+100000, 2):
        q = (h << 100)+1
        ell = 6*q+1
        if pow(2, q-1, q) != 1 or pow(2, ell-1, ell) != 1:
            continue
        # Proth at q, then a known prime factor q > sqrt(ell) of ell-1.
        base = next(a for a in range(2, 100) if pow(a, (q-1)//2, q) == q-1)
        assert h < 2**100 and ell.bit_length() == 192 and q*q > ell
        assert gcd(2**6-1, ell) == 1
        print("h, q, ell, witnesses", h, q, ell, base, 2)
        return q, ell
    raise AssertionError("no certified conductor")


def floor_root(value, power):
    lo, hi = 0, 1 << ((value.bit_length()+power-1)//power)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**power <= value:
            lo = mid
        else:
            hi = mid
    return lo


def target():
    q, ell = stress_prime()
    w = split_root(ell)
    roots = {sign*pow(w, j, ell) % ell for sign in (-1, 1) for j in range(3)}
    assert len(roots) == 6 and all(pow(x, 6, ell) == 1 for x in roots)
    lifts = sorted((1+x)*pow(2, -N_BITS, ell) % ell for x in roots)
    assert lifts[0] == 0 and lifts[1] > BOUND
    print("least positive lift", lifts[1])
    # Use an integer upper bound for log2(s) in the minor estimate.
    s = N_BITS//(3*23)
    assert s < 2**23 and s <= q and 3*s*23 < N_BITS-1
    print("minor excludes through", s)
    limits = {}
    for index in (1, 2, 3, 6):
        order = (ell-1)//index
        limits[index] = floor_root(order, index)
    minimum = limits[6]+1
    print("dilation excludes through", limits, "minimum single-bit bytes", (minimum+7)//8)
    assert minimum > 2**31
    # At most L*2^L terms for a sum of L geometric progressions.
    length = 1
    while length*2**length < minimum:
        length += 1
    print("geometric sums excluded through", length-1)
    print("minimum union support for invariant ratio", floor_root((ell-1)//3, 2)+1)
    print("minimum explicit coset terms", 2*(ell-1)//3)


def orbit_reps(ell, size):
    # Translations multiply the minor by a root of unity, up to sign.
    reps = set()
    for exponents in combinations(range(ell), size):
        rep = min(tuple(sorted((b-a) % ell for b in exponents)) for a in exponents)
        reps.add(rep)
    return sorted(reps)


def minor(ell, rows, cols):
    coefficients = [0]*ell
    for perm in permutations(cols):
        exponent = sum(a*b for a, b in zip(rows, perm)) % ell
        sign = (-1)**sum(a > b for a, b in combinations(perm, 2))
        coefficients[exponent] += sign
    return coefficients


def minors():
    counts = Counter()
    for ell in (7, 13):
        for size in range(1, 4):
            reps = orbit_reps(ell, size)
            for rows, cols in product(reps, repeat=2):
                coeffs = minor(ell, rows, cols)
                assert len(set(coeffs)) > 1
                counts[ell, size] += 1
    print("minor orbits", dict(counts))
    # In F_8, a root t of t^3+t+1 has order seven.
    coeffs = minor(7, (1, 2, 4), (0, 1, 3))
    assert len(set(coeffs)) > 1
    for j in range(6, 2, -1):
        coeffs[j-3] += coeffs[j]
        coeffs[j-2] += coeffs[j]
    assert all(x % 2 == 0 for x in coeffs[:3])
    print("singular minor mod 2 verified")


def cosets(ell, index):
    h = {pow(a, index, ell) for a in range(1, ell)}
    assert len(h)*index == ell-1
    out = []
    while len(out) < index:
        a = next(a for a in range(1, ell) if all(a not in group for group in out))
        out.append(sorted(a*x % ell for x in h))
    return out


def unique_term(ell, groups, support):
    # Translate the chosen term to zero. Fixing the first multiplier is free
    # because all representatives can be scaled by one common member of H.
    differences = [(a-support[0]) % ell for a in support]
    for tail in product(*groups[1:]):
        sums = [0]
        for multiplier in (1, *tail):
            sums = [(v+multiplier*x) % ell for x in differences for v in sums]
        if sums.count(0) == 1:
            return True
    return False


def small_supports():
    counts = Counter()
    for ell in (7, 13, 19, 31):
        for index in (1, 2, 3, 6):
            groups = cosets(ell, index)
            for size in (2, 3):
                if size**index > len(groups[0]):
                    continue
                for support in combinations(range(ell), size):
                    assert unique_term(ell, groups, support)
                    counts[index] += 1
        kernel = cosets(ell, 3)[0]
        for size in (2, 3):
            if size**2 > len(kernel):
                continue
            for support in combinations(range(ell), size):
                # Isolate an arbitrary nonzero minor of the two coefficient rows.
                for a, b in combinations(support, 2):
                    assert any(sum((i-a+c*(j-b)) % ell == 0
                                   for i, j in product(support, repeat=2)) == 1
                               for c in kernel)
                    counts["ratio"] += 1
    print("support checks", dict(counts))


if __name__ == "__main__":
    start = perf_counter()
    target()
    minors()
    small_supports()
    print("seconds", perf_counter()-start)
