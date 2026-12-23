"""Solve small carry boxes exactly and measure short arithmetic at the TF28 exponent."""

from collections import Counter
from math import isqrt, prod
from random import Random

from binary_rank import timed
from character import jacobi
from cubic_lift import centered
from cubic_short import draw_bank
from dyadic import N_BITS
from eta import BOUND
from root_adaptive import compressed, reduce_pairs, weight_at
from root_adaptive_norm import local_test
from root_descent_check import short_root
from root_mixed_price import M, SHORT
from root_scale_lattice import box, dual_box, graph, lower_count


DIGIT = 2**128
LIMIT = 20_000


def carry_slopes(n, k, m, t, h, p):
    """Carry residues in increasing unwrapped order, divided by the first digit squared."""
    values = []
    for j in range(1, 2*h+1):
        wraps, r = divmod(2*t+j, m)
        gap = wraps*n+r*n//m-2*(t*n//m)
        sign = 1 if j <= h else -1
        values.append(sign*2*k*pow(k, -wraps, p)*pow(2, -gap, p) % p)
    return values


def literal_scales(a, size, slopes, p, bounds):
    return [s for s in range(1, size+1)
            if all(abs(centered(c*(a*s)**2, p)) <= b for c, b in zip(slopes, bounds))]


def scale_search(a, size, slopes, p, bounds, counts):
    rows = graph([c*a*a for c in slopes], p)
    hits = box(rows, [size*size]+bounds, counts, LIMIT)
    if hits is None:
        return None
    scales = []
    for x, *word in hits:
        if x <= 0:
            continue
        counts["positive"] += 1
        s = isqrt(x)
        if s*s == x:
            assert word == [centered(c*a*a*x, p) for c in slopes]
            scales.append(s)
    return sorted(scales)


def lifted_basis(weight, slopes, p):
    (a, b), (c, d) = reduce_pairs(weight, p)
    rows = [[a*a, a*b, b*b], [2*a*c, a*d+b*c, 2*b*d], [c*c, c*d, d*d]]
    for row in rows:
        row.extend(v*row[0] % p for v in slopes)
    for j in range(len(slopes)):
        row = [0]*(len(slopes)+3)
        row[j+3] = p
        rows.append(row)
    return rows


def pair_search(weight, digit, slopes, p, bounds, counts):
    hits = box(lifted_basis(weight, slopes, p), [digit**2]*3+bounds, counts)
    if hits is None:
        return None
    pairs = []
    for x, y, z, *word in hits:
        assert (y+weight*z) % p == (x+2*weight*y+weight**2*z) % (p*p) == 0
        if x <= 0 or z <= 0 or x*z != y*y:
            continue
        a, b = isqrt(x), isqrt(z)
        if x != a*a or z != b*b:
            continue
        if y < 0:
            b = -b
        assert a*b == y and (a+weight*b) % p == 0
        assert word == [centered(c*x, p) for c in slopes]
        pairs.append((a, b))
    return sorted(pairs)


def projective_search(weight, digit, slopes, p, bounds, nonresidue, counts):
    """Recover the pair up to overall sign from the first carry."""
    assert 2*digit < p
    inv = pow(slopes[0], -1, p)
    hits = dual_box([v*inv % p for v in slopes], p, bounds, counts)
    if hits is None:
        return None
    pairs = []
    for word in hits:
        square = word[0]*inv % p
        if jacobi(square, p) != 1:
            continue
        a = abs(centered(short_root(square, p, -nonresidue), p))
        b = centered(-a*pow(weight, -1, p), p)
        if max(a, abs(b)) <= digit:
            assert list(word) == [centered(c*a*a, p) for c in slopes]
            pairs.append((a, b))
    return sorted(pairs)


def volume_bounds(digit, bounds, p):
    buckets = prod((p+b)//(b+1) for b in bounds)
    return ((digit**2+1)**3-1)//(p**3*buckets), (p-1)//buckets


def global_bound(k, p):
    return 2*k*M*DIGIT**2*(p+1)//(2**316-1)


def position_bound(index, k, p):
    """Slot index receives the outgoing carry from the preceding convolution slot."""
    i = index or M
    gap = i*N_BITS//M-(i-1)*N_BITS//M
    numerator = 2*(i*k+M-i)*DIGIT**2*(1+p)+global_bound(k, p)
    return numerator//((1 << gap)*(1 if index else k))


def run_bounds(length, p, seam):
    if seam:
        radii = []
        for j in range(length):
            r = (j-1) % M
            weight = seam_weight(N_BITS, M, r, BOUND)
            gap = (r+1)*N_BITS//M-r*N_BITS//M
            cap = (weight*DIGIT**2*(p+1)+p//2047) >> gap
            radii.append(cap >> (j % 2))
        return radii
    shifts = [j*N_BITS//M for j in range(length)]
    return [p//2047 if i == 0 or s-shifts[i-1] == 317 else p//1023
            for i, s in enumerate(shifts)]


def seam_weight(n, m, r, k):
    """Folded absolute coefficient weight at r, dividing the last by k."""
    remainder = r*n % m
    total = m+remainder+1
    if r == m-1:
        return total
    extra = sum(i*n % m <= remainder for i in range(r+1))
    return total+(k-1)*(r+1+extra)


def run_certificate(length, p, seam, counts):
    slopes = [pow(2, -(j*N_BITS//M)-(j % 2 if seam else 0), p) for j in range(length)]
    hits = dual_box(slopes, p, run_bounds(length, p, seam), counts)
    return None if hits is None else len(hits)-1


def target():
    times, counts = Counter(), Counter()
    with timed(times, "bank"):
        bank = draw_bank(32, Random(20261216), counts)
        assert len(set(bank)) == 32 and min(bank) > SHORT
        eligible = [p for p in bank if p % 4 == 1]
    print("bank", dict(counts), "eligible mod 4", len(eligible))
    first, all_scales, both = Counter(), Counter(), Counter()
    for k in (1, 46, BOUND-3, BOUND):
        with timed(times, "prepare"):
            p = next(p for p in eligible if jacobi(k*pow(2, N_BITS, p), p) == -1)
            d = p*jacobi(k*pow(2, N_BITS, p)-1, p)
            t = M//3
        print("k", k, "probe index", bank.index(p), "bits", p.bit_length())
        for h in range(1, 5):
            with timed(times, "prepare"):
                weight = weight_at(N_BITS, k, M, t, h)
                (a, b), _ = reduce_pairs(weight, p)
                size = DIGIT//max(a, abs(b))
                assert size >= 1024
                slopes = carry_slopes(N_BITS, k, M, t, h, p)
                bounds = [position_bound((2*t+j) % M, k, p) for j in range(1, 2*h+1)]
                minimum = lower_count(size**2, bounds, p)
                pairs, words = volume_bounds(DIGIT, bounds, p)
                assert short_check(t, k, d, h, a, b, slopes)
            with timed(times, "literal"):
                direct = literal_scales(a, 1024, slopes, p, bounds)
            with timed(times, "short lattice"):
                assert direct == scale_search(a, 1024, slopes, p, bounds, first)
                first["squares"] += len(direct)
            with timed(times, "whole lattice"):
                label = "skip"
                if minimum > LIMIT:
                    all_scales["skipped"] += 1
                else:
                    old = all_scales.copy()
                    result = scale_search(a, size, slopes, p, bounds, all_scales)
                    diff = all_scales-old
                    label = ("capped" if result is None else len(result), diff["nodes"], diff["positive"])
                    if result is not None:
                        all_scales["complete"] += 1
                        assert [s for s in result if s <= 1024] == direct
                        for s in result:
                            poly, carries = compressed(N_BITS, k, M, t, h, a*s, b*s, d)
                            assert all(abs(x) <= bound for x, bound in zip(carries.values(), bounds))
                            all_scales["squares"] += 1
                            all_scales["local passes"] += local_test(poly, k, N_BITS, M, p, counts)
            print("h", h, "scales", size, "min linear, triples, words", minimum, pairs, words,
                  "full (squares,nodes,positive)", label)
            if pairs == words == 0:
                with timed(times, "triple"):
                    lifted = pair_search(weight, DIGIT, slopes, p, bounds, both)
                with timed(times, "projective"):
                    c = k*pow(2, N_BITS, p) % p
                    recovered = projective_search(weight, DIGIT, slopes, p, bounds, c, both)
                with timed(times, "pair checks"):
                    if lifted is not None and recovered is not None:
                        assert lifted == recovered
                    for x, y in set((lifted or [])+(recovered or [])):
                        poly, _ = compressed(N_BITS, k, M, t, h, x, y, d)
                        both["local passes"] += local_test(poly, k, N_BITS, M, p, counts)
                print("digit pairs, triple and projective",
                      [None if v is None else len(v) for v in (lifted, recovered)])
    print("complete digit relaxations", dict(both))
    print("first", dict(first), "full", dict(all_scales), "seconds", dict(times))
    for p in eligible[:4]:
        for length, seam in ((24, False), (7, True)):
            trial = Counter()
            with timed(trial, "seconds"):
                answer = run_certificate(length, p, seam, trial)
            print("probe", bank.index(p), "length", length, "nonzero", answer, dict(trial))


def short_check(t, k, d, h, a, b, slopes):
    _, carries = compressed(N_BITS, k, M, t, h, a, b, d)
    return list(carries.values()) == [centered(c*a*a, abs(d)) for c in slopes]


if __name__ == "__main__":
    target()
