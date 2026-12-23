"""Ordered multiplicity bounds for the exact shift-four prime-test exponents."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import ceil

from gfn_discovery_shared_chain import (
    BLOCKS, BUDGET, GOOD, MARKS, PRICE, ROWS, TAG, TRIALS, WIDTH, YEAR,
    marked, probability_upper, receipts, slope,
)


def erasures(c):
    """Worst number of constant tags after multiplication by odd c."""
    allowance = WIDTH - 90_000 - 8 * 398
    if c == 1:
        # Both original constant tags have unmixed low triples on every occurrence.
        return (allowance + 16) // 9
    unmixed = 2 + 2 * ((c - 1) // 8)
    return c + 1 + (allowance - max(7, unmixed)) // 8


def witness_checks():
    """Compare the explicit erasure set to every small tag and incoming carry."""
    checks = ignored_carry = 0
    for bits in range(3, 10):
        modulus = 1 << bits
        for c in range(1, min(32, modulus), 2):
            lost = set()
            for tag, carry in product(range(modulus), range(c)):
                if (tag*c + carry) % modulus in (0, modulus-1):
                    lost.add(tag)
                    ignored_carry += tag*c % modulus not in (0, modulus-1)
                checks += 1
            predicted = {0, modulus-1} | {j*modulus//c for j in range(1, c)}
            assert predicted == lost and len(lost) == c + 1
            assert sum(tag % 8 in (0, 7) for tag in lost) == 2 + 2*((c-1)//8)
    assert ignored_carry
    # Audit the largest multiplier with actual 25-bit words, by inversion.
    modulus = 1 << TAG
    c = 8191
    inverse = pow(c, -1, modulus)
    lost = {(-j*inverse) % modulus for j in range(c+1)}
    assert lost == {0, modulus-1} | {j*modulus//c for j in range(1, c)}
    assert sum(tag % 8 in (0, 7) for tag in lost) == 2048
    counts = [erasures(c) for c in range(1, 8192, 2)]
    assert max(counts) == counts[-1]
    print("Tag-carry pairs, failures dropping carry, exact and flexible marks",
          checks, ignored_carry, WIDTH-counts[0], WIDTH-counts[-1])


def evaluate(t, r, b, k, ordered):
    ceiling = ((k+1)*t + 1 - r)*(b + r)
    if ordered:
        ceiling -= k*r*(r+1)//2
    return ceiling


def capacity(t, b, k, ordered):
    correction = k if ordered else 0
    # First rank where the forward difference is nonpositive, clipped to [0,t].
    rank = min(t, max(0, ((k+1)*t - b + 1)//(correction+2)))
    return evaluate(t, rank, b, k, ordered)


def circuit_checks():
    """Enumerate signed DAGs, retaining paths through cancelling subexpressions."""
    tested = shared = cancelled = bad_stronger = 0
    for n in (2, 3):
        choices = []
        for i in range(n, 6):
            pairs = combinations_with_replacement(range(i), 2)
            choices.append(tuple((a, b, sign) for (a, b), sign in product(pairs, (1, -1))))
        for gates in product(*choices):
            paths = [0]*5 + [1]
            coefficients = paths.copy()
            for i in range(5, n-1, -1):
                a, b, sign = gates[i-n]
                paths[a] += paths[i]
                paths[b] += paths[i]
                coefficients[a] += coefficients[i]
                coefficients[b] += sign * coefficients[i]
            z = sum(p > 0 for p in paths[:n])
            active = [i for i in range(5, n-1, -1) if paths[i]]
            t = len(active)
            rank = t-z+1
            assert max(paths) <= 1 << rank
            assert all(abs(c) <= p for c, p in zip(coefficients, paths, strict=True))
            cap_sum = z*rank
            for depth, i in enumerate(active):
                d = min(rank, depth)
                assert paths[i] <= 1 << d
                cap_sum += 2*d
                shared += paths[i] > 1
                cancelled += coefficients[i] == 0
                bad_stronger += depth > 0 and abs(coefficients[i]) > (1 << (depth-1))
            # Two extra shifted signed terms per gate, 3-bit heads and 5-bit tags.
            seeds = [3 << 5, -7 << 17, 5 << 22][:n]
            values = seeds.copy()
            for i, (a, b, sign) in enumerate(gates):
                values.append(values[a] + sign*values[b] + (3 << i) - (7 << (4*i)))
            bound = evaluate(t, rank, 3+5+1, 2, True)
            assert bound == (z+2*t)*(3+5+1) + cap_sum
            assert marked(values[-1], 5) <= bound
            tested += 1
    assert min(shared, cancelled, bad_stronger) > 0
    print("Circuits, reused gates, cancelled gates, stronger cap failures",
          tested, shared, cancelled, bad_stronger)


def affine(w, k, marks, ordered):
    b = w + TAG + 1
    limit = BLOCKS * marks
    lo, hi = 0, 65_536
    assert w <= hi and capacity(1, b, k, ordered) < limit <= capacity(hi, b, k, ordered)
    while hi-lo > 1:
        mid = (hi+lo)//2
        if capacity(mid, b, k, ordered) < limit:
            lo = mid
        else:
            hi = mid
    left = capacity(lo, b, k, ordered)
    assert left < limit <= capacity(hi, b, k, ordered)
    rate = max(Q(left-b, lo), Q(limit-b, hi))
    assert left <= b + rate*lo and limit <= b + rate*hi
    return b, rate


def work(w, k, marks, ordered):
    b, rate = affine(w, k, marks, ordered)

    def minimum(n):
        mandatory = marks*(GOOD - (ROWS-n)*BLOCKS)
        return max(0, ceil((mandatory-n*b)/rate))

    jobs = (BUDGET*rate + marks*(ROWS*BLOCKS-GOOD)) // (BLOCKS*marks-b)
    assert minimum(jobs) <= BUDGET < minimum(jobs+1)
    return jobs, minimum


def controls():
    for t, b, k, ordered in product(range(33), (1, 3, 9, 27, 81), range(16), (False, True)):
        expected = max(evaluate(t, r, b, k, ordered) for r in range(t+1))
        assert capacity(t, b, k, ordered) == expected
    for w, k in product((1, 4096, 16384), (0, 1)):
        assert affine(w, k, MARKS, False) == slope(w, k)
    for density, _, half in TRIALS:
        assert probability_upper(half-1, density) < Q(1, 2) <= probability_upper(half, density)
    for w in (1, 4096, 16384):
        _, uniform = work(w, 1, MARKS, False)
        _, ordered = work(w, 1, MARKS, True)
        for density, _, half in TRIALS:
            ratio = Q(ordered(half), uniform(half))
            print("Old marks, w, density, k=1 minimum gates uniform and ordered, ratio",
                  w, density, uniform(half), ordered(half), round(float(ratio), 8))


def report(w, k, marks, ordered, density, quota, half):
    jobs, minimum = work(w, k, marks, ordered)
    assert 0 < jobs <= 3_129_803
    upper = probability_upper(jobs, density)
    assert (upper < Q(1, 2)) == (jobs < half)
    print("w, marks, ordered, density, k, jobs, gross upper %, gates at quota and half,"
          " years at quota and half, ms at half", w, marks, ordered, density, k, jobs,
          ceil(10**6*upper)/10**4, minimum(quota), minimum(half),
          round(float(minimum(quota)*PRICE/YEAR), 6),
          round(float(minimum(half)*PRICE/YEAR), 6),
          round(1000*YEAR/minimum(half), 6))


def campaign():
    exact, flexible = WIDTH-erasures(1), WIDTH-erasures(8191)
    for (marks, widen), width, ordered in product(
            ((MARKS, 0), (exact, 0), (flexible, 369)), (1, 4096, 16384), (False, True)):
        w = width + widen
        for density, quota, half in TRIALS:
            k = 0
            while work(w, k, marks, ordered)[0] < half:
                k += 1
            assert k > 0
            last = work(w, k-1, marks, ordered)[0]
            first = work(w, k, marks, ordered)[0]
            assert last < half <= first
            print("w, marks, ordered, density, last excluded k, adjacent counts",
                  w, marks, ordered, density, k-1, last, first)
            if ordered and marks != MARKS:
                for heads in sorted({1, k-1, k}):
                    report(w, heads, marks, ordered, density, quota, half)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic and counting checks")
    receipts()
    witness_checks()
    circuit_checks()
    controls()
    campaign()
