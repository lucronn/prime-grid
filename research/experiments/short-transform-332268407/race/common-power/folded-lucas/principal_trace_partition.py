"""Verify the fixed-seed Lucas partition bounds and optimize small examples."""

from math import gcd
from time import process_time

from flint import arb, ctx, fmpz

from grid_parallel_regroup import plan, shortest
from principal_trace_dyadic import HEIGHT, LEVEL, PRECISION
from principal_trace_fold import exponents, trace

FIRST = 332_192_807
LAST = 1_000_000_000
CELL = 3_500_000
WEIGHT = 216_000_000
POPULATION = 1_546_929


def ceiling(a, b):
    return (a+b-1)//b


def trace_width(j):
    if j < 10:
        return trace(j).bit_length()
    with ctx.workprec(180):
        # The second term in log2(alpha^n + alpha^-n) is below 2^-100.
        leading = (1 << j)*(2+arb(3).sqrt()).log()/arb(2).log()
        lower = leading.floor().unique_fmpz()
        upper = (leading+arb(2)**-100).floor().unique_fmpz()
        assert lower is not None and upper == lower
        return int(lower)+1


def early(m, count):
    for j in range(28):
        length = trace_width(j)
        # If no part costs L, it can cover at most one label.
        assert 2*length+1 < 2*(m-1)
        assert count*(m-length-2) > length


def archive_bound(labels, length, check_charges=None):
    """Use a constant denominator polynomial. No dyadic certificate needed."""
    m = labels[0]
    k = length//m+1
    d = k-1
    total = 0
    cap = 0
    for start in range(0, len(labels)-k+1, k):
        group = labels[start:start+k]
        center = group[k//2]
        limit = min(length-d*center-4, sum(group)-k-length-3)
        if limit <= 0:
            continue
        cap = max(cap, limit)
        loss = d*sum(abs(p-center) for p in group) + k*(d+2).bit_length()
        bound = max(0, limit-loss)
        if check_charges is not None:
            charges = check_charges[start:start+k]
            assert sum(min(limit, b) for b in charges) >= bound
        total += bound
    assert cap <= k*(m-1)
    if k < len(labels):
        assert (k+1)*cap <= k*((k+1)*(m-1)-length-1)
    return k, total


def verify_archive():
    labels = exponents()
    short = [p for p in labels if p <= 334_199_999]
    assert len(short) == 34_961
    early(short[0], len(short))
    for j in range(28, 33):
        length = trace_width(j)
        k, bound = archive_bound(short, length)
        assert bound > k*length
        print("Archive j, L, k, lower, required", j, length, k, bound, k*length)
    size = trace_width(29)
    for offset, count in ((101_010_101, 262), (255_009_441, 366)):
        tail = [p for p in labels if p+offset >= size]
        assert len(tail) == count and tail[0]+offset-size >= 64
        print("Offset, first exponent of common tail, count", offset, tail[0], count)


def population_bound(j):
    """Integer inequalities for any eligible subset. Requires the dyadic lemma."""
    length = trace_width(j)
    height = (HEIGHT >> (LEVEL-j))-2
    assert height > 0 and ((height+2) << (LEVEL-j)) <= HEIGHT
    assert PRECISION <= FIRST
    boundary = distance = cap = 0
    for x in range(FIRST, LAST+1, CELL):
        width = min(CELL-1, LAST-x)
        weight = x-1
        r = ceiling(length, x)
        k = ceiling((r+12)*weight, weight-WEIGHT)
        du = k-7
        dv = du-r
        assert 0 <= dv <= du and du+dv+2 < 1 << 12
        assert (du+dv+2-k)*weight >= k*WEIGHT
        assert dv*x+length <= du*x
        assert (k//2)*width+k+height+4 <= (k-du)*x
        cap = max(cap, height+dv*width+12)
        boundary += k-1
        distance += ceiling(weight*du*(k*k//4)*width, k)
    rate = WEIGHT*height-24*LAST
    assert rate > 0
    required = length*(length+cap+1)
    threshold = boundary + (required+distance)//rate + 1
    lower = (POPULATION-boundary)*rate-distance
    assert lower > required
    print("All pools j, L, minimum sufficient N, lower, required",
          j, length, threshold, lower, required)
    if j == LEVEL:
        print("Boundary, cap, distance, bytes", boundary, cap, distance, ceiling(length, 8))
        assert threshold == 1_523_750
    return threshold


def small():
    checked = 0
    for modulus in range(2, 100):
        for r in range(modulus):
            a, b = shortest(r, modulus)
            assert b > 0 and gcd(b, modulus) == 1 and (a-b*r) % modulus == 0
            best = max(abs(a), b).bit_length()
            for v in range(1, 1 << (best-1)):
                if gcd(v, modulus) == 1:
                    u = r*v % modulus
                    assert min(u, modulus-u) >= 1 << (best-1)
            checked += 1
    print("Brute-force width checks", checked)

    for labels in ((31, 37, 41, 43, 47, 53, 59, 61),
                   (101, 103, 107, 109, 113, 127, 131, 137),
                   (257, 263, 269, 271, 277, 281, 283, 293)):
        moduli = [(1 << p)-1 for p in labels]
        products, joins, splits = plan(moduli)
        residues = [4]*len(moduli)
        records = []
        for j in range(15):
            c = int(trace(j))
            assert c.bit_length() == trace_width(j)
            assert residues == [c % n for n in moduli]
            optimum = [0]*len(products)
            charges = [0]*len(products)
            for mask, _, _, _ in joins:
                n = products[mask]
                a, b = shortest(c % n, n)
                assert b > 0 and gcd(b, n) == 1 and (a-b*c) % n == 0
                charges[mask] = max(abs(a), b).bit_length()
                optimum[mask] = min(charges[part]+optimum[rest] for part, rest in splits[mask])
            individual = [charges[1 << i] for i in range(len(moduli))]
            best = optimum[-1]
            assert best <= min(c.bit_length(), charges[-1], sum(individual))
            k, bound = archive_bound(labels, c.bit_length(), individual)
            assert k*best >= min(bound, k*c.bit_length())
            records.append((j, c.bit_length(), charges[-1], sum(individual), best))
            residues = [(u*u-2) % n for u, n in zip(residues, moduli)]
        first = next(i for i, row in enumerate(records) if row[-1] < row[1])
        print("Small p range, (j, L, one, separate, optimum)", labels[0], labels[-1],
              records[first-1:first+2])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    small()
    verify_archive()
    thresholds = [population_bound(j) for j in range(28, LEVEL+1)]
    early(FIRST, max(thresholds))
    assert max(thresholds) == 1_523_750
    print("CPU seconds excluding the separate dyadic certificate", round(process_time()-start, 4))
