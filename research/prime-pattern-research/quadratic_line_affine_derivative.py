"""Mixed differences, direction monomials and errors for affine parity draws."""

from fractions import Fraction as Q
from functools import reduce
from itertools import combinations_with_replacement, product
from math import comb, expm1, factorial, log, prod
from operator import xor
from time import process_time

import numpy as np

from quadratic_line_affine_moments import EPS, HIGH, LOW, floor_for, gray, schedule
from quadratic_line_bch import RISK, binomial, exp_poly
from quadratic_line_cubes import INDEX_BITS, W


def images(columns):
    """All two-bit outputs in reflected Gray order, with zero offset."""
    result = [0]
    for col in columns:
        result.extend([v ^ col for v in reversed(result)])
    return result


def mobius(values):
    result = list(values)
    for j in range((len(result)-1).bit_length()):
        for i in range(len(result)):
            if i >> j & 1:
                result[i] ^= result[i ^ (1 << j)]
    return result


def coefficients(truth):
    checked = 0
    for mask, a, n in product(range(16), range(4), range(1, 9)):
        values = [(mask & int(row)).bit_count() % 2 for row in truth[:, a, n-1]]
        numeric = mobius(values)
        raw = mobius([(mask >> (a ^ i)) & 1 for i in range(4)])
        symbolic = [0]*64
        for bits, present in enumerate(raw):
            if not present:
                continue
            active = [i for i in range(2) if bits >> i & 1]
            for chosen in product(range(3), repeat=len(active)):
                support = sum(1 << j for j in set(chosen))
                monomial = sum(1 << (2*j+i) for i, j in zip(active, chosen))
                symbolic[monomial] ^= sum(gray(v) & support == support for v in range(n)) % 2
        assert symbolic == numeric
        checked += len(numeric)
    print("Binary polynomial coefficients", checked)


def slice_count(n, columns):
    """Number of Gray ranks with all the specified low bits set."""
    width = 1 << columns
    blocks, tail = divmod(n, width)
    pattern = width-1
    if blocks & 1:
        pattern ^= width//2
    low = 0
    while pattern:
        low ^= pattern
        pattern >>= 1
    return blocks+int(low < tail)


def mixed_differences():
    # A four-bit mask records the XOR of each possible output's indicator.
    # Testing these simultaneously checks every Boolean flag on four points.
    columns = np.arange(64)
    offsets = np.arange(4)
    addresses = np.array([gray(v) for v in range(8)])
    paths = np.array([images([(m >> (2*j)) & 3 for j in range(3)]) for m in columns])
    outputs = paths[:, None, :] ^ offsets[None, :, None]
    truth = np.bitwise_xor.accumulate(np.uint8(1) << outputs.astype(np.uint8), axis=2)
    coefficients(truth)
    checks = wrong = 0
    for t in (1, 2, 3):
        fresh = list(product(range(4), repeat=t))
        # For each fresh t-cube and starting output, get its full XOR.
        cubes = np.array([[reduce(xor, (1 << (a ^ i) for i in images(u)))
                           for a in offsets] for u in fresh], dtype=np.uint8)
        for axes in combinations_with_replacement(range(3), t):
            selected = sum(1 << j for j in set(axes))
            keep = (addresses & selected) == selected
            expected = np.bitwise_xor.accumulate(cubes[:, outputs]*keep, axis=-1)
            total = np.zeros_like(expected)
            for subset in range(1 << t):
                changes = [reduce(xor, (u[j] << (2*axis) for j, axis in enumerate(axes)
                                        if subset >> j & 1), 0) for u in fresh]
                total ^= truth[np.array(changes)[:, None] ^ columns[None, :]]
            assert np.array_equal(total, expected)
            checks += total.size
            if len(set(axes)) == t:
                # Replacing the selected columns by the increments works on the full flat.
                for index, u in enumerate(fresh):
                    new = columns.copy()
                    shift = np.zeros_like(new)
                    for axis, value in zip(axes, u):
                        shift ^= (columns >> (2*axis)) & 3
                        new = (new & ~(3 << (2*axis))) | (value << (2*axis))
                    unchanged_prefix = truth[new[:, None], shift[:, None] ^ offsets]
                    assert np.array_equal(unchanged_prefix[:, :, -1], total[index, :, :, -1])
                    wrong += np.count_nonzero(unchanged_prefix != total[index])
    assert wrong
    for bits in range(1, 9):
        for t in range(1, bits+1):
            mask = (1 << t)-1
            count = 0
            for n in range(1, (1 << bits)+1):
                count += gray(n-1) & mask == mask
                assert count == slice_count(n, t)
    print("Mixed masks and failures of unchanged-prefix replacement", checks, wrong)


def one_column_masks():
    """All different XORs of two arbitrary one-variable functions on four points."""
    return np.array([sum((((a >> i) ^ (b >> j)) & 1) << (4*i+j)
                         for i, j in product(range(4), repeat=2))
                     for a in range(16) for b in range(0, 16, 2)])


def box_controls():
    masks = one_column_masks()
    weights = np.array([i.bit_count() for i in range(65536)], dtype=np.uint8)
    for start in range(0, 65536, 1024):
        tables = np.arange(start, start+1024)
        signs = (1-2*(tables[:, None] >> np.arange(16) & 1)).reshape(-1, 4, 4)
        gram = signs @ signs.transpose(0, 2, 1)
        boxes = (gram**2).sum(axis=(1, 2))
        mismatches = weights[tables[:, None] ^ masks].astype(np.int64)
        assert np.all((16-2*mismatches)**4 <= 256*boxes[:, None])

    # Two independent two-by-two queries. Both estimates can use both draws.
    left, right, bias = [], [], []
    for table in range(16):
        left.append(sum(((table >> (2*(i & 1)+(j & 1))) & 1) << (4*i+j)
                        for i, j in product(range(4), repeat=2)))
        right.append(sum(((table >> (2*(i >> 1)+(j >> 1))) & 1) << (4*i+j)
                         for i, j in product(range(4), repeat=2)))
        bias.append(1 if table.bit_count() % 2 == 0 else .5**.25)
    for i, j in product(range(16), repeat=2):
        errors = (left[i] ^ masks[:, None]) | (right[j] ^ masks[None, :])
        simultaneous = 1-weights[errors].min()/16
        assert simultaneous <= (1+bias[i])*(1+bias[j])/4
    print("Box bound, two-draw checks", len(masks)*65536, 256*len(masks)**2)


def repeated_axis():
    # With three perturbations one column becomes a full three-flat.
    checks = 0
    for dimension in (2, 3):
        size = 1 << dimension
        predictors = [mask for mask in range(1 << size)
                      if dimension == 2 or mask.bit_count() % 2 == 0]
        full = []
        for u in product(range(size), repeat=3):
            full.append(reduce(xor, (1 << x for x in images(u))))
        for mask in range(1 << size):
            bias = sum((-1)**((mask & row).bit_count()) for row in full)
            for h in predictors:
                signed = size-2*(mask ^ h).bit_count()
                assert signed**8*len(full) <= bias*size**8
                checks += 1
    print("Three perturbations of one column", checks)


def alternate_checks():
    failures = []
    for c in range(65):
        delta = comb(c, 5)-6*comb(c, 6)
        sign_bound = binomial(c, 1, 6)+6*delta
        assert sign_bound == binomial(c, 1, 4)-26*comb(c, 5)+28*comb(c, 6)
        assert sign_bound >= (-1)**c
        if sign_bound+delta < (-1)**c:
            failures.append(c)
    assert 7 in failures
    print("Seventh-unit counterexamples", failures)


def bias_cap(n):
    """Sixth-moment upper bound on the bias of the XOR sign, with false marks."""
    high = n*HIGH
    assert high <= Q("1.30")
    clean = max(exp_poly(n*p, 6) for p in (LOW, HIGH))
    if n*LOW > 1:
        slack = high**5*(5*HIGH+10*(high-1)/n)/20
        alternate = []
        for p in (LOW, HIGH):
            x = n*p
            poisson = exp_poly(x, 6)+x**5*(1-x)/20
            exact = binomial(n, p, 6)+6*comb(n, 5)*p**5*(1-(n-5)*p)
            assert exact <= poisson+slack
            alternate.append(poisson+slack)
        clean = min(clean, max(alternate))
    debit = EPS*(high**3/3+Q(2, 45)*(16*high**5+15*high**4))
    cap = clean+2*(debit+RISK*n/W)
    assert 0 < cap < 1
    for p in (LOW, HIGH):
        assert binomial(n, p, 6) <= exp_poly(n*p, 6)
    return cap


def error_interval(bias, t):
    # Use the floating root only to propose endpoints. Certify both exactly.
    denominator = 10**9
    lower = Q(int(-expm1(log(float(bias))/(1 << t))*denominator/2), denominator)
    upper = lower+Q(1, denominator)
    assert (1-2*upper)**(1 << t) <= bias <= (1-2*lower)**(1 << t)
    return lower, upper


def bound(n, degree, repeated):
    t = degree+1
    distinct = t-2 if repeated else t
    size = slice_count(n, distinct) << t
    cap = bias_cap(size)
    return size, cap, error_interval(cap, t)


def prices():
    full = 1 << 21
    for sizes in (schedule(6_000_000), [full, full, full//2, full//2]):
        n = sizes[0]
        margin = floor_for(sizes, "exact")-Q(1, 2)
        print("Slots, first, margin, divided", sum(sizes), n, float(margin), float(margin/23))
        for repeated in (False, True):
            limits = (margin, margin/23)
            first = 2 if repeated else 0
            bounds = {d: bound(n, d, repeated) for d in range(first, 12)}
            for threshold in limits:
                d = max(d for d, (_, _, (lo, _)) in bounds.items() if lo > threshold)
                size, cap, (lo, _) = bounds[d]
                assert bounds[d+1][2][1] < threshold
                print("Repeated, cutoff, expanded slots, bias, error, next upper",
                      repeated, d, size, float(cap), float(lo), float(bounds[d+1][2][1]))
            for d in ((8, 10) if repeated else (8,)):
                errors = [bound(size, d, repeated)[2][0] for size in sizes]
                print("Joint all-block error floor", repeated, d, float(1-prod(1-e for e in errors)))


def count_terms():
    # The raw matrix has an identity minor larger than 2^(1,340,000-28).
    side_bits = 22*((INDEX_BITS//22+1)//2)
    cutoff = 120_000
    assert 3*side_bits < cutoff*2**11
    assert 11*cutoff+1 < 1_339_971
    degree = 2*(cutoff+1)
    # The inverse Gray image of the all-ones address lies in both prefixes.
    rank = sum(1 << j for j in range(0, 21, 2))
    assert gray(rank) == 2**21-1 and rank < 1_951_424
    assert 21**16 > 2**70
    exponent = 1_339_971+(factorial(21).bit_length()-1)+70*((degree-21)//16)
    assert exponent > 2_300_000
    print("Degree, full-address rank, strict term exponent", degree, rank, exponent)


if __name__ == "__main__":
    start = process_time()
    mixed_differences()
    box_controls()
    repeated_axis()
    alternate_checks()
    count_terms()
    prices()
    print("Process seconds", process_time()-start)
