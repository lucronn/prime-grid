"""One periodic component of the cyclic prime signal via signed floor differences."""
from itertools import combinations
from math import gcd, prod
from random import Random
from time import process_time

from flint import ctx, fmpz
import numpy as np
from grid_circle_cyclic import (EXP, FIELD, GEN, GROUPS, LENGTH, ORDER, PERIOD, PREFIX,
                                Q, RESIDUE, SIZE, Words, floor_sum, full_width, packed,
                                prefixes)
from grid_circle_tracks import weighted_row
from proth_eta import position


def divisible(n, a, b, base, period, weight=GEN):
    """Count floor((a*i+b)/base)=0 mod period and sum weight**i at those indices."""
    assert n > 0 and base > 0 and period > 0
    m = base*period
    a %= m
    b %= m
    count = floor_sum(n, a, b, m)-floor_sum(n, a, b-base, m)
    if not count:
        return 0, FIELD.zero()
    if weight == FIELD.one():
        return count, FIELD(count % 2)
    if count == n:
        return count, (1+weight**n)/(1+weight)
    # ΔF is the difference of two mechanical words, allowing a negative intercept.
    words = Words()
    upper = words.steps(n-1, a, b, m)
    lower = words.steps(n-1, a, (b-base) % m, m)
    blocks = [(weight, FIELD.zero()), (weight, FIELD.one())]
    for left, right in words.nodes[2:]:
        left_power, left_sum = blocks[left]
        right_power, right_sum = blocks[right]
        blocks.append((left_power*right_power, left_sum+left_power*right_sum))
    change = blocks[upper][1]+blocks[lower][1]
    first = int(b < base)
    last = int((a*(n-1)+b) % m < base)
    return count, (first+weight*change+last*weight**n)/(1+weight)


def component(n, period, m, start, step, base, offset, slope):
    """One congruence on an affine sequence minus Q*M times the wrap count."""
    assert gcd(period, Q) == 1
    common = gcd(period, m)
    divisor = gcd(common, step)
    if start % divisor:
        return 0, FIELD.zero()
    spacing = common//divisor
    first = (-start//divisor*pow(step//divisor, -1, spacing)) % spacing
    if first >= n:
        return 0, FIELD.zero()
    length = (n-1-first)//spacing+1
    reduced = period//common
    inverse = pow(Q*(m//common), -1, reduced)
    x = (start+step*first)//common*inverse % reduced
    y = step*spacing//common*inverse % reduced
    a = spacing*slope-base*y
    b = offset+first*slope-base*x
    count, value = divisible(length, a, b, base, reduced, GEN**spacing)
    return count, GEN**first*value


def first_primes(a, b, primes):
    """Use inclusion-exclusion, with field addition in characteristic two."""
    counts = [0]*GROUPS
    values = [FIELD.zero() for _ in range(GROUPS)]
    for k in range(len(primes)+1):
        for factors in combinations(primes, k):
            d = prod(factors)
            m = (pow(2, EXP, d)-1) % d
            unit = pow(2, EXP-PREFIX, d)
            for g in range(GROUPS):
                intercept = a+g*SIZE*b
                count, tag = component(SIZE, d, m, RESIDUE+Q*(m+intercept*unit),
                                       Q*b*unit, 1 << PREFIX, intercept, b)
                counts[g] += (-1)**k*count
                values[g] += tag
    return counts, list(map(packed, values))


def controls():
    rng = Random(2141)
    powers = [GEN**j for j in range(512)]
    shared = 0
    for _ in range(2048):
        n = rng.randrange(1, 513)
        d = rng.choice((1, 7, 11, 13, 17, 49, 77, 119, 169, 1001))
        m = rng.randrange(2, 1024)
        if gcd(m, d) > 1:
            shared += 1
        a, b = rng.randrange(m), rng.randrange(m)
        got = component(n, d, m, RESIDUE+Q*(m+a), Q*b, m, a, b)
        hits = [i for i in range(n) if (RESIDUE+Q*(m+(a+b*i) % m)) % d == 0]
        assert got == (len(hits), sum((powers[i] for i in hits), FIELD.zero()))
    print("Literal periodic comparisons, including shared factors", 2048, shared)

    # On small rows the entire mark is the XOR of the positive divisor components
    # indexed by d=1 mod 3. The direct reference uses positive square coordinates.
    m = 127
    sums, _ = weighted_row(2*m-1)
    limit = RESIDUE+Q*(2*m-1)
    for a, b in ((27, 34), (3, 0), (69, 17), (9, 111)):
        n = 87
        result = FIELD.zero()
        for d in range(1, limit+1, 3):
            if gcd(d, Q) == 1:
                _, tag = component(n, d, m, RESIDUE+Q*(m+a), Q*b, m, a, b)
                result += tag
        hits = [i for i in range(n) if sums[m+(a+b*i) % m] % 2]
        assert result == sum((powers[i] for i in hits), FIELD.zero())
        print("Complete mark sum, start, step, marked, field word", a, b, len(hits), packed(result))


def tiled_reference(a, b, moduli):
    """Independent 2D grid join. A row and column contribute at most one extra wrap."""
    width = 8192
    assert LENGTH % width == 0
    rows = np.arange(0, LENGTH, width, dtype=np.int64)
    cols = np.arange(width, dtype=np.int64)
    radix = 1 << PREFIX
    row_parts = [divmod(a+b*i, radix) for i in rows.tolist()]
    col_parts = [divmod(b*i, radix) for i in cols.tolist()]
    row_wraps = np.array([q for q, _ in row_parts], np.int64)
    col_wraps = np.array([q for q, _ in col_parts], np.int64)
    matches = []
    for d in moduli:
        assert 2*LENGTH*d < 1 << 63
        m = (pow(fmpz(2), EXP, d)-1) % d
        unit = pow(fmpz(2), EXP-PREFIX, d)
        initial = int((RESIDUE+Q*(m+a*unit)) % d)
        step = int((Q*b*unit) % d)
        wrap = int(Q*m % d)
        x = (initial+rows*step-row_wraps*wrap) % d
        y = (cols*step-col_wraps*wrap) % d
        order = np.argsort(y)
        sorted_y = y[order]
        for carry in (0, 1):
            target = (carry*wrap-x) % d
            locations = np.searchsorted(sorted_y, target)
            possible = sorted_y[locations % width] == target
            for j in np.flatnonzero(possible):
                pos = locations[j]
                while pos < width and sorted_y[pos] == target[j]:
                    k = int(order[pos])
                    if (row_parts[j][1]+col_parts[k][1] >= radix) == carry:
                        matches.append((d, int(rows[j])+k))
                    pos += 1
    return matches


def large_components(a, b):
    """Evaluate a disjoint band of 1,024 terms of the actual parity expansion."""
    start_time = process_time()
    selected = []
    d = 17_873_999_521
    while len(selected) < 1024:
        d += 6
        if fmpz(d).is_prime():
            selected.append(d)
    assert all(d % 6 == 1 for d in selected)
    total = FIELD.zero()
    found = []
    for d in selected:
        m = (pow(2, EXP, d)-1) % d
        unit = pow(2, EXP-PREFIX, d)
        start = RESIDUE+Q*(m+a*unit)
        step = Q*b*unit
        count, tag = component(LENGTH, d, m, start, step, 1 << PREFIX, a, b)
        total += tag
        if count:
            assert count == 1
            found.append((d, tag))
    elapsed = process_time()-start_time
    assert len(found) == 5 and selected[-1] == 17_874_047_743
    print("Large components, final modulus, nonempty, word, CPU", len(selected),
          selected[-1], len(found), packed(total), elapsed)

    def check(i, modulus):
        # Use the original affine expression and an exact independent power.
        top = a+i*b
        k = top >> PREFIX
        power = pow(fmpz(2), EXP-PREFIX, modulus)
        value = RESIDUE+Q*((1-k)*((power << PREFIX)-1)+top*power)
        return int(value % modulus)

    hits = []
    for d, tag in found:
        residue = position(tag) % ORDER
        candidates = range(residue, LENGTH, ORDER)
        i, = [i for i in candidates if check(i, d) == 0]
        assert GEN**i == tag
        hits.append(i)
        print("Prime, position, gcd with 1001", d, i, gcd(check(i, PERIOD), PERIOD))
    assert len(set(hits)) == 5 and sum(gcd(check(i, PERIOD), PERIOD) == 1 for i in hits) == 4
    start_time = process_time()
    pairs = tiled_reference(a, b, selected)
    assert pairs == [(d, i) for (d, _), i in zip(found, hits, strict=True)]
    print("Independent tiled grid join, matches, CPU", len(pairs), process_time()-start_time)


def trial():
    a, b = prefixes()
    counts, tags = full_width()
    t0 = process_time()
    aggregate = first_primes(a, b, (7, 11, 13))
    elapsed = process_time()-t0
    assert (counts, tags) == aggregate
    print("Matched all bucket counts and tags via individual components, CPU", elapsed)
    large_components(a, b)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    controls()
    trial()
