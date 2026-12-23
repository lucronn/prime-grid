"""Exact row recovery from certified zeros and clipped Hasse products."""

from collections import Counter
from fractions import Fraction
from math import isqrt
from random import Random
from statistics import median
from time import process_time_ns

from prime_norm_half_lottery_euler import euler_section
from prime_norm_half_lottery_hasse import pascal
from prime_norm_half_lottery_orbits import first, second, sites
from prime_norm_half_lottery_relabel import binary_rank


def mask(n):
    return (1 << n)-1


def width(n):
    return 1 << (n-1).bit_length()


def progression(n, first_index, step):
    if first_index >= n:
        return 0
    count = (n-1-first_index)//step+1
    return (mask(step*count)//mask(step)) << first_index


def anchors(n, a, prime=5):
    """a indexes the unique square multiple modulo prime squared."""
    return progression(n, a % prime, prime) ^ progression(n, a, prime**2)


def capacity(known, size):
    """First dependent column of the lower binary Pascal matrix on known rows."""
    result = 0
    while size > 1:
        size //= 2
        low = known & mask(size)
        high = known >> size
        if low | high == mask(size):
            result += size
            known = low & high
        else:
            known = low | high
    return result+known


def interpolate(known, values, size, order):
    """Extend consistent known values to a Newton word of degree below order."""
    if not order:
        return 0
    if order == size:
        return values
    half = size//2
    low, high = known & mask(half), known >> half
    left, right = values & low, (values >> half) & high
    if order <= half:
        base = interpolate(low | high, left | right, half, order)
        return base | (base << half)
    shared = low & high
    delta = interpolate(shared, (left ^ right) & shared, half, order-half)
    base = left | ((right ^ delta) & high & ~low)
    return base | ((base ^ delta) << half)


def multiply(word, exponent, length):
    """Multiply by (1+X)^exponent below degree length in characteristic two."""
    while exponent:
        step = exponent & -exponent
        word ^= (word << step) & mask(length)
        exponent -= step
    return word & mask(length)


def differences(word, n, order):
    return multiply(word, order, n) >> order


def recover(data, known, n, order):
    size = width(n)
    particular = multiply(data << order, size-order, n)
    correction = interpolate(known, particular & known, size, order)
    return (particular ^ correction) & mask(n)


def missing_word(known, n, order):
    """Witness at the first failed order, normalized to a unit leading term."""
    size = width(n)
    column = multiply(1 << order, size-1-order, size)
    correction = interpolate(known, column & known, size, order)
    return (column ^ correction) & mask(n)


def select(support, size):
    """Choose a square submatrix of the upper Pascal measurement matrix."""
    if not support or support == mask(size):
        return support
    half = size//2
    low, high = support & mask(half), support >> half
    return select(low | high, half) | (select(low & high, half) << half)


def read_selected(support, data, size):
    if not support:
        return 0
    if support == mask(size):
        return pascal(data, size)
    half = size//2
    low, high = support & mask(half), support >> half
    folded = read_selected(low | high, data & mask(half), half)
    single = folded & high & ~low
    paired = low & high
    upper_data = ((data >> half) ^ pascal(single, half)) & select(paired, half)
    upper = single ^ read_selected(paired, upper_data, half)
    return (folded ^ upper) | (upper << half)


def short_words():
    stats = Counter()
    for n in range(1, 9):
        size = width(n)
        columns = [sum(1 << i for i in range(n) if j & i == j) for j in range(n)]
        for known in range(1 << n):
            order = capacity(known, size)
            assert binary_rank([v & known for v in columns[:order]]) == order
            if order < n:
                assert binary_rank([v & known for v in columns[:order+1]]) == order
                word = missing_word(known, n, order)
                assert word and not word & known and not differences(word, n, order+1)
            support = mask(n) ^ known
            chosen = select(support, size)
            assert chosen.bit_count() == support.bit_count()
            stats["masks"] += 1
            word = support
            while True:
                data = differences(word, n, order)
                assert recover(data, known, n, order) == word
                assert read_selected(support, pascal(word, size) & chosen, size) == word
                stats["words"] += 1
                if not word:
                    break
                word = (word-1) & support
    print("exact controls", dict(stats))


def physical_rows():
    n = 32767
    size = n+1
    rng = Random(190)
    orders, padded, weights = Counter(), Counter(), Counter()
    extra = Counter()
    elevens = [anchors(n, b, 11) for b in range(121)]
    for a in range(25):
        known = anchors(n, a)
        order = capacity(known, size)
        assert order == 3768+int(5 <= a <= 11)
        orders[order] += 1
        support = mask(n) ^ known
        word = rng.getrandbits(n) & support
        data = differences(word, n, order)
        assert recover(data, known, n, order) == word
        witness = missing_word(known, n, order)
        assert witness and not witness & known and differences(witness, n, order+1) == 0
        single = witness & -witness
        assert differences(single, n, order+1) == differences(witness ^ single, n, order+1)
        weights[witness.bit_count()] += 1
        pair = support & (support >> (size//2))
        one = pair & -pair
        two = one << (size//2)
        assert one and differences(one ^ two, n, size//2) == 0
        assert differences(one ^ two, n, size//2-1)
        full = known | (1 << n)
        limit = capacity(full, size)
        padded[limit] += 1
        observed = pascal(word, size) & mask(size-limit)
        guess = pascal(observed, size)
        assert guess ^ interpolate(full, guess & full, size, limit) == word
        if a in (0, 5, 12, 24):
            chosen = select(support, size)
            assert chosen.bit_count() == support.bit_count()
            assert read_selected(support, pascal(word, size) & chosen, size) == word
        for more in elevens:
            extra[capacity(known | more, size)] += 1
    print("orders", dict(orders), "padded", dict(padded), "null weights", dict(weights))
    print("five and eleven", sum(extra.values()), "range", min(extra), max(extra),
          "counts at ends", extra[min(extra)], extra[max(extra)])
    times = []
    for _ in range(3):
        start = process_time_ns()
        known = anchors(n, a)
        result = recover(data, known, n, capacity(known, size))
        times.append(round((process_time_ns()-start)/1e3, 3))
        assert result == word
    print("decoder microseconds", median(times), times)


def unary(limit):
    radius = isqrt(limit)+1
    xs, ys = [], []
    for i in range(-radius, radius+1):
        for branch in (0, 1):
            value = first(i, branch)
            if value <= limit:
                xs.append(value)
        if second(i) <= limit:
            ys.append(second(i))
    return xs, ys


def rectangles(xs, ys, start, last, chunks):
    span = (last+chunks)//chunks
    for lo in range(0, last+1, span):
        hi = min(last, lo+span-1)
        yield [x for x in xs if lo <= x <= hi], [y for y in ys if start-hi <= y <= last-lo]


def product(left, right, modulus, length):
    """Multiply the two Hasse prefixes with literal binary shifts at small sizes."""
    a = b = 0
    for x in left:
        a ^= 1 << (x % modulus)
    for y in right:
        b ^= 1 << (y % modulus)
    a = pascal(a, modulus) & mask(length)
    b = pascal(b, modulus) & mask(length)
    out = 0
    while b:
        bit = b & -b
        out ^= a << (bit.bit_length()-1)
        b ^= bit
    return out & mask(length)


def cyclic_recovery(pieces, q, step, start, last, span, row, stats):
    """Decode the entire aliased slice using anchors only inside its safe band."""
    low, high = (0, 2*last) if len(pieces) == 1 else (start-span+1, last+span-1)
    size = q//step
    residue = start % step
    known = 0
    for target in range(high-q+1, low+q):
        if target % step != residue:
            continue
        label = 96*target+31
        if label % 5 == 0 and label % 25:
            known |= 1 << ((target//step) % size)
    order = capacity(known, size)
    length = q-order*step
    observed = 0
    for left, right in pieces:
        observed ^= product(left, right, q, length)
    guess = pascal(observed, q)
    sliced = sum(((guess >> (residue+i*step)) & 1) << i for i in range(size))
    answer = sliced ^ interpolate(known, sliced & known, size, order)
    direct = 0
    for left, right in pieces:
        for x in left:
            for y in right:
                if (x+y) % step == residue:
                    direct ^= 1 << (((x+y) % q)//step)
    assert answer == direct
    stats["cyclic positions"] += size
    for target in range(start, last+1, step):
        bit = (answer >> (target//step % size)) & 1
        assert bit == (row >> ((target-start)//step)) & 1
    stats["cyclic slices"] += 1
    stats["extra orders"] += order


def row_trial(n, step, start, modulus, stats):
    last = start+step*(n-1)
    a = -(96*start+31)*pow(96*step, -1, 25) % 25
    known = anchors(n, a)
    order = capacity(known, width(n))
    xs, ys = unary(last)
    euler = euler_section(last)
    row = 0
    for i in range(n):
        target = start+i*step
        bit = len(list(sites(target))) % 2
        assert bit == (euler >> target) & 1
        row |= bit << i
        label = 96*target+31
        stats["sites tested"] += 1
        stats["odd at 25"] += int(label % 25 == 0 and bit)
    assert row & known == 0
    expected = differences(row, n, order)
    top = multiply(1 << (last-order*step), order*step, last+1)
    assert binary_rank([top >> j for j in range(last+1)]) == last+1
    stats["dense ranks"] += 1
    for chunks, q in ((1, modulus), (2, modulus//2)):
        length = q-order*step
        prefix = 0
        pieces = list(rectangles(xs, ys, start, last, chunks))
        for left, right in pieces:
            prefix ^= product(left, right, q, length)
        shifted = pascal(prefix << (order*step), q)
        data = sum(((shifted >> ((start+(i+order)*step) % q)) & 1) << i for i in range(n-order))
        assert data == expected
        assert recover(data, known, n, order) == row
        stats["rows recovered"] += 1
        cyclic_recovery(pieces, q, step, start, last, (last+chunks)//chunks, row, stats)
    folded = pascal(product(xs, ys, modulus//2, modulus//2), modulus//2)
    wrong = sum(((folded >> ((start+i*step) % (modulus//2))) & 1) << i for i in range(n))
    stats["alias changes"] += (row ^ wrong).bit_count()
    stats["bad alias rows"] += int(row != wrong)


def clipped_tests():
    stats = Counter()
    for n in (15, 31):
        for step in (1, 2, 4, 8):
            modulus = 8*(n+1)*step
            for offset in range(25):
                start = 5*(n+1)*step+offset
                last = start+(n-1)*step
                if last >= modulus or (last+2)//2+(n-1)*step > modulus//2:
                    continue
                row_trial(n, step, start, modulus, stats)
    print("clipped products", dict(stats))


def physical_products():
    n = 32767
    start = 401408
    last = start+n-1
    for chunks in (1, 2):
        q = (1 << 19)//chunks
        if chunks == 1:
            low, high = 2*last-q+1, q
        else:
            # Two common chunks have span (217087+1/16) F.
            low, high = last+217088-q, start-217087+q
        assert low <= start and last < high
        capacities = Counter()
        combined = Counter()
        extra = [anchors(high-low, b, 11) for b in range(121)]
        for a in range(25):
            # Translating the slot origin preserves every binary Newton degree.
            known = anchors(high-low, a)
            order = capacity(known, width(high-low))
            capacities[order] += 1
            for more in extra:
                combined[capacity(known | more, width(high-low))] += 1
        print("physical", chunks, "safe", low, high-1, "capacity", dict(capacities),
              "five and eleven", min(combined), max(combined),
              "prefix units", chunks*(q-min(capacities)), chunks*(q-min(combined)))


def sparse():
    n = 32767
    minimum = Fraction("1.30288e-8")
    maximum = Fraction("1.30289e-8")
    false = Fraction("1.259e-9")
    pairs = Fraction("6.532e-6")
    for bits in (221461780, 166096762):
        depth = bits//2-110
        # Round log(2) down to bound the pair sum from above.
        upper = n*(n-1)*18*(1+Fraction(1, 1 << 190))*Fraction("1.12")
        assert upper/(depth*Fraction(".69314718"))**2 < pairs
    for order in (3768, 3769, 3837, 5244):
        ratios = []
        for loss in (order, 2*order):
            lower = (n-loss)*minimum-pairs-n*false
            ratios.append(float(lower/(n*(maximum+false))))
        print("sparse", order, "taps", 1 << order.bit_count(), "ratios", ratios)


def disjoint():
    stats = Counter()
    for power in range(10, 17):
        step = 1 << power
        limit = 16*step
        for terms in unary(limit):
            stats["unary terms"] += len(terms)
            assert len({v % step for v in terms}) == len(terms)
            for order in (1, 3, 5, 12):
                taps = [j for j in range(order+1) if j & order == j]
                shifted = {v+j*step for v in terms for j in taps}
                assert len(shifted) == len(terms)*len(taps)
                stats["shifted terms"] += len(shifted)
    print("disjoint", dict(stats))


if __name__ == "__main__":
    short_words()
    physical_rows()
    clipped_tests()
    physical_products()
    sparse()
    disjoint()
