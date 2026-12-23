"""Spatial ranks for base-B words under tripling, checked on small integers."""

from itertools import product
from math import gcd

import numpy as np


def binary_rank(rows, columns):
    """Eliminate the literal permutation entries over the binary field."""
    vectors = {}
    for row, column in zip(rows, columns, strict=True):
        i = int(row)
        vectors[i] = vectors.get(i, 0) ^ (1 << int(column))
    pivots = {}
    for value in vectors.values():
        while value:
            pivot = value.bit_length()
            if pivot not in pivots:
                pivots[pivot] = value
                break
            value ^= pivots[pivot]
    return len(pivots)


def shortest(multiplier, size):
    n = size*size + 1
    u = np.arange(1, size+1, dtype=np.int64)
    v = multiplier*u % n
    return int(np.maximum(u, np.minimum(v, n-v)).min())


def paired():
    cases = eliminated = ratios = round_errors = 0
    for size in range(2, 33):
        n = size*size + 1
        x = np.arange(1, n)
        a = (x-1) % size + 1
        b = (x-1) // size
        ranks = {}
        for multiplier in range(1, n):
            if gcd(multiplier, n) != 1:
                continue
            y = multiplier*x % n
            c = (y-1) % size + 1
            d = (y-1) // size
            common = (multiplier*a-c) % n
            assert np.array_equal(common, size*(d-multiplier*b) % n)
            rank = np.count_nonzero(np.bincount(common))
            left = (multiplier*a-b-1) % n
            right = size*(a-1-multiplier*b) % n
            assert rank == np.count_nonzero(np.bincount(left, minlength=n)
                                            * np.bincount(right, minlength=n))
            if size <= 12:
                assert rank == binary_rank((a-1)*size+c-1, b*size+d)
                eliminated += 1
            height = shortest(multiplier, size)
            width = (size + height-1)//height
            assert rank * width**2 >= size**2
            if rank < height**2:
                round_errors += 1
            if size == 8 and multiplier == 18:
                assert (height, rank) == (7, 48)
            ranks[multiplier] = rank
            cases += 1
        for m in range(1, size+1):
            for denominator in range(1, size//m + 1):
                if gcd(m, denominator) != 1 or gcd(m*denominator, n) != 1:
                    continue
                multiplier = m * pow(denominator, -1, n) % n
                assert ranks[multiplier] == (m+denominator-1)**2
                ratios += 1
    print("Paired multipliers, eliminations, ratios, failed rounding", cases, eliminated,
          ratios, round_errors)


def rotations():
    count = 0
    for base, length in product((2, 4, 8, 10), (4, 8)):
        cutoff = base**(length//4)
        size = cutoff**2
        n = size**2 + 1
        power = 3
        while power < size:
            if power > cutoff:
                for rotation in range(2*length):
                    multiplier = power * pow(base, rotation, n) % n
                    assert shortest(multiplier, size) > cutoff
                    count += 1
            power *= 3
    print("Rotated height checks", count)


def digits_by_subset(base, length):
    words = np.arange(base**length, dtype=np.int32)
    values = [np.zeros_like(words)]
    for i in range(length):
        radix = base**i
        digit = words // radix % base * radix
        values += [v+digit for v in values]
    return np.asarray(values)


def window_counts(length, width):
    windows = [sum(1 << ((j+i) % length) for i in range(width)) for j in range(length)]
    return np.array([[(s & w).bit_count() for w in windows] for s in range(1 << length)])


def window_ranks():
    checked = minors = 0
    for base, length in ((2, 4), (2, 8), (4, 4)):
        words = digits_by_subset(base, length)
        n = base**length + 1
        exponent = 1
        while 3**exponent < base**(length//2):
            m = 3**exponent
            exponent += 1
            if m < base:
                continue
            t = max(i for i in range(length) if base**i <= m)
            y = ((words[-1]+1)*m % n)-1
            outputs = words[:, y]
            counts = window_counts(length, t)
            for s, left in enumerate(words):
                if not length <= 3*s.bit_count() <= 2*length:
                    continue
                # Each distinct nonempty residue rectangle adds one to rank.
                keys = np.sort((m*left - outputs) % n, axis=1)
                ranks = 1 + np.count_nonzero(keys[:, 1:] != keys[:, :-1], axis=1)
                if base**length <= 16:
                    for out, rank in enumerate(ranks):
                        rows = left + (n-1)*outputs[out]
                        cols = (words[-1]-left) + (n-1)*(y-outputs[out])
                        assert rank == binary_rank(rows, cols)
                        minors += 1
                discrepancy = int(counts[s].max()-counts[s].min())
                assert ranks.min() >= base**(discrepancy//2)
                checked += len(ranks)
            for h in range(1, length//2+1):
                varied = np.arange(base**h)
                image = m*(varied+1)-1
                assert image.max() < base**length
                assert len(np.unique(image % base**h)) == base**h
                assert len(np.unique(image // base**t)) == base**h
    print("Arbitrary cuts, literal eliminations", checked, minors)


def separation(base, multiplier):
    """Input change at p−1 which affects the digit at p."""
    second = multiplier // base % base
    return base-1 if second in (0, base-1) else 1


def digit_channels():
    checks = bad = 0
    old_failures = []
    for base in range(4, 129, 2):
        for m in range(1, base**2):
            if gcd(m, base) != 1:
                continue
            digit = separation(base, m)
            if (m*digit+base//2+1)//base % base == 0:
                old_failures.append((base, m))
            for carry in (base//2-1, base//2):
                assert (m*digit+carry)//base % base != 0
                bad += (m+carry)//base % base == 0
                checks += 1
    assert bad
    assert old_failures == [(4, 15)]
    print("Local channel tests, wrong pair failures", checks, bad)


def channels(base, length, m, t, source, target):
    # Position zero is the least significant digit.
    top = length-t-1
    width = base**(t+1)
    guard = (width*(base//2-1)+m-1)//m
    assert 0 <= guard < width
    assert base//2-1 <= m*guard//width <= (m*guard+m-1)//width <= base//2
    constant = 0
    terms = []
    limit = t+2
    for p in range(t+2, top):
        if p < limit or source[p-1] == source[p]:
            continue
        if source[p] != target[p]:
            terms.append(base**p)
        else:
            constant += guard*base**(p-t-2)
            terms.append(separation(base, m)*base**(p-1))
        limit = p+t+3
    return constant, terms


def project(word, base, subset):
    selected = 0
    for i, take in enumerate(subset):
        if take:
            selected += word // base**i % base * base**i
    return selected


def check_minor(base, length, m, start, terms, source, target):
    n = base**length + 1
    rows = []
    cols = []
    for bits in range(1 << len(terms)):
        word = start + sum(d for j, d in enumerate(terms) if bits >> j & 1)
        image = m*(word+1)-1
        assert 0 <= image < n-1
        x = project(word, base, source)
        y = project(image, base, target)
        rows.append((x, y))
        cols.append((word-x, image-y))
        # The complementary digit rotation must commute with multiplication.
        for original in (word, image):
            lead, tail = divmod(original, base**(length-1))
            assert base*tail+base-1-lead == (base*(original+1) % n)-1
    for i, (x, y) in enumerate(rows):
        for j, (other, output) in enumerate(cols):
            hit = m*(x+other+1) % n == y+output+1
            assert hit == (i == j)
    return len(rows)**2


def word_channels():
    length = 32
    cases = entries = largest = 0
    for base in (4, 8, 10):
        m = 3
        while m < base**5:
            if m >= base:
                t = max(i for i in range(5) if base**i <= m)
                for run in (1, 2, length//2):
                    source = [i//run % 2 for i in range(length)]
                    for offset in range(4):
                        target = source[offset:]+source[:offset]
                        start, terms = channels(base, length, m, t, source, target)
                        entries += check_minor(base, length, m, start, terms, source, target)
                        largest = max(largest, len(terms))
                        cases += 1
            m *= 3
    print("Channel cases, literal minor entries, largest bit count", cases, entries, largest)


def good_context(base, m, t, guard, low):
    # Incoming carries range from first to first+1 at most.
    first = (m * guard) // base**(t+1)
    residue = (first + m*low) % base
    quotient = (m//2) % base
    if quotient == 0:
        return (residue >= base//2) & (residue < base-1)
    if quotient == base-1:
        return residue < base//2-1
    return np.ones_like(residue, dtype=bool)


def context_counts():
    cases = checks = 0
    for base in range(4, 33, 2):
        if base % 3 == 0:
            continue
        m = 3
        while m < base**3:
            if m >= base:
                t = 1 if m < base**2 else 2
                width = base**(t+1)
                guard = np.arange(width, dtype=np.int64)
                initial = guard*m // width
                for low in range(base//2):
                    good = good_context(base, m, t, guard, low)
                    lower = (m//base-1) * ((base//2-1)*width-m)
                    assert int(good.sum())*m >= lower
                    for carry in (initial, initial+1):
                        first = (m*low + carry)//base
                        second = (m*(low+base//2) + carry)//base
                        assert np.all((first[good]-second[good]) % base)
                    checks += width
                cases += 1
            m *= 3
    print("Mask channel multipliers, contexts", cases, checks)


def masked_minors():
    base, length, m, t = 4, 8, 9, 1
    n = base**length + 1
    free = base**(length-t-2)
    words = np.arange(n-1)
    upper = words // free
    wrap = (m*(upper*free+1)//n) != (m*((upper+1)*free)//n)
    assert 0 < wrap.sum()*base <= n-1
    image = m*(words+1) % n - 1
    masks = [words < n//(6*length), words % 5 == 1, image % 7 == 0, words < n]
    tests = pairs = 0
    for p in (3, 4):
        for j in (p-1, p):
            place = base**j
            low = words // place % base
            selected = (low < base//2) & ~wrap
            if j < p:
                guard = words // base**(p-t-2) % base**(t+1)
                selected &= good_context(base, m, t, guard, low)
            lhs = words[selected]
            rhs = lhs + (base//2)*place
            assert np.all(image[lhs] // base**p % base != image[rhs] // base**p % base)
            pairs += len(lhs)
            for direction in (0, 1):
                # Assign x_j and y_p to opposite sides. All other digits can
                # vary across crossed entries, including output digits below p.
                source = [(i+j+direction) % 2 for i in range(length)]
                target = [(i+p+1+direction) % 2 for i in range(length)]
                key = np.zeros_like(words)
                for i in range(length):
                    pos = base**i
                    key += pos*(m*source[i]*(words//pos % base)
                                - target[i]*(image//pos % base))
                key %= n
                assert np.all(key[lhs] != key[rhs])
                for mask in masks:
                    count = np.count_nonzero(np.bincount(key[mask], minlength=n))
                    double = np.count_nonzero(mask[lhs] & mask[rhs])
                    assert count >= (2 if double else 1)
                    tests += 1
    print("Masked tests, independent minor pairs, wrap words", tests, pairs, int(wrap.sum()))


def physical():
    length = 1 << 23
    smallest = 16*52_097_788_600
    assert smallest**26 > 2**1029
    assert 2*(length-3*26)*154 > 2*length*3*51
    floors = []
    for t in range(52, 104):
        changes = (2*length+153)//154
        channels = (changes - 2*t-3 + t+2)//(t+3)
        assert channels >= 1026
        floors.append(channels)
    print("Physical channel floor", min(floors), "paired exponent", length//2*39)
    assert smallest**19 > 2**752
    assert 112*(length-3*26) > 3*37*length
    assert 151**5 * 4 < 200**5
    assert (smallest//2-2)*(smallest**37-2)*100 > 49*smallest**38
    changes = (2*length+111)//112
    channels = min((changes-2*t-4+t+2)//(t+3) for t in range(38, 76))
    assert 2*channels > 5*(725+27)
    print("Masked channel floor", channels)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    paired()
    rotations()
    window_ranks()
    digit_channels()
    word_channels()
    context_counts()
    masked_minors()
    physical()
