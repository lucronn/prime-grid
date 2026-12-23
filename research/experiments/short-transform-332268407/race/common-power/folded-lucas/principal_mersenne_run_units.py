"""Check dyadic thresholds for Mersenne squares and their cyclic differences."""

from itertools import combinations
from time import process_time

import numpy as np

from principal_mersenne_runs import factors, lucas, prime_table


def local_powers(parts):
    """Powers whose local multiplier -1 is a nonsquare."""
    assert all(q % 8 in (1, 7) for q, _ in parts)
    return [q**i for q, e in parts if q % 8 == 7 for i in range(1, e+1)]


def direct(n, s):
    """Bin the two actual residues before taking prefix parities. Omit zero."""
    size = 1 << s
    bins = np.zeros(size, dtype=np.int64)
    end = n//2 + 1
    block = 1 << 16
    assert n < 1 << 24
    for start in range(1, end, block):
        x = np.arange(start, min(end, start+block), dtype=np.int64)
        y = x*x % n
        y = y[y != 0]
        for residue in (y, n-y):
            bins += np.bincount(size*residue//n, minlength=size)
    assert not bins.sum() % 2
    return np.insert(np.cumsum(bins) & 1, 0, 0)


def kernel(s, base):
    """The lift after one lap differs by 2^s, so the difference word has odd weight."""
    size = 1 << s
    length = size // (4 if base == 5 else 8)
    points = []
    delta = 0
    h = 1
    for i in range(length):
        points.append(h % size)
        after = h*base % (2*size)
        delta |= ((after ^ h) >> s) << i
        h = after
    assert h == size + 1 and delta.bit_count() % 2
    return points, delta


def rotate(word, shift, length):
    return (word >> shift) | ((word & ((1 << shift)-1)) << (length-shift))


def order_at_one(word, length):
    """Multiplicity of X+1 by folding the two halves in characteristic two."""
    assert word and word.bit_length() <= length
    order = 0
    while length > 1:
        length //= 2
        high = word >> length
        low = word & ((1 << length)-1)
        if low == high:
            order += length
            word = high
        else:
            word = low ^ high
    return order


def check_split(active, errors, length):
    """Bound the proportion rejected at the first differing binary place."""
    assert len(active) >= 2 and len(active) % 2 == 0
    differences = [z-active[0] for z in active[1:]]
    step = min(d & -d for d in differences)
    assert step >= 8
    if sum(d // step for d in differences) % 2:
        assert 2*step*min(errors, length-errors) >= (step-len(active))*length
    if len(active) == 2:
        assert 8*min(errors, length-errors) >= 3*length


def check_transform(s, powers, base, literal=None):
    """Compute errors both by actual thresholds and by translating a common word."""
    size = 1 << s
    points, delta = kernel(s, base)
    length = len(points)
    index = {value: i for i, h in enumerate(points) for value in (h, size-h)}
    assert len(index) == 2*length
    classes = predicted = 0
    for z in powers + [-1]:
        k = index[z % size]
        classes ^= 1 << k
        predicted ^= rotate(delta, k, length)

    errors = 0
    for i, h in enumerate(points):
        actual = sum((h*z) >> s for z in powers) & 1
        if literal is not None:
            assert actual == literal[h]
        errors |= (actual ^ 1) << i
    measured = errors ^ rotate(errors, 1, length)
    assert measured == predicted and bool(measured) == bool(classes)
    if classes:
        order = order_at_one(classes, length)
        assert order_at_one(measured, length) == order
        assert measured.bit_count() >= 1 << order.bit_count()
        assert (length-order)*classes.bit_count() >= length
    if base == 5 and classes:
        active = [z for i, z in enumerate(points) if (classes >> i) & 1]
        assert all(z % 8 == 1 for z in active)
        check_split(active, errors.bit_count(), length)
    return classes, errors.bit_count(), measured.bit_count()


def controls():
    small = (11, 13, 17, 19, 21, 23)
    extras = (7**3, 7**5, 7**2*23, 7**4*23, 7**3*31**2)
    direct_cases = [((1 << p)-1, (p+3)//4) for p in small]
    direct_cases.extend((n, 6) for n in extras)
    thresholds = 0
    for n, s in direct_cases:
        powers = local_powers(factors(n))
        literal = direct(n, s)
        for h in range(1, 1 << s):
            assert literal[h] == sum((h*z) >> s for z in powers) % 2
            thresholds += 1
        for base in (5, 9):
            classes, _, _ = check_transform(s, powers, base, literal)
            if n == 2047:
                assert not classes  # The exceptional p=11 has a proper divisor -1 mod 8.
    print("literal moduli, interior thresholds", len(direct_cases), thresholds)

    prime_count = composite_count = transforms = 0
    for p in prime_table(127):
        if p < 13:
            continue
        n = (1 << p) - 1
        parts = factors(n)
        s = (p+3)//4
        size = 1 << s
        powers = local_powers(parts)
        prime = lucas(p)
        assert len(powers) % 2 == 1
        assert len(powers)*((2*p+1).bit_length()-1) < p
        if prime:
            assert powers == [n]
            prime_count += 1
        else:
            assert all(z % size not in (1, size-1) for z in powers)
            composite_count += 1
        if p <= 61:
            for base in (5, 9):
                classes, failed, changed = check_transform(s, powers, base)
                assert (not classes) == (not failed) == (not changed) == prime
                transforms += 1
                if not prime and base == 5:
                    print("p, length, class weight, errors, changes",
                          p, size//4, classes.bit_count(), failed, changed)
    print("prime, composite, full transforms", prime_count, composite_count, transforms)


def sparse_checks():
    """Enumerate abstract even supports containing 0 on the even shifts of base 5."""
    scanned = splits = 0
    for s in range(5, 11):
        points, delta = kernel(s, 5)
        length = len(points)
        shifts = {z: rotate(delta, i, length) for i, z in enumerate(points) if i % 2 == 0}
        if length <= 32:
            words = {z: sum(((h*z >> s) & 1) << i for i, h in enumerate(points))
                     for z in shifts}
        minima = {}
        for weight, cap in ((2, 256), (4, 256), (6, 64), (8, 32)):
            if length > cap or weight > length//2:
                continue
            minimum = length
            for terms in combinations(points[2::2], weight-1):
                image = delta
                for term in terms:
                    image ^= shifts[term]
                if length <= 32:
                    errors = words[1]
                    for term in terms:
                        errors ^= words[term]
                    assert image == errors ^ rotate(errors, 1, length)
                    check_split((1, *terms), errors.bit_count(), length)
                    splits += 1
                minimum = min(minimum, image.bit_count())
                scanned += 1
            assert minimum > 0
            minima[weight] = minimum
        print("length, minimum difference weights", length, minima)
    print("abstract supports, direct split checks", scanned, splits)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    began = process_time()
    controls()
    sparse_checks()
    print("internal CPU seconds", round(process_time()-began, 4))
