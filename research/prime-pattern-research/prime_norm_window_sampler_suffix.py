"""State and adaptive query bounds for abstract zero-index XOR streams."""

from collections import Counter
from itertools import combinations, product
from math import comb

from flint import arb, ctx


def xor(labels):
    result = 0
    for label in labels:
        result ^= label
    return result


def zeros(x, tail, q):
    return [j for j, (a, b) in enumerate(zip(x, tail), 1) if (a+b) % q == 0]


def suffixes():
    comparisons = singleton_pairs = 0
    for q, width in ((3, 4), (4, 3), (5, 3)):
        vectors = list(product(range(q), repeat=width))
        code = [v for v in vectors if sum(v) % q == 0]
        assert len(code) == q**(width-1)
        for x, y in combinations(vectors, 2):
            diff = [i for i in range(width) if x[i] != y[i]]
            # A common suffix that forces one zero versus none.
            tail = [next(t for t in range(q) if (a+t) % q and (b+t) % q)
                    for a, b in zip(x, y)]
            i = diff[0]
            tail[i] = (-x[i]) % q
            assert zeros(x, tail, q) == [i+1] and not zeros(y, tail, q)
            comparisons += 1
            if sum(x) % q == sum(y) % q == 0:
                # Both answers must be singletons with different labels.
                j = diff[1]
                tail[j] = (-y[j]) % q
                assert zeros(x, tail, q) == [i+1] and zeros(y, tail, q) == [j+1]
                singleton_pairs += 1
    # At modulus two, simultaneous complement is invisible for labels 1,2,3.
    for tail in product(range(2), repeat=3):
        assert xor(zeros((0, 0, 0), tail, 2)) == xor(zeros((1, 1, 1), tail, 2))
    print('modular pairs, singleton code pairs', comparisons, singleton_pairs)


def bitmap():
    width = 7
    all_slots = (1 << width)-1
    total = singleton = 0
    for x, y in combinations(range(1 << width), 2):
        bit = (x ^ y) & -(x ^ y)
        tail = all_slots ^ bit
        assert {all_slots ^ (x | tail), all_slots ^ (y | tail)} == {0, bit}
        total += 1
        if x.bit_count() == y.bit_count() == width//2:
            a, b = x & ~y, y & ~x
            left, right = a & -a, b & -b
            tail = all_slots ^ left ^ right
            assert all_slots ^ (x | tail) == right
            assert all_slots ^ (y | tail) == left
            singleton += 1
    assert singleton == comb(comb(width, width//2), 2)
    print('bitmap pairs, singleton antichain pairs', total, singleton)


def profiles():
    # A form indexed by a is v -> dot(a,v). Nonzero initial constants
    # are scaled so that a mark requires dot(a,v) = 1.
    tested = constant = 0
    for p, dim, width in ((3, 1, 7), (3, 2, 4), (5, 1, 5)):
        vectors = list(product(range(p), repeat=dim))
        dot = [[sum(a*b for a, b in zip(u, v)) % p for v in vectors] for u in vectors]
        supports = [[i for i, value in enumerate(row) if value == 1] for row in dot]
        for forms in product(range(len(vectors)), repeat=width):
            groups = [0]*len(vectors)
            for j, form in enumerate(forms, 1):
                groups[form] ^= j
            table = [xor(j for j, form in enumerate(forms, 1) if row[form] == 1)
                     for row in dot]
            for index in range(1, len(vectors)):
                # Summing along the selected fibers separately cancels
                # forms independent of the requested direction.
                ones = xor(table[v] for v in supports[index])
                empty = xor(table[v] for v, value in enumerate(dot[index]) if value == 0)
                assert ones ^ empty == groups[index]
            tested += 1
            if len(set(table)) == 1:
                assert not any(groups[1:])
                assert 3*len(set(forms)-{0}) <= width
                constant += 1
    print('affine profiles, constant profiles', tested, constant)


def extremal_leaf():
    """Construct a monochromatic subspace attaining the dimension bound."""
    groups = [(1, 2, 3), (4, 5, 6, 7)]
    for bits in range(3, 15, 2):
        size = 1 << bits
        for x in range(size):
            # Blockwise multiplication by t modulo t^3+t+1, then t^2+t+1.
            y = ((x & 3) << 1) ^ (3*((x >> 2) & 1))
            for k in range(3, bits, 2):
                pair = (x >> k) & 3
                y |= ((2*(pair & 1)) ^ (3*(pair >> 1))) << k
            groups.append((size+x, 2*size+y, 3*size+(x ^ y)))
        assert all(xor(group) == 0 for group in groups)
        assert sorted(j for group in groups for j in group) == list(range(1, 4*size))
    assert len(groups) == 32767//3
    print('attained monochromatic dimension at width 32767', len(groups))


def rectangles():
    # A family is represented by a bit mask on subsets. Count all disjoint
    # pairs in rectangles avoiding a unique common element.
    for size in (1, 2, 3):
        family_count = 1 << (1 << size)
        members = [[i for i in range(1 << size) if (mask >> i) & 1]
                   for mask in range(family_count)]
        histogram = Counter()
        for a, b in product(members, repeat=2):
            if any((x & y).bit_count() == 1 for x in a for y in b):
                continue
            count = sum(x & y == 0 for x in a for y in b)
            histogram[count] += 1
        assert max(histogram) == 2**size
        print('size, allowed rectangles, maximum disjoint pairs',
              size, sum(histogram.values()), max(histogram))


def physical():
    width = 2**15-1
    delta = arb(9)/3_200_000
    two = arb(2).log()
    binary_entropy = -(delta*delta.log()+(1-delta)*(1-delta).log())/two
    for q in (2, 60, 120, 3600, 7200):
        if q == 2:
            # Only the positive-hit bitmap uses this case.
            lower = (arb(2)**width-1).log()/two-width*binary_entropy
        else:
            lower = width*((1-delta)*arb(q-1).log()/two-binary_entropy
                           -(1+(q-2)*delta).log()/two)
        exact = (q**width-1).bit_length()
        bits = int(lower.ceil().unique_fmpz())
        assert bits-1 < lower < bits <= exact
        print('alphabet, exact bits/bytes, randomized bits/bytes',
              q, exact, (exact+7)//8, bits, (bits+7)//8)
    depth = int((width*(arb(3).log()-two)/(2*arb(3).log())).ceil().unique_fmpz())
    assert 3**(2*depth-2)*2**width < 3**width <= 3**(2*depth)*2**width
    print('adaptive depths: full, promised', width-width//3, depth)


if __name__ == '__main__':
    suffixes()
    bitmap()
    profiles()
    extremal_leaf()
    rectangles()
    with ctx.workprec(180):
        physical()
