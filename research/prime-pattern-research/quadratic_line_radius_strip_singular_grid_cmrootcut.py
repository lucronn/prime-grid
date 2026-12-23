"""Exact translated spectral bands and binary sections of one group coordinate."""

from collections import Counter
from functools import cache

from quadratic_line_radius_strip_singular_grid_cmcycle import closed_walks, graph
from quadratic_line_radius_strip_singular_grid_cmslope import add, eigenpair, power, scaled_table


def order(pair, digits):
    union = (pair[0] | pair[1]) & ((1 << digits)-1)
    return (union & -union).bit_length()-1 if union else digits


def spectrum():
    digits = 50
    count = 24
    table = scaled_table(2*(count-1)+digits+1, digits)
    roots = [eigenpair(i, digits, table) for i in range(count)]
    for step in (2, 4, 8, 16):
        histogram = Counter()
        for x, y in zip(roots, roots[step:]):
            expected = tuple(p ^ (p << step) for p in x)
            valuation = order(add(y, expected), digits)
            assert valuation >= 2*step
            histogram[valuation] += 1
        print("Spacing and translated orders", step, dict(histogram))
    differences = roots
    failures = []
    for k in range(count):
        orders = {order(pair, digits) for pair in differences}
        if orders != {k+(k % 2)}:
            failures.append((k, sorted(orders)))
        differences = [add(x, y) for x, y in zip(differences, differences[1:])]
    print("Departures from the pilot difference rule", failures)
    return roots


def times_unit(poly, exponent):
    """Multiply an additive polynomial by (1+z)^exponent."""
    while exponent:
        step = exponent & -exponent
        poly ^= poly << step
        exponent -= step
    return poly


def section(poly, bit):
    return sum(1 << (i//2) for i in range(bit, poly.bit_length(), 2) if poly >> i & 1)


@cache
def rational(n, exponent, index, period):
    """One coordinate of (1+T)^exponent / (1 + T^n (1+T)^(2n))."""
    index %= period
    mask = 1
    while period > 1:
        if exponent & 1:
            mask ^= mask << 1
        mask ^= times_unit(mask, 2*n) << n
        mask = section(mask, index & 1)
        assert mask.bit_length() <= 3*n+2
        exponent //= 2
        index //= 2
        period //= 2
    return int(exponent == 0 and mask.bit_count() % 2)


def pullback(n, target, width, values, omit_shift=False):
    total = 0
    # The [0,2) prefix has period two as well.
    for start in [0]+[1 << k for k in range(1, width.bit_length()-1)]:
        size = max(2, start)
        for i in range(size):
            degree = (2*i+1)*n+start
            if degree >= width:
                break
            exponent, low = divmod(degree, size)
            offset = 0 if omit_shift else n*i
            index, residue = divmod(target-offset, size)
            raw = (values[i] >> start) & ((1 << size)-1)
            while raw:
                pos = (raw & -raw).bit_length()-1
                raw &= raw-1
                carry, place = divmod(low+pos, size)
                if place & residue == residue:
                    total ^= rational(n, exponent+carry, index, width//size)
    return total


def addresses(roots):
    stats = Counter()
    for h in range(1, 5):
        width = 2 << h
        mask = (1 << width)-1
        expected = closed_walks(graph(h), 19)
        for n in range(1, 20, 2):
            values = []
            for i, root in enumerate(roots):
                if (2*i+1)*n >= width:
                    break
                pair_trace = power(root, n, width)[1]
                values.append(times_unit(pair_trace, (-n*i) % width) & mask)
            for target in range(width):
                actual = pullback(n, target, width, values)
                control = pullback(n, target, width, values, True)
                assert actual == (expected[n] >> target) & 1
                stats["first" if n <= 15 else "fresh"] += 1
                stats["low zero"] += target % (width//4) == 0
                stats["odd"] += actual
                stats["wrong shift"] += control != actual
    assert stats["wrong shift"]
    print("All group coordinates", dict(stats))


def pressure():
    count = 0
    for n in (1, 3, 5, 9):
        size = 1 << (8*n).bit_length()
        for period in (16, 128):
            base = [int("1101001"[k % 7]) for k in range(period)]
            for high in range(period):
                found = False
                for s in range(3):
                    total = 0
                    for t in range(n):
                        bit = rational(n, 1+2*t+s, high-t-1, period)
                        total ^= bit
                        if bit:
                            found = True
                            low = size//8 if s == 0 else 3*size//4
                            offsets = [x for x in range(low, low+size//8)
                                       if (x+t*size) % n == 0]
                            assert len(offsets) >= size//(8*n)
                            for x in offsets:
                                addend, b = divmod(2*x+n, size)
                                residue = size-x
                                place = residue if s == 2 else size-1
                                a = (place-b) % size
                                carry, check = divmod(a+b, size)
                                assert addend+carry == s and check & residue == residue
                    expected = 0
                    for j in range(s+1):
                        if j & s == j:
                            expected ^= base[(high-1-j) % period]
                    assert total == expected
                    count += 1
                assert found
    print("Order-seven section sums", count)
    k, n, d = 166096422, 332192845, 164915750
    strip = d-3
    high_bits = k-24-strip
    assert pow(2, high_bits, 7) == 2
    print("Production strip bits, section count, masks above power of two",
          strip, high_bits, strip-(8*n).bit_length())


if __name__ == "__main__":
    roots = spectrum()
    addresses(roots)
    pressure()
