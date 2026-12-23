"""Replay shared, unreduced neighbor symbols and carry corrections on the frozen grids."""

from collections import Counter
from fractions import Fraction as F

from character import jacobi
from prime_trace_panel import feature, grids


def index_key(parts, size, length, guard):
    drop = size-length-guard
    high = sum(x >> drop for x in parts)
    lower, remainder = divmod(high, 1 << guard)
    if remainder+len(parts) <= 1 << guard:
        return lower, lower, False
    return sum(parts) >> (size-length), lower, True


def initial(index):
    left, right = 2, 7
    for bit in bin(index)[3:]:
        middle = (right-left)**2+1
        if bit == "0":
            left, right = 2*left**2-1, middle
        else:
            left, right = middle, 2*right**2-1
    assert (left+right) % 3 == 0
    return right-left, (left+right)//3


def replay(k):
    length = 5 if k == 17 else 6
    step = 30 << (k-5)
    y = (8 << (2*k))//(256*step)
    increments = [step*(256*y//p) for p in (269, 311, 383, 491)]
    states = Counter()
    for row in grids(k):
        base = min(row)
        records = []
        for tag in range(16):
            parts = [base+1]+[x for j, x in enumerate(increments) if tag & (1 << j)]
            label = sum(parts)-1
            assert label in row
            for guard in (4, 12):
                key, plain, corrected = index_key(parts, 2*k, length, guard)
                assert key == (label+1) >> (2*k-length)
                states["fallback", guard] += corrected
                states["plain failures", guard] += plain != key
            records.append((key, tag))
        index = min(records)[0]
        a, b = initial(index)
        for key, tag in sorted(records):
            while index < key:
                new_b = a+2*b
                a, b = 2*new_b-b, new_b
                index += 1
                states["advances"] += 1
            label = base+sum(x for j, x in enumerate(increments) if tag & (1 << j))
            signs = jacobi(a, label), jacobi(b, label)
            assert signs == feature(label, 2*k, length)
            states["pairs"] += 1
            states["zeros"] += 0 in signs
    assert states["pairs"] == 2048 and states["plain failures", 4]
    print("sweep", k, dict(states))


def physical():
    # Exactly on a boundary, high parts alone can return the preceding key.
    assert index_key([2**21-1, 1], 24, 6, 4) == (8, 7, True)
    slots = 2**24
    # The event of a flagged key is contained in a 25-unit interval below
    # or above a boundary. Round outward at both ends, charging 50 units.
    risk = slots*(F(50, 2**65)*(1+F(2, 2**20))+F(2**22, 2**200))
    assert risk < F("2.28e-11")
    assert (1 << 25)+1 < 2**26
    steps = 2**25
    print("ambiguous-key draw upper, packed records bytes, recurrence ops, label additions",
          float(risk), slots*8, steps*4, slots*12)
    print("unshared first-reduction full-width seconds",
          float(slots*54*F(".0066899224")), float(slots*(54*F(".0066899224")+108*F(".001"))))


if __name__ == "__main__":
    for height in (17, 29, 31):
        replay(height)
    physical()
