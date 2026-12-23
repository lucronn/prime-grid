"""Optimal dyadic search on the complete small wheel and exhaustive controls."""

from collections import Counter
from functools import cache
from math import gcd, prod


WHEEL = (5, 7, 17, 23, 31)
PERIOD = prod(WHEEL)


@cache
def merge(x, y):
    if x < y:
        return merge(y, x)
    if not y:
        return x
    power = 1 << ((x+y-1).bit_length()-1)
    return min(2*power, power+merge(max(x-power, 0), y))


def profile(flags):
    """Pad on the right to a power of two. The low bit branches last."""
    row = list(flags)
    row.extend([0]*((1 << (len(row)-1).bit_length())-len(row)))
    while len(row) > 1:
        half = len(row)//2
        row = list(map(merge, row[:half], row[half:]))
    return row[0]


def brute(offset, n):
    masks = []
    for h in range(n.bit_length()+1):
        for c in range(1 << h):
            mask = sum(1 << j for j in range(n) if (offset+j) % (1 << h) == c)
            if mask and mask not in masks:
                masks.append(mask)

    @cache
    def depth(s):
        if s.bit_count() <= 1:
            return 0, 0
        return min((1+max(depth(s & q)[0], depth(s & ~q)[0]), q)
                   for q in masks if 0 < s & q < s)

    @cache
    def budget(s):
        if not s:
            return 0
        return min((1 << depth(s & q)[0])+budget(s & ~q)
                   for q in masks if s & q and budget(s & ~q) < 1 << depth(s & q)[0])

    stats = Counter()
    for s in range(1 << n):
        d = depth(s)[0]
        x = budget(s & masks[1])
        y = budget(s & ~masks[1])
        assert budget(s) == merge(x, y)
        assert not s or d == (budget(s)-1).bit_length()
        stats["lists"] += 1
        stats["capacity errors"] += (s.bit_count()-1).bit_length() < d
        stats["early gains"] += d < n.bit_length() and s.bit_count() >= 2 and (
            max(depth(s & masks[1])[0], depth(s & ~masks[1])[0])+1 > d
            and s & masks[1] and s & ~masks[1] != 0)
        if n > 10:
            continue
        marks = s
        while marks:
            if marks.bit_count() % 2:
                left = s
                steps = 0
                while left.bit_count() > 1:
                    q = depth(left)[1]
                    left &= q if (marks & q).bit_count() % 2 else ~q
                    steps += 1
                assert left & marks and steps <= d
                stats["odd patterns"] += 1
            marks = (marks-1) & s
    print("Interval", offset, n, dict(stats))


def phases():
    mask = bytearray(((1 << 17)-i*i) % 5 in (2, 3) for i in range(PERIOD))
    for p in WHEEL[1:]:
        for i in range(p):
            if (i*i-(1 << 17)) % p == 0:
                mask[i::p] = bytes(PERIOD//p)

    @cache
    def folded(length, step):
        if length == 1:
            return mask
        even = folded((length+1)//2, 2*step)
        odd = folded(length//2, 2*step)
        return bytes(map(merge, even, odd[step:]+odd[:step]))

    child = folded(362, 2)
    print("Child weights", min(child), max(child), sum(child)/PERIOD)
    sums = [a+b for a, b in zip(child, child[1:]+child[:1])]
    first = sums.index(min(sums))
    print("Sibling sums, first minimizing phase", min(sums), max(sums), first)
    assert min(sums) > 256
    total = sum(mask[:724])
    hist = Counter()
    low = PERIOD
    for start in range(PERIOD):
        hist[total] += 1
        low = min(low, total)
        total += mask[(start+724) % PERIOD]-mask[start]
    print("Survivor range, phases at or below capacity", low, max(hist),
          sum(freq for count, freq in hist.items() if count <= 256))
    for start in (0, 1, 2, 3, first, sums.index(max(sums)), PERIOD-1):
        values = [(1 << 17)-(start+j)**2 for j in range(724)]
        flags = [int(gcd(x, PERIOD) == 1 and pow(x, 2, 5) == 4) for x in values]
        assert profile(flags[::2]) == child[start]
        assert profile(flags[1::2]) == child[(start+1) % PERIOD]
        assert (profile(flags)-1).bit_length() == 9
        print("Direct", start, sum(flags), child[start], child[(start+1) % PERIOD])


if __name__ == "__main__":
    brute(-5, 10)
    brute(-9, 13)
    phases()
