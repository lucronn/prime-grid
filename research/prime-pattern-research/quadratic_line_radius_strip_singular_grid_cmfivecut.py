"""Four minors and exact collision work on the five-selected signed tree."""
from collections import Counter
from functools import cache
from itertools import combinations, product

from quadratic_line_radius_strip_singular_grid_cmcycle import closed_walks, graph
from quadratic_line_radius_strip_singular_grid_cmfivebranch import START, step


@cache
def words(length):
    return tuple(product((-1, 1), repeat=length))


def node(w):
    state = START
    for sign in w:
        state = step(state, sign)
    return state


def order(value):
    return (value & -value).bit_length()-1


def agree(x, y):
    return next(i for i, (s, t) in enumerate(zip(x, y)) if s != t)


def minors(a, b, c, counts):
    pairs = [(x, y, agree(x[::-1], y[::-1])) for x, y in combinations(words(a), 2)]
    sides = [(x, y, agree(x, y)) for x, y in combinations(words(c), 2)]
    for middle in words(b):
        table = {(x, y): node(x+middle+y)[2] for x in words(a) for y in words(c)}
        for x, xx, left in pairs:
            for y, yy, right in sides:
                value = table[x, y]*table[xx, yy]-table[xx, y]*table[x, yy]
                assert order(value) == 3+b+left+right
                counts["minors"] += 1
                counts["one more bit"] += not (left or right)


def mass(length, b, suffix):
    if suffix and length == 1:
        return (1 << (b+1))+2
    return (1 << (length+b))+(1 << (2*length-1))-(1 << length)


def collisions(length, b, suffix, counts):
    ref = (-1, 1, 1, -1)
    step_size = 1 << (b+3)
    total = odd = excess = 0
    for middle in words(b):
        layer = Counter()
        for w in words(length):
            sequence = ref+middle+w if suffix else w+middle+ref
            layer[node(sequence)[2] % step_size] += 1
        total += sum(x*x for x in layer.values())
        odd += sum(x % 2 for x in layer.values())
        excess += 4*sum((x-1)**2//4 for x in layer.values())
        counts["wrong last sign"] += suffix and length == 1 and len(layer) != 2
    assert total == mass(length, b, suffix)
    assert odd == (2 << (length+b))-total+excess
    counts["collision sums"] += 1
    counts["forget off-diagonal"] += total != 1 << (length+b)
    counts["strict parity bound"] += bool(excess)
    if length == b and length >= 2:
        assert odd >= (1 << (2*length-1))+(1 << length)
        counts["balanced odd"] += odd


def cut(length):
    k = 3*length
    low = 1 << (length+3)
    high = 1 << (k-2) if k-2 > length+3 else 2*low
    left = right = mass(length, length, False)
    counts = Counter()
    reference = (-1,)*length
    zero = {}
    collected = Counter()
    low_counts = Counter()
    for middle in words(length):
        center = node(reference+middle+reference)[2]
        inverse = pow(center, -1, low)
        first = [(w, node(w+middle+reference)[2]) for w in words(length)]
        last = [(v, node(reference+middle+v)[2]) for v in words(length)]
        for w, x in first:
            for v, y in last:
                address = x*inverse*y % low
                # Account for all targets jointly by visiting the low bucket of this pair.
                full = node(w+middle+v)[2]
                assert full % low == address
                counts["one bit failure"] += (full*center-x*y) % (2*low) != 0
                collected[full % high] += 1
                low_counts[address] += 1
        # One actual indexed query per middle, including its full high bits.
        buckets = {}
        for w, x in first:
            buckets.setdefault(x % low, []).append(w)
        for v, y in last:
            required = center*pow(y, -1, low) % low
            for w in buckets.get(required, ()):
                address = node(w+middle+v)[2] % high
                zero[address] = zero.get(address, 0)+1

    assert max(low_counts.values())**2 <= left*right
    direct = Counter()
    states = [START]
    for _ in range(k):
        states = [step(state, sign) for state in states for sign in (-1, 1)]
    for _, _, x in states:
        direct[x % high] += 1
    assert direct == collected
    assert zero == {x: n for x, n in direct.items() if x % low == 1}
    for address in range(1, low, 4):
        assert low_counts[address] == sum(direct[x] for x in range(address, high, low))
        counts["low slots"] += 1
    counts["high slots"] = high//4
    counts["paths"] = 1 << k
    counts["largest list"] = max(low_counts.values())
    counts["bound"] = left
    if length <= 3:
        h = high.bit_length()-3
        labels = closed_walks(graph(h), 2*k+1)[-1]
        logs = {pow(5, i, 2*high): i for i in range(high//2)}
        for x in range(1, high, 4):
            assert direct[x] % 2 == labels >> logs[x*x % (2*high)] & 1
            counts["cone slots"] += 1
    return counts


if __name__ == "__main__":
    stats = Counter()
    for k in range(2, 8):
        for a in range(1, k):
            for b in range(k-a):
                minors(a, b, k-a-b, stats)
    print("Earlier", dict(stats))
    for split in ((3, 3, 3), (4, 2, 3), (2, 3, 4), (5, 1, 3)):
        minors(*split, stats)
    for length in range(1, 8):
        for b in range(7):
            for suffix in (False, True):
                collisions(length, b, suffix, stats)
    for length, b in ((8, 3), (4, 8), (8, 8)):
        for suffix in (False, True):
            collisions(length, b, suffix, stats)
    print("All controls", dict(stats))
    for length in (2, 3, 4, 5):
        print("Balanced", length, dict(cut(length)))
    k = 166490646
    assert k % 3 == 0
    print("Production end, signed key bits, records log, odd lower exponent",
          k//3, k//3+3, 2*(k//3)+1, 2*(k//3)-1)
