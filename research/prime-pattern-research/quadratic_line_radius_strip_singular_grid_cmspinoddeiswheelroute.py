"""Arithmetic cost and exact binary sections for additive CRT routing."""

from collections import Counter, defaultdict
from itertools import combinations
from math import comb


def guard_length(k):
    return next(n for n in range(3, 50, 2) if comb(n, n//2)//n >= k*(k+1))


def price(k):
    n = guard_length(k)
    blocks = 2*(1621//(k+n))
    # For c ones in the first j bits the index sums fill an interval.
    def count(j):
        return sum(min(k, c*(j-c)+1) for c in range(j+1))

    transitions = 2*sum(count(j) for j in range(k))
    final = count(k)
    total = blocks*(transitions+final)
    print("Data, guard, blocks, bits removed, peak states, branch+final gates",
          k, n, blocks, blocks*k, final, total)
    if k == 512:
        assert blocks*k > 3000 and total < 10**9


def guards(k):
    n = guard_length(k)
    table = {}
    for code in combinations(range(n), n//2):
        if sum(code) % n == 0:
            index = len(table)
            table[index//k, index % k] = set(code)
            if len(table) == k*(k+1):
                return table
    raise AssertionError("Insufficient guard words")


def toggle(series, index):
    if index in series:
        series.remove(index)
    else:
        series.add(index)


def direct(source, k, blocks, table, weights):
    result = set()
    width = k*blocks
    for h, e in source:
        adjust = 0
        for block in range(blocks):
            data = (h >> (block*k)) % (1 << k)
            checksum = data.bit_count(), sum(i for i in range(k) if data >> i & 1) % k
            adapt = table[checksum]
            adjust += sum(weights[block][i] for i in range(k) if data >> i & 1)
            adjust += sum(weights[block][k+i] for i in adapt)
        toggle(result, ((h >> width)-adjust, e+3*adjust))
    return result


def route(source, k, blocks, table, weights, error=None):
    remaining = k*blocks
    current = source
    for block in range(blocks):
        states = {(0, 0): current}
        for i in range(k):
            remaining -= 1
            following = defaultdict(set)
            for (weight, pos), series in states.items():
                for h, e in series:
                    digit = h % 2
                    state = weight+digit, (pos+i*digit) % k
                    adjust = digit*weights[block][i]
                    stride = remaining if error != "power" else 0
                    toggle(following[state], ((h//2)-(adjust << stride), e+3*adjust))
            states = following
        current = set()
        for state, series in states.items():
            correction = sum(weights[block][k+i] for i in table[state])
            if error == "guard":
                correction = 0
            for h, e in series:
                toggle(current, (h-(correction << remaining), e+3*correction))
    return current


def replay():
    stats = Counter()
    for k, blocks in ((1, 4), (2, 3), (3, 2), (4, 2), (8, 1)):
        table = guards(k)
        n = guard_length(k)
        weights = [[1 << (b*(k+n)+i) for i in range(k+n)] for b in range(blocks)]
        labels = []
        for word in range(1 << k):
            body = {i for i in range(k) if word >> i & 1}
            extra = table[len(body), sum(body) % k]
            labels.append(body | {k+t for t in extra})
        for i, first in enumerate(labels):
            for j, second in enumerate(labels):
                if i != j:
                    assert len(first-second) >= 2
                    stats["directed"] += 1
        for sign in (-1, 1):
            source = {(sign*h, h % 7-3) for h in range(1 << (k*blocks+1))}
            expected = direct(source, k, blocks, table, weights)
            assert route(source, k, blocks, table, weights) == expected
            stats["inputs"] += len(source)
            for error in ("power", "guard"):
                stats[error] += route(source, k, blocks, table, weights, error) != expected
        all_tags = {(h, 0) for h in range(1 << (k*blocks))}
        assert len(route(all_tags, k, blocks, table, weights)) == len(all_tags)
        stats["tag rank"] += len(all_tags)
    assert stats["power"] and stats["guard"]
    print("Routing controls", dict(stats))


if __name__ == "__main__":
    for k in (1, 8, 32, 128, 380, 512, 1592):
        price(k)
    replay()
