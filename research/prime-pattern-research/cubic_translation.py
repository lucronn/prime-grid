"""Exact ranks of binary factorial interval queries, including the scheduled offsets."""

from collections import Counter, defaultdict

from binomial_rank import rank
from dyadic import N_BITS
from primitive import root_count
from smooth import row_rank
from structure import primes_through


def packed(bits):
    return sum(value << i for i, value in enumerate(bits))


def interval_word(p, m, roots):
    bad = {(root-j) % p for root in roots for j in range(m)}
    return [int(t not in bad) for t in range(p)]


def circulants(p, fibers, counts):
    for m in (1, 2, 4, 8, 16, 32):
        if 3*m >= p:
            continue
        for roots in fibers.values():
            word = interval_word(p, m, roots)
            assert m <= p-sum(word) <= 3*m and sum(word) % p
            binary = p-root_count(packed(word), p)
            assert (binary+1)*3*m >= p
            counts["circulants"] += 1
            counts["binary full"] += binary == p
            if p <= 19:
                rows = [word[i:]+word[:i] for i in range(p)]
                assert row_rank(map(packed, rows)) == binary
                assert rank(rows, p) == p
                counts["literal both"] += 1


def schedule(p, fibers, counts):
    starts = [0]
    i = 0
    while (p+1) % (2 << i) == 0 and p >> (i+1):
        i += 1
        size = 1 << i
        m = p >> i
        d = m+1
        starts = [s+delta for s in starts for delta in (0, m)]
        assert starts == [d*a-a.bit_count() for a in range(size)]
        occupied = {s+j for s in starts for j in range(m)}
        assert len(occupied) == m*size and max(occupied) < p
        missing = set(range(p))-occupied
        if d > i+1:
            assert all(2 <= -x % d <= i+1 for x in missing)
        if d > 6*i+2:
            envelope = {(d*j-q) % p for j in range(1, size+1) for q in range(1, 2*i+2)}
            assert all((x+s) % p in envelope for x in missing for s in starts)
        cut = 1 << (i//2)
        actual = []
        for roots in fibers.values():
            word = interval_word(p, m, roots)
            actual.append([word[s] for s in starts])
            split = [[word[u+v] for v in starts[:cut]] for u in starts[::cut]]
            assert [x for row in split for x in row] == actual[-1]
            assert sum(1-x for x in actual[-1]) <= 3
            assert row_rank(map(packed, split)) <= 4
            pairs = [[word[(u+v) % p] for v in starts] for u in starts]
            assert all(row.count(0) <= 3 for row in pairs)
            value = row_rank(map(packed, pairs))
            counts["sum and split"] += 1
            if d > 6*i+2:
                assert set(roots)-envelope
                assert all(0 in row for row in pairs)
                assert 3*(1+value) >= size
                counts["sum guaranteed"] += 1
        active = sum(0 in column for column in zip(*actual))
        assert active == size-int(m == 1)
        shared = row_rank(map(packed, actual))
        assert 3*(shared+1) >= active
        counts["shared"] += 1
        counts["shared full row"] += shared == size


def main():
    counts = Counter()
    for p in primes_through(127):
        if p % 3 != 1:
            continue
        fibers = defaultdict(list)
        for x in range(1, p):
            fibers[x**3 % p].append(x)
        assert all(len(roots) == 3 for roots in fibers.values())
        circulants(p, fibers, counts)
        schedule(p, fibers, counts)
    depth = N_BITS-31
    assert 2**31 > 6*depth+2
    print("translation checks", dict(counts), "target depth", depth)


if __name__ == "__main__":
    main()
