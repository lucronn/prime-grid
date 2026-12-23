"""Fixed-target matchings and separability tests across variable cuts."""
from collections import Counter, defaultdict
from itertools import combinations, product

from quadratic_line_radius_strip_singular_grid_cmfivecut import node, order, words


def low_histograms(n):
    b, length = n-2, n+1
    modulus = 1 << (b+3)
    ref = (-1,)*length
    layers = []
    for middle in words(b):
        center = node(ref+middle+ref)[2]
        left, right = defaultdict(list), defaultdict(list)
        for end in words(length):
            left[node(end+middle+ref)[2] % modulus].append(end)
            value = node(ref+middle+end)[2]
            right[center*pow(value, -1, modulus) % modulus].append(end)
        layers.append((middle, left, right))
    return layers


def check_cuts(packing, n, stats):
    b, length, size = n-2, n+1, 3*n
    for cut in range(1, size):
        for t in range(b+1):
            u = b-t
            start, stop = cut-t, cut+u
            if not 0 < start <= stop < size:
                continue
            keys = set()
            for w in packing:
                opposite = w[cut:] if start <= length else w[:cut]
                keys.add((w[start:stop], opposite))
            assert len(keys) == len(packing)
            stats["cut placements"] += 1
            stats["rectangle cells"] += len(words(b))
            for common in words(b):
                left = (-1,)*(start-1)
                right = (-1,)*(size-stop-1)
                entries = [node(left+(s,)+common+(t,)+right)[2]
                           for s, t in product((-1, 1), repeat=2)]
                assert order(entries[0]*entries[3]-entries[1]*entries[2]) == b+3
                stats["one-bit failures"] += 1


def check_reuse(layers, n, side, stats):
    b, length = n-2, n+1
    boundary = -1 if side == 1 else 0
    tables = [layer[side] for layer in layers]
    keys = [{end: key for key, bucket in table.items() for end in bucket}
            for table in tables]
    pairs = set()
    imbalance = 0
    for i, table in enumerate(tables):
        changes = 0
        for bucket in table.values():
            negative = [end for end in bucket if end[boundary] < 0]
            positive = [end for end in bucket if end[boundary] > 0]
            imbalance += (len(negative)-len(positive))**2
            for pair in zip(negative, positive):
                assert pair not in pairs
                pairs.add(pair)
                changes += 1
        for j, other in enumerate(keys):
            if i == j:
                continue
            # Give each new bucket its best old name, even if names repeat.
            kept = sum(max(Counter(other[end] for end in bucket).values())
                       for bucket in table.values())
            assert len(other)-kept >= changes
            stats["directed patches"] += 1
    assert imbalance == (1 << (length+b))-(1 << length)
    assert len(pairs) > 1 << (length+b-2)
    stats["imbalance identities"] += 1
    stats["primitive matches"] += len(pairs)
    return len(pairs)


def check_size(n, stats):
    b, length, size = n-2, n+1, 3*n
    modulus = 1 << (b+3)
    layers = low_histograms(n)
    packed = []
    all_hits = Counter()
    minimum = 1 << size
    total = 1 << (length+b)
    variance = (1 << length)*((1 << b)-1)
    for target in range(1, modulus, 4):
        cardinality = hits = 0
        for middle, first, second in layers:
            for unit, right in second.items():
                left = first.get(target*unit % modulus, ())
                cardinality += min(len(left), len(right))
                hits += len(left)*len(right)
                if target == 1:
                    packed.extend(p+middle+s for p, s in zip(left, right))
        assert (total-cardinality)**2 <= (1 << (2*b+1))*variance
        assert cardinality > 1 << (2*n-2)
        assert abs(hits-(1 << (2*length-1))) <= variance
        minimum = min(minimum, cardinality)
        all_hits[target] = hits
        stats["targets"] += 1
    assert len({w[:size-length] for w in packed}) == len(packed)
    assert len({w[length:] for w in packed}) == len(packed)
    assert all(node(w)[2] % modulus == 1 for w in packed)
    stats["packed labels"] += len(packed)
    if n <= 5:
        direct = Counter(node(w)[2] % modulus for w in product((-1, 1), repeat=size))
        assert direct == all_hits
        stats["direct words"] += 1 << size
    if n <= 4:
        check_cuts(packed, n, stats)
    matches = [check_reuse(layers, n, side, stats) for side in (1, 2)]
    print("n, targets, minimum packing, zero packing, zero low hits",
          n, len(all_hits), minimum, len(packed), all_hits[1])
    print("Matched primitive records on each side", matches)


def two_bits(size, stats):
    values = [node(w)[2] for w in words(size)]
    for i, j in combinations(range(size), 2):
        a, b = 1 << i, 1 << j
        for x, value in enumerate(values):
            if x & (a | b):
                continue
            minor = value*values[x | a | b]-values[x | a]*values[x | b]
            assert order(minor) == 2+j-i
            stats["bit pairs"] += 1


if __name__ == "__main__":
    counts = Counter()
    for n in (3, 4, 5, 6):
        check_size(n, counts)
    for size in range(2, 9):
        two_bits(size, counts)
    print("Totals", dict(counts))
