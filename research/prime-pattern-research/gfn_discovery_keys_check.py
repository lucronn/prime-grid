"""Independent inventory of primitive odd supports covered by axis keys."""

from argparse import ArgumentParser
from bisect import bisect_right
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
from math import gcd, isqrt


LIMIT = 56_032_534_376
SIZE = 2400


def digest(values):
    return sha256(b"".join(n.to_bytes(8, "little") for n in sorted(values))).hexdigest()


def factors(value):
    """Trial division, retaining multiplicities of the odd primes."""
    row = {}
    while value % 2 == 0:
        value //= 2
    for p in range(5, isqrt(value)+1, 2):
        if p*p > value:
            break
        while value % p == 0:
            row[p] = row.get(p, 0)+1
            value //= p
    if value > 1:
        row[value] = 1
    return row


def axis(lo, hi, expected):
    rows = {}
    for n in range(lo, hi+1):
        if n % 3 and n % 16:
            row = factors(n)
            if row and max(row) < n:
                rows[n] = row
    keys = sorted(rows, key=lambda n: (max(rows[n]), n))[:SIZE]
    assert len(keys) == SIZE and digest(keys) == expected
    return {n: rows[n] for n in sorted(keys)}


def inventory(left, right):
    # A bit denotes a key. Keep right keys in the low bits, in ascending order.
    rows = right | left
    assert len(rows) == 2*SIZE
    containing = defaultdict(int)
    for index, row in enumerate(rows.values()):
        for p in row:
            containing[p] |= 1 << index
    assert len(containing) == 304

    # A seed p can accompany y exactly when every odd seed q of y shares
    # some key with p. Both original supports are already cliques.
    all_right = (1 << SIZE)-1
    permitted = {}
    for p, keys in containing.items():
        mask = all_right
        for others in containing.values():
            if not keys & others:
                mask &= ~others
        permitted[p] = mask

    # Intersect the carriers of a support for the stronger single-key test.
    carriers = {}
    for n, row in rows.items():
        common = (1 << len(rows))-1
        for p in row:
            common &= containing[p]
        assert common
        carriers[n] = common

    columns = list(right)
    primitive, single, rejected = set(), set(), set()
    histogram = Counter()
    pairs = 0
    for x, a in left.items():
        mask = (1 << bisect_right(columns, LIMIT//x))-1
        for p in a:
            mask &= permitted[p]
        pairs += mask.bit_count()
        while mask:
            bit = mask & -mask
            mask ^= bit
            y = columns[bit.bit_length()-1]
            d = x*y
            if d in primitive or d in rejected:
                continue
            b = right[y]
            support = a.keys() | b.keys()
            if gcd(*(a.get(p, 0)+b.get(p, 0) for p in support)) != 1:
                rejected.add(d)
                continue
            primitive.add(d)
            if carriers[x] & carriers[y]:
                single.add(d)
            histogram[len(support), d in single] += 1
    print("Clique pairs, distinct nonprimitive", pairs, len(rejected))
    for name, group in (("clique", primitive), ("one key", single), ("clique only", primitive-single)):
        print(name, len(group), digest(group))
    print("Support size, one key, clique only")
    for size in sorted({size for size, _ in histogram}):
        print(size, histogram[size, True], histogram[size, False])


def representations(left, right, live):
    """Recover all representations as contiguous groups in ascending product order."""
    import numpy as np

    products = np.multiply.outer(np.asarray(tuple(left), dtype="<u8"),
                                 np.asarray(tuple(right), dtype="<u8")).ravel()
    order = products.argsort().astype(np.int32)
    ordered = products[order]
    del products
    lower = ordered.searchsorted(live, side="left").astype(np.int32)
    upper = ordered.searchsorted(live, side="right").astype(np.int32)
    del ordered
    counts = upper-lower
    assert np.all(counts > 0)
    # Mark the union of the disjoint half-open intervals, including adjacent runs.
    change = np.zeros(len(order)+1, dtype=np.int8)
    change[lower] = 1
    change[upper] -= 1
    chosen = order[change[:-1].cumsum(dtype=np.int8).astype(bool)]
    assert len(chosen) == counts.sum()
    offsets = np.empty_like(lower)
    offsets[0] = 0
    np.cumsum(counts[:-1], out=offsets[1:])
    return chosen, offsets


def exposures(rows, degrees, missing):
    """Paint every exclusive pair's rectangle, cheapest rectangles last."""
    import numpy as np

    carriers = defaultdict(set)
    for index, row in enumerate(rows):
        for p in row:
            carriers[p].add(index)
    charges = []
    for p, q in combinations(carriers, 2):
        weight = sum(degrees[i] for i in carriers[p] & carriers[q])
        assert weight < missing
        charges.append((weight, p, q))
    table = np.full((SIZE, SIZE), missing, dtype=np.uint32)
    for charge, p, q in sorted(charges, reverse=True):
        only_p = np.fromiter(carriers[p]-carriers[q], dtype=np.int32)
        only_q = np.fromiter(carriers[q]-carriers[p], dtype=np.int32)
        for a, b in ((only_p, only_q), (only_q, only_p)):
            x = a[a < SIZE]
            y = b[b >= SIZE]-SIZE
            table[x[:, None], y] = charge

    # A key contains a support if it lies in the intersection for its seeds.
    masks = {p: sum(1 << i for i in keys) for p, keys in carriers.items()}
    covers = []
    for row in rows:
        common = (1 << len(rows))-1
        for p in row:
            common &= masks[p]
        assert common
        covers.append(common)
    return table, covers


def live_inventory(left, right):
    import numpy as np
    from gfn_shift_four import census

    live = census(list(left), list(right))[:3_600_000]
    assert len(live) == 3_600_000 and live[-1] == LIMIT
    flat, offsets = representations(left, right, live)
    x = np.bincount(flat//SIZE, minlength=SIZE)
    y = np.bincount(flat%SIZE, minlength=SIZE)
    assert x.min() > 0 and y.min() > 0
    print("Representations, largest row and column", len(flat), x.max(), y.max())
    missing = len(live)+1
    rows = list(left.values())+list(right.values())
    table, covers = exposures(rows, x.tolist()+y.tolist(), missing)
    cost = table.ravel()[flat]
    worst = np.maximum.reduceat(cost, offsets)
    best = np.minimum.reduceat(cost, offsets)
    # Non-cliques have a zero-cost pair in every representation.
    assert np.array_equal(best == 0, worst == 0)
    print("Products with different representation charges", np.count_nonzero(best != worst))
    active = worst > 0
    clique = live[active]
    first = flat[offsets[active]]
    single = np.fromiter((bool(covers[i//SIZE] & covers[SIZE+i%SIZE]) for i in first.tolist()),
                         dtype=bool, count=len(first))
    for name, group in (("clique", clique), ("one key", clique[single])):
        print(name, len(group), sha256(group.astype("<u8", copy=False).tobytes()).hexdigest())
    weights = worst[active]
    assert not np.any((weights == missing) & ~single)
    print("Clique charges in ascending product order",
          sha256(weights.astype("<u8").tobytes()).hexdigest())
    for threshold in (4096, 8192, 12288, 16384, 24576, 32768, missing-1):
        over = weights > threshold
        print("Cap, exceptions, sum", threshold, np.count_nonzero(over), weights[~over].sum())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable inventory checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--live", action="store_true", help="use the 40-bit census and count exposures")
    args = parser.parse_args()
    left = axis(237377, 247389, "c98cbd4f9399fef0f03897715e61960b2a0b8e19a1595a6b38704109ad450067")
    right = axis(219468, 228725, "e7f94c6abccefc732f30178f96856263cd828d8bf22699f39e92eee942f4a9d9")
    if args.live:
        live_inventory(left, right)
    else:
        inventory(left, right)
