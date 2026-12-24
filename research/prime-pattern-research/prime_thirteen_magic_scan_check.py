"""Replay the million-board scan from the original integer expression."""

from hashlib import sha256
import json
from math import isqrt, prod
from resource import RLIMIT_CPU, getrlimit, setrlimit
from time import process_time

import gmpy2 as g
import numpy as np
from flint import arb, ctx, fmpz


START, END = 115_000_000, 153_380_000
COUNT = 1_000_000
BASE, POWER, GAP = 100_000_007, 6_250_000, 4096
V_DIGEST = "bc9af143f01b7359285b062a3bc59b123d2d38a058452af78c3002f7ed4de9d9"


def prime(n):
    return all(n % d for d in range(2, isqrt(n)+1))


SMALL = [n for n in range(2, isqrt(END)+1) if prime(n)]


def seeds():
    line = [14_933_623 + 30_030*i for i in range(13)]
    grid = {n+j for n in line for j in range(-6, 7)}
    # The eight neighbors of the center come in four opposite pairs.
    square = {line[7] + sign*step for sign in (-1, 1)
              for step in (30_474, 90_090, 90_090+30_474, 90_090-30_474)}
    marked = sorted(n for n in grid | square if prime(n))
    assert len(marked) == 41 and set(line) | square <= set(marked)
    return marked


def blocks(low, high):
    """All odd primes in the inclusive interval, starting strikes at p squared."""
    assert 3 <= low <= high <= END
    for left in range(low | 1, high+1, 1 << 20):
        right = min(high+1, left+(1 << 20))
        keep = np.ones((right-left+1)//2, dtype=bool)
        for p in SMALL[1:]:
            if p*p >= right:
                break
            start = max(p*p, left + (-left % p))
            if start % 2 == 0:
                start += p
            keep[(start-left)//2::p] = False
        yield (left + 2*np.flatnonzero(keep)).tolist()


def levels(products):
    row = list(products)
    yield row
    while len(row) > 1:
        if len(row) % 2:
            row = row + [g.mpz(1)]
        row = [row[i]*row[i+1] for i in range(0, len(row), 2)]
        yield row


def leaves(primes):
    for j in range(0, len(primes), 64):
        yield g.mpz(prod(primes[j:j+64]))


def multiply(products):
    for row in levels(products):
        if len(row) == 1:
            return row[0]
    raise ValueError("Empty product tree")


def reduce_tree(value, tree):
    row = [value]
    for divisors in reversed(tree[:-1]):
        row = [row[i//2] % d for i, d in enumerate(divisors)]
    return row


def coefficients(period):
    """Rebuild R and v, then combine the three factors of F modulo all new primes."""
    m = 10**8 * prod(p for p in SMALL if p <= 4000)
    a = g.mpz(BASE)**GAP
    tail = multiply(multiply(leaves(block)) for block in blocks(4001, START))
    with ctx.workprec(110_000):
        drop = tail.bit_length()-ctx.prec
        enclosure = arb(fmpz(int(tail >> drop)), 1) * arb(2)**drop
        threshold = arb(10)**99_999_992 / (arb(BASE)**(POWER+GAP)*enclosure)
        first = 1 + int(threshold.floor().unique_fmpz())
        unit = pow(BASE, POWER+GAP, m) * int(tail % m) % m
        v = first + (pow(unit, -1, m)-first) % m
        assert v-m < threshold < v and v*unit % m == 1
    assert sha256(v.to_bytes((v.bit_length()+7)//8, "big")).hexdigest() == V_DIGEST
    reduced = tail % period
    del tail
    power = g.mpz(BASE)**POWER % period
    factor = (power * reduced % period) * v % period
    return factor, a, a % m, g.mpz(m)


def residues(primes, factor, a, r, m):
    tree = list(levels(leaves(primes)))
    assert factor < tree[-1][0]
    for value in (factor, a, r, m):
        parts = reduce_tree(value, tree)
        yield np.fromiter((int(parts[j//64] % p) for j, p in enumerate(primes)),
                          dtype=np.int64, count=len(primes))


def replay(primes, marked, factor, a, r, m):
    """Check the unique root by substitution for every seed and every prime."""
    f, slope, remainder, modulus = residues(primes, factor, a, r, m)
    p = np.asarray(primes, dtype=np.int64)
    step = f * modulus % p
    fixed = step == 0
    assert np.array_equal(fixed, f == 0)
    reciprocal = np.fromiter((pow(d, -1, prime) if d else 0
                              for d, prime in zip(step.tolist(), primes, strict=True)),
                             dtype=np.int64, count=len(primes))
    # Each unreduced product is below END**2. Since COUNT < p, the
    # representative in [0,p) is the only possible hit in [1,COUNT].
    assert max(COUNT, max(marked)) < p[0] and 2*END**2 < 2**63
    for n in marked:
        intercept = (1 + f * ((slope*n - remainder) % p)) % p
        root = -intercept * reciprocal % p
        # For p dividing F the candidate is always 1 mod p. Otherwise
        # test the root with the full expression rather than its inverse.
        value = (1 + f * ((slope*n - remainder + modulus*root) % p)) % p
        assert np.array_equal(value, fixed)
        take = (root > 0) & (root <= COUNT)
        hit = p[take]
        yield np.column_stack((hit, np.full_like(hit, n), root[take]))


def check_examples(first, counts):
    """Reproduce the line, square and longest run highlighted in the viewer."""
    line = {14_933_623 + 30_030*i for i in range(13)}
    center = 15_143_833
    square = {center + offset for offset in (0, 30_474, -30_474, 90_090, -90_090,
                                             120_564, -120_564, 59_616, -59_616)}
    def losses(sites):
        hit = np.isin(first[:, 1], sorted(sites))
        return np.bincount(first[hit, 2], minlength=COUNT+1)[1:]

    column = losses(line)
    magic = losses(square)
    kept = tuple(int(np.count_nonzero(x == 0)) for x in (column, magic, column+magic))
    assert kept == (818062, 870097, 745603)
    assert (np.flatnonzero(column >= 5)+1).tolist() == [88941] and column[88940] == 5
    assert (np.flatnonzero(counts == 7)+1).tolist() == [11208, 481415]
    # Each gap between successive struck boards consists of clear boards.
    stops = np.r_[0, np.flatnonzero(counts)+1, COUNT+1]
    lengths = np.diff(stops)-1
    assert lengths.max() == 21 and (stops[:-1][lengths == 21]+1).tolist() == [777608]
    print("Line, square, both clear", kept)
    print("Five hits on the line", first[first[:, 2] == 88941, :2].tolist())
    print("Longest clear run", int(stops[lengths.argmax()]+1), int(lengths.max()))


def report(parts):
    events = np.concatenate(parts).astype("<u4")
    events = events[np.lexsort((events[:, 2], events[:, 1], events[:, 0]))]
    print("All events", len(events), sha256(events.tobytes()).hexdigest())
    keys = events[:, 1].astype(np.uint64)*COUNT + events[:, 2]
    first = events[np.sort(np.unique(keys, return_index=True)[1])]
    print("Least events", len(first), sha256(first.tobytes()).hexdigest())
    counts = np.bincount(first[:, 2], minlength=COUNT+1)[1:]
    histogram = np.bincount(counts)
    assert sum(histogram) == COUNT and counts.sum() == len(first) and counts.max() <= 41
    print("Histogram", histogram.tolist())
    check_examples(first, counts)
    groups = []
    for i, total in enumerate(histogram):
        if not total:
            groups.append([0, 0, []])
            continue
        k = 1 + int(np.argmax(counts == i))
        sample = first[first[:, 2] == k, :2].tolist()
        assert len(sample) == i
        groups.append([int(total), k, sample])
    data = {"bound": END, "eliminated": len(first), "groups": groups}
    print("Viewer", json.dumps(data, separators=(",", ":")))


def main():
    setrlimit(RLIMIT_CPU, (120, getrlimit(RLIMIT_CPU)[1]))
    ctx.threads = 1
    start = process_time()
    marked = seeds()
    tree = list(levels(multiply(leaves(p)) for p in blocks(START+1, END)))
    factor, a, r, m = coefficients(tree[-1][0])
    reduced = reduce_tree(factor, tree)
    del tree, factor
    print("Reconstruction CPU", process_time()-start, flush=True)
    parts = []
    seen = 0
    for primes, part in zip(blocks(START+1, END), reduced, strict=True):
        parts.extend(replay(primes, marked, part, a, r, m))
        seen += len(primes)
    assert seen == 2_050_980
    print("Prime count", seen, "roots checked", seen*len(marked))
    report(parts)
    print("Total CPU", process_time()-start)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the checks")
    main()
