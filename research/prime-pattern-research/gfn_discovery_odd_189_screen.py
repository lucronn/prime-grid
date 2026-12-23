"""Sign-matched roots for the 15-field, 189-term square and their exact shallow screen."""

from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from heapq import heapify, heappop, heappush
from itertools import combinations
from math import prod

import numpy as np

from gfn_discovery_odd_189 import H, R, banks, guard, progression
from gfn_discovery_odd_189_grid import axis_interval, candidates
from gfn_discovery_odd_supply import primes, roots, vector_power

K = 15
U = 71
SIZE = 2675
E = R << K
FERMAT = 65537
AXES = (
    "f5dc01d29a1a1e4806cdb6dbfb5019102de11a0af8fde8ecd6d1a2e5421f2a08",
    "c1a1f79e3a669b1dfe7e454b8984e0e251c6be02eb1d0ed5d7c60a1e5df1cbd2",
)
LIVE = "88c0aaeaa212f019b8890b542d08fe8ea228a6e54ec1b7e59981c39b3352c970"


def factor(n, trial):
    row = []
    for p in trial:
        if p*p > n:
            break
        while n % p == 0:
            row.append(p)
            n //= p
    if n > 1:
        row.append(n)
    return tuple(row)


def axes(q):
    tables = candidates(*axis_interval(q))
    trial = primes(12000)
    keys, rows = [], []
    for side in (1, 2):
        selected = tables[side, False][:SIZE]
        values = [v for _, v in selected]
        assert len(set(values)) == SIZE
        factors = [factor(v, trial) for v in values]
        signatures = set()
        for (p, v), row in zip(selected, factors, strict=True):
            assert pow(v, 32768, FERMAT) == FERMAT-1 and prod(row) == v and row[-1] == p
            private = tuple(a for a in row if a > 31)
            assert 3 not in row and private and len(set(private)) == len(private)
            assert all(trial.index(a) % 2 == side-1 for a in private)
            signatures.add(private)
        assert len(signatures) == SIZE
        data = np.array(values, dtype="<u8")
        digest = sha256(data.tobytes()).hexdigest()
        assert digest == AXES[side-1]
        print("Side, min, max, SHA-256", side, min(values), max(values), digest)
        rows.append(factors)
        keys.append(data)
    x, y = keys
    peak = guard(int(x.max())*int(y.max()), U, H+2, K)
    assert 100*peak < 99*q
    print("Max fraction of field product", peak/q)
    for _, v in tables[2, True][:SIZE]:
        assert pow(v, 32768, FERMAT) == 1
    positive = np.array([v for _, v in tables[2, True][:SIZE]], dtype=np.uint64)
    assert np.all(vector_power(positive*x % FERMAT, E, FERMAT) == FERMAT-1)
    return keys, rows


def shared_pairs(rows):
    """Greedily collapse the most widely shared pair across a set of monomials."""
    def pairs(row):
        return set(combinations(row, 2))

    current = [sorted(row) for row in rows]
    users = defaultdict(set)
    for index, row in enumerate(current):
        for pair in pairs(row):
            users[pair].add(index)
    heap = [(-len(matches), pair) for pair, matches in users.items() if len(matches) > 1]
    heapify(heap)
    while heap:
        neg_count, pair = heappop(heap)
        if -neg_count != len(users[pair]):
            continue
        a, b = pair
        yield a, b
        changed = set()
        for i in sorted(users[pair]):
            row = current[i]
            old = pairs(row)
            repeats = row.count(a)//2 if a == b else min(row.count(a), row.count(b))
            for _ in range(repeats):
                row.remove(a)
                row.remove(b)
                row.append(a*b)
            row.sort()
            new = pairs(row)
            for lost in old-new:
                users[lost].remove(i)
            for added in new-old:
                users[added].add(i)
            changed.update(old ^ new)
        for key in changed:
            if len(users[key]) > 1:
                heappush(heap, (-len(users[key]), key))
    assert all(len(ids) < 2 for ids in users.values())
    assert all(prod(row) == prod(source) for row, source in zip(current, rows, strict=True))
    yield from prefixes(current)


def prefixes(rows):
    for row in rows:
        first = row[0]
        for factor in row[1:]:
            yield first, factor
            first *= factor


def high_control(rows, inverse):
    """Count both assembly orders with identical seed powers and signed scale."""
    q = (25 << 78)+1
    assert pow(3, (q-1)//2, q) == q-1
    radix = 1 << 87
    unscale = pow(radix, -1, q)
    calls = 0

    def mul(x, y):
        nonlocal calls
        assert 0 <= x < q and 0 <= y < q
        calls += 1
        return x*y*unscale % q

    def raise_binary(x):
        for _ in range(K):
            x = mul(x, x)
        return x

    seeds = set().union(*rows)
    values = {}
    reductions = 0
    for p in sorted(seeds):
        if inverse:
            scale = -radix*pow(q, -1, p) % p
            raw, rem = divmod(radix+scale*q, p)
            assert rem == 0
            reductions += raw >= q
            v = raw % q
            cube = mul(mul(v, v), v)
            seventh = mul(mul(cube, cube), v)
            n21 = mul(mul(seventh, seventh), seventh)
            n63 = mul(mul(n21, n21), n21)
            n189 = mul(mul(n63, n63), n63)
        else:
            assert p**7 < q
            n189 = mul(p**7, radix**2 % q)
            for _ in range(3):
                n189 = mul(mul(n189, n189), n189)
        values[p] = raise_binary(n189)
    assert calls == (25 if inverse else 22)*len(seeds)
    if not inverse:
        # A negative key denotes multiplication by the common signed scale once.
        values[-1] = -raise_binary(mul(1 << U, radix**2 % q)) % q
        rows = [(-1, *row) for row in rows]
    seed_work = calls
    outputs = {prod(row) for row in rows}
    assert len(outputs) == SIZE and outputs.isdisjoint(values)
    prices = [seed_work+len(outputs)]
    print("Inverse, seeds, max, reductions, seed work", inverse, len(seeds), max(seeds),
          reductions, seed_work)
    for program in (prefixes, shared_pairs):
        calls = seed_work
        table = values.copy()
        for a, b in program(rows):
            assert a > 0 or b > 0
            if a*b not in table:
                table[a*b] = mul(table[a], table[b])
        for v in outputs:
            target = pow(abs(v), -E if inverse else E, q)
            if not inverse:
                target = -target*pow(2, U << K, q) % q
            assert table[v] == target*radix % q
        assert len(table)-len(values) == calls-seed_work
        print(program.__name__, "total, extra intermediates", calls, calls-prices[0])
        prices.append(calls)
    return prices


def screen(x, y):
    live = [(1 << SIZE)-1]*SIZE
    diagonal = np.ones(SIZE, dtype=bool)
    xs, ys = x.tolist(), y.tolist()
    total = 0
    for q in progression(K):
        shift = pow(2, U << K, q)
        direct = vector_power((x*y) % q, R, q) * pow(2, U, q) % q
        diagonal &= vector_power(direct, 1 << K, q) != q-1
        if not roots(q, K, R):
            continue
        left = vector_power(x, E, q) * shift % q
        right = q-vector_power(y, -E % (q-1), q)
        assert 0 < -E % (q-1) and np.all(right < q)
        buckets = {}
        for j, z in enumerate(right.tolist()):
            buckets[z] = buckets.get(z, 0) | (1 << j)
        for i, z in enumerate(left.tolist()):
            mask = buckets.get(z, 0)
            if mask:
                live[i] &= ~mask
                total += mask.bit_count()
                while mask:
                    bit = mask & -mask
                    j = bit.bit_length()-1
                    assert pow(xs[i]*ys[j], E, q)*shift % q == q-1
                    mask ^= bit
        if q == FERMAT:
            assert total == 0 and diagonal.all()
    assert diagonal.tolist() == [bool(row >> i & 1) for i, row in enumerate(live)]
    count = sum(row.bit_count() for row in live)
    digest = sha256(b"".join(row.to_bytes((SIZE+7)//8, "little") for row in live)).hexdigest()
    assert digest == LIVE and (total, count, int(diagonal.sum())) == (2_591_088, 4_977_306, 1816)
    print("All hits, unique losses, survivors, diagonal, SHA-256", total, SIZE**2-count,
          count, int(diagonal.sum()), digest)
    print("Projected quota at 81.773, pass", count*.9*32/81.773, count >= 4_588_851)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable product checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--screen", action="store_true")
    args = parser.parse_args()
    chosen, factors = axes(prod(banks()["all"][:15]))
    prices = [high_control(rows, i == 1) for i, rows in enumerate(factors)]
    floor, prefix, shared = map(sum, zip(*prices, strict=True))
    assert (floor, prefix, shared) == (10_013, 17_705, 15_968)
    print("Floor, prefix, shared, saved % vs prefix and 15364", floor, prefix, shared,
          100*(1-shared/prefix), 100*(1-shared/15364))
    if args.screen:
        screen(*chosen)
