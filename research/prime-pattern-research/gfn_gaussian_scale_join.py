"""Replay the smooth scale grid with one folded, exact 96-bit chained table."""

from array import array
from collections import Counter, defaultdict
from hashlib import sha256
from math import gcd, isqrt
from random import Random

import numpy as np
from flint import ctx, fmpz
from gmpy2 import jacobi, mpz, powmod_base_list

from gfn_gaussian_scale_screen import (CHECKPOINT, H, M, SIZE, TRACE, direct, gaussian_seed,
                                       grid, progression_primes)
from gfn_strided_mask import ALL, PRIMES, STOP, WIDTH

BUCKETS = 2048
NONE = 4095
LIMIT = 1 << 84
STREAM = 1 << 15
SLOTS = SIZE+634
RECORD = 12
TEMP = 256
EXTRA = 3072
BYTES = 2*BUCKETS+RECORD*(SLOTS+TEMP)+EXTRA
COMPOSITE = 78812994116517889


def compile_plan(plan, stream):
    """Allocate whole batches before releasing inputs, then name retained slots by row."""
    seeds, nodes, raw, names = plan
    pairs = list(zip(raw[seeds:seeds+2*nodes:2], raw[seeds+1:seeds+2*nodes:2], strict=True))
    outputs = raw[seeds+2*nodes:]
    uses = Counter(x for pair in pairs for x in pair)
    assert len(set(outputs)) == SIZE and set(outputs).isdisjoint(uses)
    assert set(uses) | set(outputs) == set(range(seeds+nodes))
    levels = defaultdict(list)
    depth = [0]*seeds
    for index, (a, b) in enumerate(pairs, seeds):
        depth.append(1+max(depth[a], depth[b]))
        if uses[index]:
            levels[depth[-1]].append(index)
    row = {node: i for i, node in enumerate(outputs)}
    offset = SIZE if stream else 0
    slots = list(range(offset, offset+seeds))
    slots.extend([None]*nodes)
    high = offset+seeds
    free = []
    products = []
    batches = []
    for layer in [*map(levels.get, sorted(levels)), outputs]:
        for start in range(0, len(layer), 32):
            group = layer[start:start+32]
            batches.append(len(group))
            for index in group:
                a, b = pairs[index-seeds]
                if stream and index in row:
                    target = STREAM+row[index]
                elif free:
                    target = free.pop()
                else:
                    target = high
                    high += 1
                slots[index] = target
                products.append((slots[a], slots[b], target))
            for index in group:
                for src in pairs[index-seeds]:
                    uses[src] -= 1
                    if not uses[src]:
                        free.append(slots[src])
    assert high <= SLOTS and not any(uses.values())
    # A global slot permutation preserves every live interval and batch boundary.
    remap = dict(zip((slots[i] for i in outputs), range(SIZE))) if not stream else {}
    spare = iter(range(SIZE, high))
    if not stream:
        assert len(remap) == SIZE
        for i in range(high):
            if i not in remap:
                remap[i] = next(spare)
    initial = [(names[x], remap.get(i, i)) for i, x in enumerate(raw[:seeds], offset)]
    code = array("H", (remap.get(v, v) for op in products for v in op))
    assert code.itemsize == 2 and len(code) == 3*nodes
    program_bytes = 4*seeds+len(code)*2+len(batches)
    print("Stream, seeds, products, levels, batches, peak incl retained, static bytes",
          stream, seeds, nodes, len(levels)+1, len(batches), high, program_bytes)
    return initial, code, bytes(batches)


def bucket(key, q):
    value = min(key, q-key)
    # Fold the high limb into a 64-bit multiplicative hash. Equality is checked in full.
    return (((value ^ (value >> 64))*0x9E3779B97F4A7C15) >> 53) & (BUCKETS-1)


class Scratch:
    def __init__(self, q):
        if not 1 < q < LIMIT or not q % 2:
            raise ValueError("modulus outside odd 84-bit range")
        self.q = q
        self.visits = 0
        self.longest = 0
        storage = memoryview(bytearray(BYTES))
        self.head = storage[:2*BUCKETS].cast("H")
        self.head[:] = array("H", [NONE])*BUCKETS
        self.words = storage[2*BUCKETS:2*BUCKETS+RECORD*SLOTS]

    def write(self, i, word):
        self.words[RECORD*i:RECORD*(i+1)] = word.to_bytes(RECORD, "little")

    def read(self, i):
        return int.from_bytes(self.words[RECORD*i:RECORD*(i+1)], "little")

    def compute(self, plan, seed_value):
        initial, code, batches = plan
        for name, slot in initial:
            self.write(slot, seed_value(name))
        ops = iter(code)
        for size in batches:
            for _ in range(size):
                a, b, dst = next(ops), next(ops), next(ops)
                value = self.read(a)*self.read(b) % self.q
                if dst >= STREAM:
                    yield dst-STREAM, value
                else:
                    self.write(dst, value)
        assert next(ops, None) is None

    def link(self):
        for row in range(SIZE):
            key = self.read(row)
            assert 0 < key < self.q
            h = bucket(key, self.q)
            self.write(row, key | (self.head[h] << 84))
            self.head[h] = row

    def probe(self, col, key):
        row = self.head[bucket(key, self.q)]
        count = 0
        while row != NONE:
            word = self.read(row)
            stored = word & (LIMIT-1)
            if stored == key:
                yield row, col
            elif stored == self.q-key:
                yield row, col ^ 1
            row = word >> 84
            count += 1
        self.visits += count
        self.longest = max(self.longest, count)


def gate(q, counts, trial=PRIMES):
    if q <= 1 or q >= LIMIT or (q-1) % (4*M):
        raise ValueError("invalid progression position")
    if gcd(q, ALL) > 1 or isqrt(q)**2 == q:
        return None
    for probes, base in enumerate(trial, 1):
        if pow(q, (base-1)//2, base) == base-1:
            counts["probes"] += probes
            counts["max probes"] = max(counts["max probes"], probes)
            break
    else:
        base = 2
        while jacobi(base, q) == 1:
            base += 1
        if gcd(base, q) > 1:
            return None
        counts["fallback"] += 1
    assert jacobi(base, q) == -1
    exponent = (q-1)//4
    counts["products"] += exponent.bit_length()+exponent.bit_count()-1
    counts["unmasked"] += 1
    j = pow(base, exponent, q)
    if j*j % q == q-1:
        return j
    return None


def matches(table, j, plans, oracle=None):
    q = table.q
    assert j*j % q == q-1 and gcd(q, ALL) == 1
    target = -j*pow(2, -H*M//2, q) % q

    def rational(p):
        return target if p == 3 else pow(p, -M, q)

    def gaussian(p):
        a, b = gaussian_seed(p)
        return pow(a+b*j, M, q)

    left, right = plans
    assert not list(table.compute(left, rational))
    if oracle:
        assert all(table.read(i) == x for i, x in enumerate(oracle[0]))
    table.link()
    for col, key in table.compute(right, gaussian):
        if oracle:
            assert key == oracle[1][col]
        yield from table.probe(col, key)


def census(plans):
    marks = np.zeros((SIZE, SIZE), dtype="<u2")
    counters = Counter()
    total = visits = longest = peak = 0
    for index, q in enumerate(progression_primes(4*M, 1 << 36), 1):
        j = gate(q, counters)
        assert j and fmpz(q).is_prime()
        table = Scratch(q)
        before = total
        for r, c in matches(table, j, plans):
            total += 1
            if not marks[r, c]:
                marks[r, c] = index
        peak = max(peak, total-before)
        visits += table.visits
        longest = max(longest, table.longest)
        if index in (24, 313):
            digest = sha256(marks).hexdigest()
            count = int(np.count_nonzero(marks == 0))
            print("Primes, hits, survivors, visits, longest, max hits, SHA",
                  index, total, count, visits, longest, peak, digest)
            reference = (883464, 4936349, CHECKPOINT) if index == 24 else (1495964, 4438595, TRACE)
            assert (total, count, digest) == reference
    assert index == 313
    print("Shallow gate", dict(counters))


def endpoints():
    rng = Random(20261221562)
    counts = Counter()
    sample = []
    for bits, expected in zip((73, 79, 84, 74, 80, 83), (342, 303, 290, 320, 308, 278), strict=True):
        first = WIDTH*rng.randrange(2**(bits-25)//WIDTH, min(2**(bits-24), STOP)//WIDTH)
        passes = []
        for k in range(first, first+WIDTH):
            q = 1+4*M*k
            j = gate(q, counts)
            if gcd(q, ALL) == 1:
                assert (j is not None) == bool(fmpz(q).is_prime())
            if j is not None:
                passes.append((q, j))
        assert len(passes) == expected
        sample.extend((passes[0], passes[-1]))
    hard = 1+4*M*685409733129975
    j = gate(hard, Counter())
    assert j == 7145140643623608088483
    sample.append((hard, j))
    assert len(set(sample)) == 13
    assert (counts["unmasked"], counts["probes"], counts["max probes"], counts["products"]) == (
        6064, 12190, 13, 629534)
    print("High gate", dict(counts))
    return sample


def reference(q, j, scales, points):
    field = mpz(q)
    target = -j*pow(2, -H*M//2, q) % q
    forward = powmod_base_list(scales, M, field)
    left = [target*pow(int(v), -1, q) % q for v in forward]
    right = [int(x) for x in powmod_base_list([a+b*j for a, b in points], M, field)]
    lookup = defaultdict(list)
    for i, key in enumerate(left):
        lookup[key].append(i)
    expected = []
    for col, key in enumerate(right):
        for value, output in ((key, col), (q-key, col ^ 1)):
            expected.extend((i, output) for i in lookup.get(value, ()))
    return (left, right), sorted(expected)


def audit(plans, scales, points):
    visits = longest = hits = 0
    for q, j in endpoints():
        table = Scratch(q)
        oracle, expected = reference(q, j, scales, points)
        found = sorted(matches(table, j, plans, oracle))
        assert found == expected
        visits += table.visits
        longest = max(longest, table.longest)
        hits += len(found)
    print("13 high controls, visits, max chain, hits", visits, longest, hits)
    q = COMPOSITE
    assert q == 167772161*469762049 and gcd(ALL, q) == 1
    j = pow(1248190652319399, (q-1)//4, q)
    assert j == 13389686892275265
    row = scales.index(3990308)
    for root, included in ((j, False), (3154046265014573, True)):
        oracle, expected = reference(q, root, scales, points)
        found = sorted(matches(Scratch(q), root, plans, oracle))
        assert found == expected and ((row, 2357) in found) == included
        assert all(direct(scales[r], points[c], q) for r, c in found)
        print("CRT root, hits, columns at 3990308", root, len(found),
              [c for r, c in found if r == row])


def limited(rows, capacity):
    output = []
    for item in rows:
        if len(output) == capacity:
            return None
        output.append(item)
    return output


def controls():
    q = LIMIT-1
    table = Scratch(q)
    for row in range(SIZE):
        table.write(row, 1 if row % 2 == 0 else q-1)
    table.link()
    assert limited(table.probe(6, 1), SIZE-1) is None
    rows = limited(table.probe(6, 1), SIZE)
    assert sorted(rows) == [(r, 6+(r % 2)) for r in range(SIZE)]
    assert table.longest == SIZE
    assert gate(1+4*M, Counter()) is None
    assert gate(167772161**2, Counter()) is None
    assert gate(167772161, Counter(), ()) is not None
    try:
        Scratch(LIMIT+1)
    except ValueError:
        pass
    else:
        raise AssertionError("out-of-range residue accepted")
    print("Forced duplicate chain, overflow recovery, mask, square, fallback, width OK", len(rows))


def main():
    assert NONE > SIZE and BYTES <= 48*1024
    print("Scratch bytes, spare", BYTES, 48*1024-BYTES)
    controls()
    scales, points, left, right = grid()
    plans = compile_plan(left, False), compile_plan(right, True)
    audit(plans, scales, points)
    census(plans)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with checks enabled")
    with ctx.workprec(160):
        main()
