"""Offline reference for a signed two-residue shift-four join."""

from collections import defaultdict
from heapq import heapify, heappop, heappush
from math import gcd, prod
from random import Random

from flint import fmpz

from gfn_progression_t4 import axes, compile_axis


R = 1 << 87
L = 1 << 23
T = 1 << 96
TAGS = 1 << 31
WORD = 1 << 128
WIDE = T*WORD


def slots(code):
    return [i for shift in (0, 10, 20) if (i := (code >> shift) & 1023)]


def prepare(axis, reverse):
    seeds, _, codes, outputs, values = compile_axis(axis, reverse)
    rows = [slots(code) for code in outputs]
    members = defaultdict(set)
    for i, row in enumerate(rows):
        for slot in row:
            members[slot].add(i)
    heap = [(-len(ids), slot) for slot, ids in members.items()]
    heapify(heap)
    chosen = []
    while heap:
        negated, slot = heappop(heap)
        group = members[slot]
        if not group:
            continue
        if -negated != len(group):
            heappush(heap, (-len(group), slot))
            continue
        chosen.append(slot)
        for i in sorted(group):
            row = rows[i]
            for key in row:
                members[key].discard(i)
            row.remove(slot)
            row.insert(0, slot)
    assert set(chosen) == {row[0] for row in rows}
    live = {key for row in rows for key in row[1:]}
    if not reverse:
        live.update(range(1, seeds+1))
    # Preserve the 135 inverse groups and inverse of two across left insertion.
    ordinary = len(live)+(0 if reverse else 136)
    shared = 4*(2048+2400)+max(12288, 12*ordinary+16*len(chosen))
    print("Reverse, chosen, reused, ordinary, packed bytes", reverse, len(chosen),
          len(live.intersection(chosen)), ordinary, shared)
    return seeds, codes, values, rows, chosen


def preweight(x, multiplier, q, wide):
    v = (((wide*x % WIDE) >> 96)+1) % WORD
    raw = multiplier*x
    low = raw*pow(q, -1, T) % T
    u = (raw-low*q)//T+q
    assert 0 < u and 4096*u < 4097*q and (v*q-u) % WORD == 0
    return v, u


def terminal(weight, y, q, inverse):
    v, u = weight
    tag = ((v*y % WORD) >> 96) % TAGS
    raw = u*y
    z = (raw-(raw*inverse % T)*q)//T
    assert -q < z and 2048*z < q and tag == z*inverse % TAGS
    return tag


def evaluate(plan, reverse, q, multiplier, wide):
    seeds, codes, values, rows, chosen = plan
    inv_r = pow(R, -1, q)
    inverse = pow(q, -1, T)
    cache = [0]
    for code in codes[1:seeds+1]:
        base = (code & 65535)*(16 if code >> 31 else 1)
        cache.append(pow(base, -L if reverse else L, q)*R % q)
    for code in codes[seeds+1:]:
        a, b = slots(code)
        cache.append(cache[a]*cache[b]*inv_r % q)
    weights = {i: preweight(cache[i], multiplier, q, wide) for i in chosen}
    keys, tags = [], []
    for value, row in zip(values, rows, strict=True):
        y = cache[row[1]]
        if len(row) == 3:
            y = y*cache[row[2]]*inv_r % q
        key = pow(16*value, -L, q) if reverse else pow(value, L, q)
        assert (cache[row[0]]*y-key*R*R) % q == 0
        keys.append(key)
        tags.append(terminal(weights[row[0]], y, q, inverse))
    return keys, tags


def join(left, right, rotation, confirm):
    buckets = defaultdict(list)
    for i, tag in enumerate(left):
        value = (tag+rotation) % TAGS
        buckets[value >> 20].append((i, value))
    hits = set()
    walked = extra = checks = 0
    for j, tag in enumerate(right):
        a = (rotation-tag) % TAGS
        b = (a-1) % TAGS
        probes = {a >> 20, b >> 20}
        extra += len(probes)-1
        for bucket in probes:
            for i, stored in buckets[bucket]:
                walked += 1
                if stored == a or stored == b:
                    checks += 1
                    if confirm(i, j):
                        hits.add((i, j))
    return hits, checks, walked, extra


def stress(q):
    scale = T % q
    wide = scale*pow(q, -1, WIDE) % WIDE
    for x, expected in ((1, TAGS-1), (1 << 48, 0)):
        a, b = [terminal(preweight(t, scale, q, wide), x, q, pow(q, -1, T))
                for t in (x, q-x)]
        assert (a+b) % TAGS == expected
        hits, checks, walked, extra = join([a, a], [b], b, lambda i, j: i == 0)
        assert (hits, checks, walked, extra) == ({(0, 0)}, 2, 2, 1)


def run():
    left, right = [prepare(axis, bool(i)) for i, axis in enumerate(axes())]
    reduced = 18*(len(left[4])+len(right[4]))+9*4800
    print("Terminal limb products, original, replacement, reduction %", 24*4800,
          reduced, 100*(1-reduced/(24*4800)))
    assert 10*reduced <= 7*24*4800
    units = prod({p & 65535 for p in right[1][1:right[0]+1]})
    rng = Random(202612212924)
    for bits, start in [(b, 5) for b in (41, 46, 73, 79, 84)]+[(84, 7)]:
        q = 1+(start << (bits-3))
        while gcd(units, q) > 1 or bool(fmpz(q).is_prime()) != (start == 5):
            q += 1 << 24
        multiplier, rotation = rng.randrange(q), rng.randrange(TAGS)
        wide = multiplier*pow(q, -1, WIDE) % WIDE
        xs, a = evaluate(left, False, q, multiplier, wide)
        ys, b = evaluate(right, True, q, multiplier, wide)
        exact = defaultdict(list)
        for i, key in enumerate(xs):
            exact[key].append(i)
        target = {(i, j) for j, key in enumerate(ys) for i in exact.get(q-key, ())}

        def confirm(i, j):
            return pow(16*left[2][i]*right[2][j], L, q) == q-1

        hits, checks, walked, extra = join(a, b, rotation, confirm)
        assert hits == target
        print("Bits, q, hits, checks, walked, extra", bits, q, len(hits), checks, walked, extra)
        if bits == 84:
            stress(q)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable reference checks")
    run()
