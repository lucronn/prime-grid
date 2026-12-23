"""Rebuild the parity-assisted grid and audit its shallow population and clustering."""

from bisect import bisect_right
from collections import defaultdict
from decimal import Decimal as D, localcontext
from hashlib import sha256
from heapq import heapify, heappop, heappush
from itertools import combinations
from math import comb, prod
from typing import NamedTuple

import numpy as np
from flint import fmpz

from gfn_aligned_octet_axes import harmonic, packed
from gfn_aligned_octet_supply import HIGH, LOW, N, fields
from gfn_discovery_parity_check import RATIO
from structure import progression_primes


SIZE = 2675
PRIMES = tuple(q for q in fields() if 810_024_961 <= q <= 1_103_626_241)
T = prod(PRIMES[:6])
VARIABLE = PRIMES[6:]
GEOMETRY = "6d96e8aa86aaa09a809f5c2561418043e312e4e28098d7b7fc324ebcef2d503f"
SCREENED = "01951c72c65dd630f4901a1462c95ba81b7b9d22f7fa45d90dc4578d4ad49312"


class Row(NamedTuple):
    pair: tuple[int, int]
    d: int
    key: int
    raw: int
    unique: int


def axis():
    assert len(VARIABLE) == 58 and N == 1 << 21
    triples = [(prod(VARIABLE[i] for i in group), group)
               for group in combinations(range(4, len(VARIABLE)), 3)]
    return sorted(triples, reverse=True)[1800:1800+SIZE]


def select(columns):
    """Lazy maximum coverage, with one history of selected pairs per multiplier."""
    containing = [0]*len(VARIABLE)
    faces = defaultdict(list)
    for j, (_, triple) in enumerate(columns):
        for i, p in enumerate(triple):
            containing[p] |= 1 << j
            faces[triple[:i]+triple[i+1:]].append((p, j))
    swap = defaultdict(int)
    for choices in faces.values():
        for p, j in choices:
            for other, _ in choices:
                swap[p, other] |= 1 << j

    ascending = [x for x, _ in reversed(columns)]
    heap = []
    for a, b in combinations(range(len(VARIABLE)), 2):
        pair = VARIABLE[a]*VARIABLE[b]
        lo = -(-LOW//(pair*ascending[-1]))
        hi = min(T//(RATIO*LOW), HIGH//(pair*ascending[0]))
        disjoint = ~(containing[a] | containing[b])
        for d in range(lo+lo%2, hi+1, 2):
            if d % 3 == 0:
                continue
            key = d*pair
            start = SIZE-bisect_right(ascending, min(HIGH, T//(RATIO*d))//key)
            stop = SIZE-bisect_right(ascending, (LOW-1)//key)
            if start < stop:
                raw = ((1 << stop)-(1 << start)) & disjoint
                if raw:
                    heap.append((-raw.bit_count(), pair, d, a, b, raw, raw))
    heapify(heap)
    neighbors = defaultdict(list)
    prior = defaultdict(int)
    rows = []
    while len(rows) < SIZE:
        _, pair, d, a, b, raw, bits = heappop(heap)
        # A previous pair can share one field with this pair, or be disjoint.
        for p in neighbors[d, a]:
            bits &= ~swap.get((p, b), 0)
        for p in neighbors[d, b]:
            bits &= ~swap.get((p, a), 0)
        for p, _ in faces[a, b]:
            bits &= ~prior[d, p]
        negative = -bits.bit_count()
        if negative > heap[0][0]:
            heappush(heap, (negative, pair, d, a, b, raw, bits))
            continue
        assert bits
        rows.append(Row((a, b), d, d*pair, raw, bits))
        neighbors[d, a].append(b)
        neighbors[d, b].append(a)
        for p, j in faces[a, b]:
            prior[d, p] |= 1 << j
    assert len({r.key for r in rows}) == SIZE
    assert {r.d for r in rows} == {d for d in range(458, 639, 2) if d % 3}
    raw = sum(r.raw.bit_count() for r in rows)
    unique = sum(r.unique.bit_count() for r in rows)
    digest = sha256(packed((r.unique for r in rows), SIZE)).hexdigest()
    print("Admissible, distinct, geometry SHA-256", raw, unique, digest)
    assert (raw, unique, digest) == (6_324_871, 5_801_814, GEOMETRY)
    return rows


def screen(columns, rows):
    live = [r.unique for r in rows]
    moduli = progression_primes(2*N, (1 << 32)-1)
    assert len(moduli) == 96
    assert moduli == [q for q in range(2*N+1, 1 << 32, 2*N) if fmpz(q).is_prime()]
    zero_x = zero_y = 0
    for q in moduli:
        hits = defaultdict(int)
        for i, (x, _) in enumerate(columns):
            power = pow(x, N, q)
            if power:
                hits[power] |= 1 << i
            else:
                zero_x += 1
        for j, row in enumerate(rows):
            if row.key % q:
                live[j] &= ~hits.get(-pow(row.key, -N, q) % q, 0)
            else:
                zero_y += 1
    assert (zero_x, zero_y) == (1169, 492)
    removed = 0
    for j, row in enumerate(rows):
        # Sample a set bit of the noncontiguous mask before looking at its result.
        candidates = row.unique >> (137*j % SIZE)
        offset = 137*j % SIZE if candidates else 0
        candidates = row.unique >> offset
        index = offset+(candidates & -candidates).bit_length()-1
        base = columns[index][0]*row.key
        survives = all(pow(base, N, q) != q-1 for q in moduli)
        assert row.unique >> index & 1 and survives == bool(live[j] >> index & 1)
        removed += int(not survives)
    digest = sha256(packed(live, SIZE)).hexdigest()
    count = sum(map(int.bit_count, live))
    print("Zero keys, direct checks and rejections", zero_x, zero_y, SIZE, removed)
    print("32-bit survivors, SHA-256", count, digest)
    assert 0 < removed < SIZE and (count, digest) == (4_701_323, SCREENED)
    return live


def unpack(masks):
    bits = np.frombuffer(packed(masks, SIZE), dtype=np.uint8).reshape(SIZE, -1)
    return np.unpackbits(bits, axis=1, count=SIZE, bitorder="little").view(np.bool_)


def family_ranks(columns, rows, active):
    """Yield selected columns and their five-set ranks in stable multiplier order."""
    triples = np.array([triple for _, triple in columns], dtype=np.int32)
    lookup = np.array([[comb(i, k) for i in range(len(VARIABLE))] for k in range(1, 6)],
                      dtype=np.int32)
    # Stable sort preserves the greedy ownership order within each d.
    for j in sorted(range(SIZE), key=lambda i: rows[i].d):
        row = rows[j]
        mask = active[j]
        indices = np.empty((5, int(mask.sum())), dtype=np.int32)
        indices[:3] = triples[mask].T
        indices[3:] = np.asarray(row.pair)[:, None]
        indices.sort(axis=0)
        assert (np.diff(indices, axis=0) > 0).all()
        rank = lookup[np.arange(5)[:, None], indices].sum(axis=0)
        yield j, mask, rank


def clusters(columns, rows, live):
    """Verify every owner independently via combinatorial ranks of sorted five-sets."""
    size = comb(len(VARIABLE), 5)
    seen = np.zeros(size, dtype=np.int16)
    multiplicity = np.zeros(size, dtype=np.uint8)
    raw_bits = unpack(r.raw for r in rows)
    live_bits = unpack(live)
    for j, mask, rank in family_ranks(columns, rows, raw_bits):
        row = rows[j]
        fresh = seen[rank] != row.d
        seen[rank] = row.d
        unique = np.zeros(SIZE, dtype=np.bool_)
        unique[mask] = fresh
        assert int.from_bytes(np.packbits(unique, bitorder="little"), "little") == row.unique
        assert not (live_bits[j] & ~unique).any()
        multiplicity[rank[live_bits[j, mask]]] += 1
    hist = np.bincount(multiplicity)
    moments = tuple(sum(int(count)*m**k for m, count in enumerate(hist) if m)
                    for k in (0, 1, 2, 4))
    assert moments[1] == sum(map(int.bit_count, live)) and len(hist)-1 <= 32
    print("Distinct five-sets, jobs, squared and fourth weights, max multiplicity",
          *moments, len(hist)-1)
    return moments


def check_signs(columns, rows, live):
    # For q = 1 mod 8 the power of two has positive sign, so the existing
    # 512-shift oracle applies to the whole odd core, including repeated factors.
    odd_rows = [(row.key//(row.d & -row.d), row.pair) for row in rows]
    draws = 1 << 20
    bands, count, upper = harmonic(columns, odd_rows, live, seed=20261221933,
                                   draws=draws, depths=[82], exponent=27)[82]
    assert bands == 51
    for u in (upper-1, upper):
        assert (u-count-count*(D(u)/count).ln() >= 27) == (u == upper)
    fraction = (-D(1024*bands*upper)/(1023*draws)).exp()
    diagnostic = D(".90")*32/D("81.773")
    print("Sign-model lower fraction, diagnostic fraction", round(fraction, 12),
          round(diagnostic, 12))
    assert fraction > diagnostic


def study():
    columns = axis()
    rows = select(columns)
    live = screen(columns, rows)
    moments = clusters(columns, rows, live)
    check_signs(columns, rows, live)
    return columns, rows, live, moments


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable census checks")
    with localcontext() as context:
        context.prec = 60
        study()
