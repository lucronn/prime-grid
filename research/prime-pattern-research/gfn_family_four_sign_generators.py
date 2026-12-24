"""Share powered factors between primitive directions of the signed screen."""

from argparse import ArgumentParser
from bisect import bisect_left, bisect_right
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from math import ceil, isqrt
from pathlib import Path
from time import perf_counter, process_time

import numpy as np
from flint import fmpz

import gfn_family_four_sign_margin as margin
import gfn_family_four_sign_recount as census
from gfn_family_four_sign_window import first_weight


LIVE = "6c04037d3ff2cb8a592e7fcb1014b669e76764b2b74a5353064463b200709170"
M = census.M


def largest_factors(bound):
    sieve = np.ones(bound+1, dtype=np.int32)
    for p in range(2, bound+1):
        if sieve[p] == 1:
            sieve[p::p] = p
    return sieve.tolist()


def factors(n, largest):
    result = []
    while n > 1:
        p = largest[n]
        assert p > 1 and n % p == 0
        result.append(p)
        n //= p
    return tuple(reversed(result))


@cache
def generator(p):
    """Return a small pair of norm p or −p, or the unit for key 1."""
    if p == 1:
        return 1, 1
    assert p % 8 in (1, 7)
    for b in range(1, isqrt(p)+1):
        for square in (2*b*b+p, 2*b*b-p):
            if square > 0:
                a = isqrt(square)
                if a*a == square:
                    return a, b
    raise AssertionError(f"No generator for {p}")


def direction(a, b, largest):
    """Strip sqrt(2), then factor and recompose the exact remaining pair."""
    if a % 2 == 0:
        a, b = b, a//2
    assert a % 2
    x, y = a, b
    terms = []
    for p in factors(abs(a*a-2*b*b), largest):
        u, v = generator(p)
        norm = u*u-2*v*v
        assert abs(norm) == p
        for sign in (1, -1):
            c, d = x*u-2*y*sign*v, y*u-x*sign*v
            if c % p == d % p == 0:
                terms.append(sign*p)
                x, y = c//norm, d//norm
                break
        else:
            raise AssertionError((x, y, p))
    assert abs(x*x-2*y*y) == 1
    units = []
    while y:
        sign = 1 if x*y > 0 else -1
        x, y = 2*sign*y-x, sign*x-y
        units.append(sign)
    assert abs(x) == 1
    terms = tuple(units+terms)
    u, v = 1, 0
    for value in terms:
        r, s = generator(abs(value))
        if value < 0:
            s = -s
        u, v = u*r+2*v*s, u*s+v*r
    assert (u, v) in ((a, b), (-a, -b)) and terms
    return terms


class Graph:
    """Intern ordered products. A negative reference swaps the two embeddings."""

    def __init__(self, words):
        self.bases = sorted({abs(t) for word in words for t in word})
        sources = {p: i for i, p in enumerate(self.bases, 1)}
        pairs = {}
        self.outputs = []
        for word in words:
            side = 1 if word[0] > 0 else -1
            current = sources[abs(word[0])]
            for t in word[1:]:
                factor = side*sources[abs(t)]*(1 if t > 0 else -1)
                key = current, factor
                current = pairs.setdefault(key, len(sources)+len(pairs)+1)
            self.outputs.append(side*current)
        self.products = list(pairs)

    def split(self, q, rho, shared_norms):
        # Two orientations of each basis element. The negative indices
        # run from the far end of the array, disjoint from positive ones.
        values = [0]*(2*(len(self.bases)+len(self.products))+1)
        for i, p in enumerate(self.bases, 1):
            a, b = generator(p)
            offset = b*rho % q
            values[i] = pow((a+offset) % q, M, q)
            values[-i] = pow((a-offset) % q, M, q)
            if p in shared_norms:
                shared_norms[p] = values[i]*values[-i] % q
        for i, (a, b) in enumerate(self.products, len(self.bases)+1):
            values[i] = values[a]*values[b] % q
            values[-i] = values[-a]*values[-b] % q
        return [(values[j], values[-j]) for j in self.outputs]

    def rational(self, q, shared_norms):
        assert self.bases[0] == 2
        # Invert the powered bases together, so a split pair can supply p^M.
        inputs = [pow(2, M//2, q)]
        inputs.extend(shared_norms[p] if p in shared_norms else pow(p, M, q)
                      for p in self.bases[1:])
        values = [0]+batch_inverse(inputs, q)
        half = values[1]
        values[1] = half*half % q
        for a, b in self.products:
            values.append(values[a]*values[b] % q)
        return [values[j] for j in self.outputs], half


def batch_inverse(values, q):
    prefix = [values[0]]
    for v in values[1:]:
        prefix.append(prefix[-1]*v % q)
    remaining = pow(prefix[-1], q-2, q)
    for i in reversed(range(1, len(values))):
        prefix[i] = remaining*prefix[i-1] % q
        remaining = remaining*values[i] % q
    prefix[0] = remaining
    return prefix


def charge(directions, scales, tags):
    # Include forming both roots from the eighth root and moving one
    # power of sqrt(2) to the scale key. At most 168 products for q-2.
    signed = 45*len(directions.bases)+2*len(directions.products)
    rational = 25*len(scales.bases)-3+168+len(scales.products)
    return signed+rational+2*tags+3


def inventory(path, upper=38):
    assert upper in (36, 38) and (path is None or upper == 38)
    a, b, norm, limits, index, s = census.census()
    live = np.load(path) if path else census.screen(a, b, index, s, 25, upper)
    assert live.shape == (2, len(s)) and live.dtype == np.bool_
    weight = first_weight(limits[:, :3], index, s)
    count = live.sum(axis=0, dtype=np.uint8)
    if upper == 38:
        assert sha256(live.tobytes()).hexdigest() == LIVE
        stock, pairs = margin.SIGNED_STOCK, margin.PAIRS
    else:
        stock, pairs = (1_368_070, 1_829_363, 1_829_485), 1_775_663
    assert (count == 2).sum() == pairs
    assert tuple(int(count[weight == k].sum()) for k in range(3)) == stock
    largest = largest_factors(max(int(norm.max()), int(s.max())))
    words = [direction(int(x), int(y), largest) for x, y in zip(a, b, strict=True)]
    return a, b, index, s, weight, count, largest, words, live


def select(args):
    a, b, index, s, weight, count, largest, words, live = inventory(args.live)
    top = np.array([abs(w[-1]) for w in words])
    jobs = ceil(F(margin.SCALAR_JOBS*675*100, 683*99))
    demand = ceil(F(jobs*101, 100))
    target = ceil((demand+2)/margin.RETENTION)
    print("Adverse jobs, buffered demand, needed shallow stock", jobs, demand, target)
    best = None
    largest_scale = int(s.max())
    caps = sorted({c << j for j in range(7) for c in (2048, 3072) if c << j <= largest_scale} | {largest_scale})
    for cap in [*caps, None]:
        usable = (s <= cap) & (count > 0) if cap else count > 0
        available = np.bincount(index[usable], weights=count[usable], minlength=len(a)).astype(np.int64)
        totals = np.bincount(top, weights=available).astype(np.int64).cumsum()
        if totals[-1] < target:
            print("Scale cap, insufficient stock", cap, totals[-1])
            continue
        bound = int(np.searchsorted(totals, target)) if cap else int(top.max())
        active = (available > 0) & (top <= bound)
        selected = usable & active[index]
        stock = tuple(int(count[selected & (weight == k)].sum()) for k in range(3))
        projected = tuple(int(n*margin.RETENTION) for n in stock)
        assert sum(stock) == totals[bound] and sum(projected) >= demand
        row_ids = np.flatnonzero(active)
        # bit zero marks directions with a stripped sqrt(2).
        keys = 2*s[selected]+(a[index[selected]] % 2 == 0)
        tags = np.flatnonzero(np.bincount(keys)).tolist()
        scales = sorted(set(t//2 for t in tags))
        left = Graph([words[j] for j in row_ids])
        right = Graph([factors(t, largest) for t in scales])
        price = charge(left, right, len(tags))
        prior = 22*(2*len(row_ids)+len(scales))
        print("Cap, bound, stock, projections, D S tags, split inputs/products, scale inputs/products, prior, cost",
              cap, bound, stock, projected, len(row_ids), len(scales), len(tags),
              len(left.bases), len(left.products), len(right.bases), len(right.products), prior, price)
        candidate = price, cap or int(s.max()), bound
        if best is None or candidate < best[0]:
            best = (candidate, row_ids, scales, tags, left, right)
    key, rows, scales, tags, left, right = best
    print("Frozen products, scale and prime caps", key)
    return panel(key[0], a, b, index, s, rows, scales, tags, left, right, live)


def panel(price, a, b, index, s, rows, scales, tags, left, right, live):
    # Exercise the complete raw subgraph on these endpoints, including old strikes.
    row_map = np.full(len(a), -1, dtype=np.int32)
    row_map[rows] = np.arange(len(rows))
    tag_map = np.full(2*int(s.max())+2, -1, dtype=np.int32)
    tag_map[tags] = np.arange(len(tags))
    d = row_map[index]
    t = tag_map[2*s+(a[index] % 2 == 0)]
    inside = (d >= 0) & (t >= 0)
    raw = [(int(a[i]), int(b[i])) for i in rows]
    masks = live[0, inside].astype(np.uint8)+2*live[1, inside].astype(np.uint8)
    return price, raw, scales, tags, left, right, d[inside], t[inside], masks


def keyed(q, zeta, i, tags, scale_values, half):
    """Two targets per (scale, ramified factor), canonicalized at the join."""
    offsets = zeta, zeta*half % q
    keys = []
    for tag in tags:
        target = offsets[tag & 1]*scale_values[tag//2] % q
        keys.append((target, target*i % q))
    return keys


def shared(q, zeta, i, rho, scales, tags, left, right, overlap):
    shared_norms = dict.fromkeys(overlap)
    directions = left.split(q, rho, shared_norms)
    values, half = right.rational(q, shared_norms)
    return directions, keyed(q, zeta, i, tags, dict(zip(scales, values, strict=True)), half)


def direct(q, zeta, i, rho, raw, scales):
    directions = []
    for a, b in raw:
        offset = b*rho % q
        directions.append((pow((a+offset) % q, M, q), pow((a-offset) % q, M, q)))
    values = [pow(r, M, q) for r in batch_inverse(scales, q)]
    v = [zeta*x % q for x in values]
    return directions, [(x, x*i % q) for x in v]


def join(raw, tags, d, t, new, q):
    """Restrict each equal-key list to the contiguous allowed scale interval."""
    lookup = {}
    for j, pair in enumerate(new[1]):
        for turn, target in enumerate(pair):
            key = tags[j] % 2, min(target, q-target)
            lookup.setdefault(key, []).append((j, turn, target))
    breaks = np.searchsorted(d, np.arange(len(raw)+1)).tolist()
    rank = []
    starts = [0, 0]
    for tag in tags:
        rank.append(starts[tag % 2])
        starts[tag % 2] += 1
    observed = np.zeros((2, len(d)), dtype=bool)
    comparisons = 0
    for row, pair in enumerate(new[0]):
        start, stop = breaks[row:row+2]
        low, high = int(t[start]), int(t[stop-1])
        assert rank[high]-rank[low]+1 == stop-start
        stripped = int(raw[row][0] % 2 == 0)
        for side, value in enumerate(pair):
            matches = lookup.get((stripped, min(value, q-value)))
            if not matches:
                continue
            lo = bisect_left(matches, (low,))
            hi = bisect_right(matches, (high, 2))
            for j in range(lo, hi):
                tag, turn, target = matches[j]
                pos = start+rank[tag]-rank[low]
                assert d[pos] == row and t[pos] == tag
                sign = side ^ turn ^ int(value != target)
                observed[sign, pos] = True
                comparisons += 1
    return observed, comparisons


def confirm(q, rho, raw, scales, tags, d, t, old, new):
    """Check the full factorized join and independently evaluate both norm signs."""
    roots = pow(rho, M, q)
    for (a, _), expected, pair in zip(raw, old[0], new[0], strict=True):
        actual = tuple(x*roots % q for x in pair) if a % 2 == 0 else pair
        assert actual == expected
    keymap = dict(zip(scales, old[1], strict=True))
    for tag, pair in zip(tags, new[1], strict=True):
        actual = tuple(x*roots % q for x in pair) if tag & 1 else pair
        assert actual == keymap[tag//2]

    observed, comparisons = join(raw, tags, d, t, new, q)
    # Compare the tagged join on the actual incidence list with direct powers.
    rows = np.array(old[0], dtype=np.uint64)
    keys = np.array([keymap[tag//2] for tag in tags], dtype=np.uint64)
    hits = np.zeros((2, len(d)), dtype=bool)
    for side in (0, 1):
        for start in range(0, len(d), 1 << 16):
            part = slice(start, start+(1 << 16))
            x = rows[d[part], side]
            v, w = keys[t[part]].T
            hits[side, part] |= (x == v) | (x == q-w)
            hits[1-side, part] |= (x == w) | (x == q-v)
    assert np.array_equal(hits, observed)
    probes = np.unique(np.r_[np.flatnonzero(observed.any(axis=0)),
                             np.linspace(0, len(d)-1, 4096, dtype=int)])
    for j in probes:
        a, b = raw[d[j]]
        scale = tags[t[j]]//2
        live = census.direct_norm(a*scale, b*scale, q)
        assert tuple(~observed[:, j]) == live
    return observed, len(probes), comparisons


def replay(data, reuse=False):
    price, raw, scales, tags, left, right, d, t, masks = data
    overlap = set(left.bases).intersection(right.bases) if reuse else set()
    assert charge(left, right, len(tags))-21*len(overlap) == price
    primes = [q for q in range(8*M+1, 2**38, 8*M) if fmpz(q).is_prime()]
    assert len(primes) == 628
    totals = np.zeros((2, 2, 2))
    for number, q in enumerate(primes[:4]+primes[-4:]):
        zeta = census.primitive_root8(q)
        i = zeta*zeta % q
        rho = (zeta-i*zeta) % q
        assert rho*rho % q == 2 and pow(zeta, 4, q) == q-1
        outputs = [None, None]
        for order in (0, 1):
            for pos in (0, 1):
                mode = (number+order+pos) % 2
                cpu, wall = process_time(), perf_counter()
                if mode:
                    result = shared(q, zeta, i, rho, scales, tags, left, right, overlap)
                else:
                    result = direct(q, zeta, i, rho, raw, scales)
                totals[(order+number) % 2, mode] += (process_time()-cpu, perf_counter()-wall)
                if order:
                    assert result == outputs[mode]
                outputs[mode] = result
        hits, probes, comparisons = confirm(q, rho, raw, scales, tags, d, t, *outputs)
        assert not np.any((hits[0]+2*hits[1]) & masks)
        print("Prime, signed hits, norm probes, matching keys", q, int(hits.sum()), probes, comparisons)
    print("Raw edges, prior ladders, charged products", len(d), 22*(2*len(raw)+len(scales)), price)
    for order, times in enumerate(totals):
        print("Power lists, lead, prior CPU/wall, shared CPU/wall, ratios", order,
              *times[0], *times[1], *(times[0]/times[1]))
    print("Power lists pooled", *totals.sum(axis=0).flatten())
    # This counts only modular products in this specific implementation.
    squares = 44*len(left.bases)+22*(len(right.bases)-len(overlap))+85
    units = 18*squares+21*(price-squares)
    years = F(units*margin.prime_floor(), margin.YEAR*margin.SERVICE)*margin.RESERVE
    print("Ideal service, squares, products, units, reserved years", squares, price-squares, units, float(years))
    for yield_rate in (F(1), F(99, 100)):
        jobs = ceil(margin.SCALAR_JOBS*675/(683*yield_rate))
        for target in (margin.SCALAR_BILL, margin.WORKING):
            extra = target-margin.REST*jobs/margin.SCALAR_JOBS-years
            tie = (target-years)*margin.SCALAR_JOBS/(margin.REST*jobs)
            print("Yield, target, margin at parity, tie", *(float(x) for x in (yield_rate, target, extra, tie)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic assertions")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--live", type=Path, help="Optional verified 38-bit boolean array")
    data = select(cli.parse_args())
    replay(data)
