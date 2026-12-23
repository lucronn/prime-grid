"""Compile square-grid modular powers into checked block-wide product layers."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from dataclasses import dataclass
from functools import cache
from hashlib import sha256
from math import ceil, gcd, isqrt, lcm, prod
from pathlib import Path

from gfn_family_square_census import MASKS, VARIABLE, geometry, parts, plan, split_column
from gfn_family_square_prune_stock import SELECTION
from structure import primes_through


ROWS = 2675
RADIX = 1 << 87
TABLE_WORDS = ROWS+2*1024+4
SLOT_MASK = 1023


@cache
def inventory(path):
    data = path.read_bytes()
    assert sha256(data).hexdigest() == MASKS[40]
    rows, columns = geometry()
    live = [int.from_bytes(data[i:i+375], "little") for i in range(0, len(data), 375)]
    assert len(rows) == len(live) == ROWS and len(columns) == 3000
    assert all(not mask & ~row.unique for row, mask in zip(rows, live, strict=True))
    multiple = lcm(*(row.m for row in rows))
    costs = []
    for p in primes_through(2017):
        if multiple % p == 0:
            continue
        support = sum(1 << j for j, y in enumerate(columns) if y % p == 0)
        if support:
            costs.append((sum((v & support).bit_count() for v in live), p))
    with redirect_stdout(None):
        reference = plan(rows, columns)
    return rows, columns, live, sorted(costs), reference


@cache
def selection(path, cuts):
    rows, columns, live, costs, reference = inventory(path)
    removed = prod(p for _, p in costs[:cuts])
    keep = tuple(j for j, c in enumerate(columns) if gcd(c, removed) == 1)
    mask = sum(1 << j for j in keep)
    total = sum((v & mask).bit_count() for v in live)
    assert total == {105: 3_684_621, 116: 3_612_720}[cuts]
    if cuts == 105:
        index = b"".join(j.to_bytes(2, "little") for j in keep)
        assert sha256(index).hexdigest() == SELECTION
    return rows, columns, keep, reference


class Graph:
    """Integer labels denote values before the common N-th power."""

    def __init__(self):
        self.labels = []
        self.depths = []
        self.parents = {}
        self.ladders = []
        self.memo = {}

    def ladder(self, prime, start, outputs):
        # Convert prime^(2^start) once, then store the requested N-th powers.
        base = prime**(1 << start)
        assert 0 < base < RADIX
        steps = []
        for k in outputs:
            node = len(self.labels)
            value = prime**(1 << k)
            self.labels.append(value)
            self.depths.append(0)
            self.memo[value] = node
            steps.append((21+k-start, node))
        self.ladders.append((base, steps))
        return steps[-1][1]

    def multiply(self, a, b, *, share=True):
        v = self.labels[a]*self.labels[b]
        depth = max(self.depths[a], self.depths[b])+1
        # A previously built equal product can have a longer critical path.
        if share and v in self.memo and self.depths[self.memo[v]] <= depth:
            return self.memo[v]
        node = len(self.labels)
        self.parents[node] = a, b
        self.labels.append(v)
        self.depths.append(depth)
        self.memo[v] = node
        return node

    def tree(self, nodes):
        levels = [nodes]
        while len(levels[-1]) > 1:
            current = levels[-1]
            levels.append([self.multiply(current[j], current[j+1]) if j+1 < len(current)
                           else current[j] for j in range(0, len(current), 2)])
        return levels

    def combine(self, nodes):
        return self.tree(nodes)[-1][0]

    def local(self, nodes):
        levels = self.tree(nodes)
        omit = [None]
        for group in reversed(levels[:-1]):
            updated = []
            for j in range(len(group)):
                outer = omit[j//2]
                if (j ^ 1) >= len(group):
                    updated.append(outer)
                elif outer is None:
                    updated.append(group[j ^ 1])
                else:
                    updated.append(self.multiply(outer, group[j ^ 1]))
            omit = updated
        return levels[-1][0], omit


def original(g, reference, keep, synthetic):
    seeds, products, scale, left, right = reference
    nodes = []
    for p in seeds:
        start = 1 if p == 2 or p in VARIABLE else 2
        if p == 5 and synthetic:
            five = g.ladder(p, 1, (0,))
            nodes.append(g.multiply(five, five))
        else:
            nodes.append(g.ladder(p, start, (int(p != 2),)))
    for i, (a, b) in enumerate(products, len(seeds)):
        node = g.multiply(nodes[a], nodes[b], share=False)
        if i == scale and synthetic:
            node = g.multiply(node, five)
        nodes.append(node)
    return ([(nodes[a], nodes[b]) for a, b in left] +
            [(nodes[right[j][1]], nodes[right[j][0]]) for j in keep])


def short_ladders(g, primes, synthetic):
    for p in primes:
        start = 1
        while p**(1 << (start+1)) < RADIX:
            start += 1
        if p == 2:
            outputs = (0, 1, 2, 3)
        elif p == 5 and synthetic:
            outputs = (0, 1)
        else:
            outputs = (1,)
        g.ladder(p, start, outputs)


def components(g, columns, primes):
    """Reuse the original three-layer factorization on the retained components."""
    triples = [split_column(y) for y in columns]
    pieces = {v for _, a, b in triples for v in (a, b)}
    depths = dict.fromkeys(primes, 0)
    for value in sorted(pieces | {4, 8, 16}):
        if value in depths:
            continue
        height, a, b = min((1+max(depths[a], depths[value//a]), a, value//a)
                           for a in range(2, isqrt(value)+1) if value % a == 0
                           and a in depths and value//a in depths)
        depths[value] = height
        g.multiply(g.memo[a*a], g.memo[b*b])
    return triples


def grouped_graph(g, rows, columns, keep, reference, synthetic):
    short_ladders(g, reference[0], synthetic)
    triples = components(g, columns, reference[0][:-58])
    variables = [g.memo[p*p] for p in VARIABLE]
    groups = [variables[i:i+16] for i in range(0, 58, 16)]
    totals, local = zip(*(g.local(v) for v in groups), strict=True)
    omissions = []
    for i, items in enumerate(local):
        # The two complete opposite groups always form a common subtree.
        opposite = 2 if i < 2 else 0
        remote = g.multiply(totals[opposite], totals[opposite+1])
        outside = g.multiply(remote, totals[i ^ 1])
        omissions.extend(g.multiply(v, outside) for v in items)
    fields = dict(zip(VARIABLE, omissions, strict=True))
    odd = (5, 7, 11, 13, 17)
    multiple = lcm(*(r.m for r in rows))
    assert multiple == 256*prod(odd)**2
    cofactors = {}
    for m in sorted({r.m for r in rows}):
        shift, part = parts(multiple//m)
        factors = [g.memo[p*p] for p in odd if part % p == 0]
        factors += [g.memo[1 << bit] for bit in (1, 2, 4, 8) if shift & bit]
        cofactors[m] = g.combine(factors)
    left = [(g.multiply(cofactors[r.m], fields[r.p]), fields[r.q]) for r in rows]

    # Six free leaves on the short branch hold 2^8 and five odd squares.
    # Two parallel copies of the whole product make the scale at depth 7.
    def branch(extra):
        last = g.combine(groups[-1]+extra)
        return g.combine([*totals[:3], last])

    common = branch([g.memo[256]] + [g.memo[p*p] for p in odd])
    scales = {}
    for k in (1, 2):
        extra = [g.memo[5]] if synthetic else []
        if k == 2:
            extra.append(g.memo[2])
        scales[k] = g.multiply(common, branch(extra))
    right = []
    for j in keep:
        k, a, b = triples[j]
        right.append((g.memo[b*b], g.multiply(scales[k], g.memo[a*a])))
    return left + right


@dataclass
class Schedule:
    keep: tuple[int, ...]
    seeds: list
    levels: list
    raw: list[int]
    transforms: list[int]
    terms: list
    slots: int

    @property
    def words(self):
        # Transform the low three words in place, with one extra high word each.
        return TABLE_WORDS+3*self.slots+len(self.transforms)

    @property
    def barriers(self):
        # Ladders, each product layer, terminal formatting, completed insertion.
        return len(self.levels)+3


def delay(levels, parents):
    """Only move nodes with enough slack, staying strictly before every reader."""
    caps = {1: 160, 2: 96, 3: 32, 4: 32, 5: 32, 6: 64, 7: 64}
    first_read = dict.fromkeys(levels, 9)
    counts = Counter(levels.values())
    for node, depth in levels.items():
        for parent in parents.get(node, ()):
            first_read[parent] = min(first_read[parent], depth)
    products = sum(counts[i] for i in range(1, 9))
    if products == 896:
        # Fill the last 24 unused lanes with independent terminal products.
        # The remaining seven levels then fit exactly fourteen warps.
        movable = [n for n, t in levels.items() if t == 1 and first_read[n] == 9]
        for node in movable[:24]:
            levels[node] = 8
            counts[1] -= 1
            counts[8] += 1
        caps[1] = 128
    for src in (5, 1):
        for node in levels:
            if counts[src] <= caps[src]:
                break
            if levels[node] != src:
                continue
            for dst in range(src+1, min(8, first_read[node])):
                if counts[dst] < caps[dst]:
                    levels[node] = dst
                    counts[dst] += 1
                    counts[src] -= 1
                    break
        assert counts[src] <= caps[src]
    assert max(levels.values()) == 8
    assert sum(ceil(counts[i]/32) for i in range(1, 9)) == ceil(products/32)


def allocate(g, pairs, keep, retime):
    """Free a slot only after the complete level of its last consumer."""
    raw, transformed = (sorted({v[side] for v in pairs}) for side in (0, 1))
    needed = set(raw+transformed)
    assert len(needed) == len(raw)+len(transformed)
    for node in reversed(g.parents):
        if node in needed:
            needed.update(g.parents[node])
    levels = {node: g.depths[node] for node in sorted(needed)}
    if retime:
        delay(levels, g.parents)
    last = {}
    for node, depth in levels.items():
        for x in g.parents.get(node, ()):
            assert levels[x] < depth
            last[x] = max(depth, last.get(x, 0))
    final = max(levels.values())
    for x in raw+transformed:
        last[x] = final+1
    slots = {}
    encoded = []
    active = set()
    peak = 0
    for depth in range(final+1):
        active = {n for n in active if last[n] >= depth}
        free = iter(sorted(set(range(1024)) - {slots[n] for n in active}))
        stage = []
        for node, phase in levels.items():
            if phase != depth:
                continue
            slots[node] = next(free)
            active.add(node)
            peak = max(peak, slots[node]+1)
            if depth:
                a, b = g.parents[node]
                stage.append(slots[a] | (slots[b] << 10) | (slots[node] << 20))
        if depth:
            encoded.append(stage)
    ladders = []
    for base, outputs in g.ladders:
        live = tuple((step, slots[node]) for step, node in outputs if node in needed)
        if live:
            ladders.append((base, live))
    ladders.sort(key=lambda row: -row[1][-1][0])
    first = {v: i for i, v in enumerate(raw)}
    second = {v: i for i, v in enumerate(transformed)}
    terms = [(first[a], second[b]) for a, b in pairs]
    return Schedule(keep, ladders, encoded, [slots[x] for x in raw],
                    [slots[x] for x in transformed], terms, peak)


def make(path, cuts, grouped, synthetic, *, retime=True):
    rows, columns, keep, reference = selection(path, cuts)
    g = Graph()
    if grouped:
        pairs = grouped_graph(g, rows, columns, keep, reference, synthetic)
    else:
        pairs = original(g, reference, keep, synthetic)
    return allocate(g, pairs, keep, grouped and retime)


def exact(p, rows, columns, synthetic):
    """Replay packed descriptors using positive integers with the N exponent removed."""
    slots = {}
    for base, outputs in p.seeds:
        assert 1 < base < RADIX
        for step, dst in outputs:
            value = base
            for _ in range(21-step):
                value = isqrt(value)
            if step < 21:
                assert value**(1 << (21-step)) == base
            else:
                value **= 1 << (step-21)
            assert dst not in slots and dst < p.slots
            slots[dst] = value
    for stage in p.levels:
        writes = {}
        reads = set()
        for code in stage:
            a, b, dst = code & SLOT_MASK, (code >> 10) & SLOT_MASK, code >> 20
            assert dst < p.slots and dst not in writes
            reads.update((a, b))
            writes[dst] = slots[a]*slots[b]
        assert writes.keys().isdisjoint(reads)
        slots.update(writes)
    assert len(set(p.raw+p.transforms)) == len(p.raw)+len(p.transforms)
    common = prod(VARIABLE)**4*lcm(*(r.m for r in rows))
    assert len(p.terms) == ROWS+len(p.keep)
    for i, (a, b) in enumerate(p.terms):
        value = slots[p.raw[a]]*slots[p.transforms[b]]
        if i < ROWS:
            assert value*rows[i].key == common
        else:
            assert value == common*columns[p.keep[i-ROWS]]*(5 if synthetic else 1)


def report(p):
    steps = [out[-1][0] for _, out in p.seeds]
    widths = list(map(len, p.levels))
    totals = [len(steps)+sum(steps), sum(widths)]
    warps = [sum(1+s for s in steps[::32]), sum(ceil(n/32) for n in widths)]
    print("Columns, ladders, squares", len(p.keep), len(steps), sorted(Counter(steps).items()))
    print("Widths", widths, "terms, raw, transformed", len(p.terms), len(p.raw), len(p.transforms))
    print("Product warps by level", [ceil(n/32) for n in widths],
          "separate pack and transform warps", ceil(len(p.raw)/32), ceil(len(p.transforms)/32))
    print("Scalar calls, warp calls", totals, sum(totals), warps, sum(warps))
    print("Slots, bytes, barriers", p.slots, 4*p.words, p.barriers)
    assert p.words <= 8192
    return sum(warps)


def main(path):
    for cuts in (105, 116):
        rows, columns, keep, _ = selection(path, cuts)
        print("Cuts", cuts, "block sizes, row and column iterations",
              [(n, ceil(ROWS/n), ceil(len(keep)/n)) for n in (256, 320, 384)])
        for synthetic in (False, True):
            control = make(path, cuts, False, synthetic)
            early = make(path, cuts, True, synthetic, retime=False)
            reduced = make(path, cuts, True, synthetic)
            for candidate in (control, early, reduced):
                exact(candidate, rows, columns, synthetic)
                assert len(candidate.seeds) == 363-cuts
            assert sum(map(len, early.levels)) == sum(map(len, reduced.levels))
            assert early.seeds == reduced.seeds
            print("Synthetic", synthetic, "original")
            baseline = report(control)
            print("Grouped, early")
            report(early)
            print("Grouped, delayed")
            improved = report(reduced)
            assert improved <= baseline and len(reduced.levels) <= 8


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all schedule checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("mask", type=Path)
    main(parser.parse_args().mask)
