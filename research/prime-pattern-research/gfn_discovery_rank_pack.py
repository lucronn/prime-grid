"""Certify the maximum number of grid cells local to disjoint seed groups."""

from collections import Counter
from itertools import permutations

import numpy as np

from gfn_discovery_keys_check import axis


WIDTHS = (2, 3, 4, 5, 8, 12, 16)
UNIT = 1 << 20


def axes():
    left = axis(237377, 247389, "c98cbd4f9399fef0f03897715e61960b2a0b8e19a1595a6b38704109ad450067")
    right = axis(219468, 228725, "e7f94c6abccefc732f30178f96856263cd828d8bf22699f39e92eee942f4a9d9")
    seeds = sorted({p for key in (left | right).values() for p in key})
    position = {p: i for i, p in enumerate(seeds)}
    assert len(seeds) == 304
    return [tuple(sorted(position[p] for p in row)) for row in (left | right).values()]


def project_keys(values, key, count):
    """Project the entries of each key onto its probability simplex."""
    offset = (np.bincount(key, values)-1)/count
    for _ in range(int(count.max())):
        positive = values-offset[key] > 0
        if positive.all():
            break
        update = (np.bincount(key, values*positive)-1)/np.bincount(key, positive)
        if np.max(abs(update-offset)) < 1e-13:
            break
        offset = update
    return np.maximum(0, values-offset[key])


class Routing:
    """Direct each nonsingleton key's mass along arcs between its own seeds."""

    def __init__(self, supports):
        self.n = max(max(row) for row in supports)+1
        self.single = np.zeros(self.n, dtype=np.int64)
        self.rows = []
        for row in supports:
            assert len(row) == len(set(row)) and len(row) >= 1
            if len(row) == 1:
                self.single[row[0]] += 1
            else:
                self.rows.append(row)
        pairs = {}
        key, arc = [], []
        for i, row in enumerate(self.rows):
            for pair in permutations(row, 2):
                key.append(i)
                arc.append(pairs.setdefault(pair, len(pairs)))
        self.pairs = list(pairs)
        self.key, self.arc = np.asarray(key), np.asarray(arc)
        self.source = np.array([p for p, _ in pairs])
        self.count = np.bincount(self.key)

    def solve(self, width, steps=220):
        """Find a fractional routing. Only the subsequent integer check is trusted."""
        key, arc, src = self.key, self.arc, self.source
        k = width-1
        degree = np.bincount(src, minlength=self.n)
        scale = float(k)
        edge_step = scale/(1+np.bincount(arc))
        vertex_step = scale/k
        edge_weight = vertex_step/edge_step
        mass = 1/self.count[key]
        threshold = np.zeros(self.n)
        edge_price = np.zeros(len(src))
        price = np.zeros(self.n)
        over_mass, over_threshold = mass, threshold
        for _ in range(steps):
            trial = edge_price+edge_step*(np.bincount(arc, over_mass)-over_threshold[src])
            target = price+vertex_step*(self.single+k*over_threshold)
            # Each edge price lies between zero and its source's price.
            price = np.maximum(0, target/(1+vertex_step))
            for _ in range(12):
                high = trial > price[src]
                load = np.bincount(src, trial*high*edge_weight, minlength=self.n)
                num = np.bincount(src, high*edge_weight, minlength=self.n)
                update = np.maximum(0, (target+load)/(1+vertex_step+num))
                if np.max(abs(price-update)) < 1e-10:
                    break
                price = update
            edge_price = np.clip(trial, 0, price[src])
            new_mass = project_keys(mass-edge_price[arc]/scale, key, self.count)
            direction = np.bincount(src, edge_price, minlength=self.n)-k*price
            new_threshold = np.maximum(0, threshold+direction/(scale*(degree+k)))
            over_threshold = 2*new_threshold-threshold
            over_mass = 2*new_mass-mass
            threshold, mass = new_threshold, new_mass
        return mass

    def verify(self, mass, widths):
        """Rebuild all arc memberships and charge each key at least one full unit."""
        integer = np.ceil(UNIT*mass).astype(np.int64)
        assert integer.min() >= 0 and integer.max() <= UNIT+1
        traffic = [Counter() for _ in range(self.n)]
        cursor = 0
        for key, support in enumerate(self.rows):
            total = 0
            for p, q in permutations(support, 2):
                assert self.key[cursor] == key and self.pairs[self.arc[cursor]] == (p, q)
                value = int(integer[cursor])
                traffic[p][q] += value
                total += value
                cursor += 1
            assert UNIT <= total <= UNIT+len(support)**2
        assert cursor == len(integer)
        result = {}
        for h in widths:
            loads = sorted((int(self.single[p])*UNIT+sum(sorted(row.values(), reverse=True)[:h-1])
                            for p, row in enumerate(traffic)), reverse=True)
            total = sum(sum(loads[i:i+h])**2 for i in range(0, self.n, h))
            result[h] = total//(4*UNIT**2)
        return result

def occupied(rows, split, groups):
    """Count raw presentations within groups, including repetitions and powers."""
    labels = {p: group for group, block in enumerate(groups) for p in block}
    degree = [Counter(), Counter()]
    for i, row in enumerate(rows):
        colors = {labels[p] for p in row}
        if len(colors) == 1:
            degree[int(i >= split)][colors.pop()] += 1
    return sum(n*degree[1][color] for color, n in degree[0].items())


def controls():
    # Repeated keys, two singletons, a shared prime and a support too wide for pairs.
    rows = [(0,), (1, 2), (1, 2), (0, 3, 4), (5, 6), (1,), (2, 3), (1, 2), (4, 5, 6)]
    model = Routing(rows)
    limits = model.verify(model.solve(3, 40), (2, 3, 4))
    checked = Counter()
    best = Counter()

    def visit(p, groups):
        if p == 7:
            size = max(map(len, groups))
            if size > 1:
                count = occupied(rows, 5, groups)
                assert count <= limits[size]
                checked[size] += 1
                best[size] = max(best[size], count)
            return
        for i, group in enumerate(groups):
            if len(group) < 4:
                visit(p+1, groups[:i]+[group+[p]]+groups[i+1:])
        visit(p+1, groups+[[p]])

    visit(0, [])
    print("Small partitions, attainable, upper", sorted(checked.items()), sorted(best.items()), limits)


def certify():
    rows = axes()
    counts = Counter(p for row in rows for p in row)
    seeds = sorted(counts, key=lambda p: (-counts[p], p))
    assert len(rows) == 4800 and len(seeds) == 304 and max(map(len, rows)) == 5
    model = Routing(rows)
    bounds = {}
    for h, widths in ((5, (2, 3, 4, 5)), (8, (8, 12)), (16, (16,))):
        bounds.update(model.verify(model.solve(h), widths))
    for h in WIDTHS:
        groups = [seeds[i:i+h] for i in range(0, len(seeds), h)]
        actual = occupied(rows, 2400, groups)
        assert actual <= bounds[h]
        print("Width, frequency partition, certificate", h, actual, bounds[h])
    return bounds


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the packing checks")
    controls()
    certify()
