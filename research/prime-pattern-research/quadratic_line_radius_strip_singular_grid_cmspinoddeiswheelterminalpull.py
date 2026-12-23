"""One pooled coefficient through normalized unary lifts, with exact probe counts."""

from collections import Counter, defaultdict
from functools import cache
from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlycheck import positive_pairs, rectangle, trim


def trunc(poly, limit):
    if limit < 0:
        return 0
    return poly & ((1 << (limit+1))-1)


def indices(poly):
    while poly:
        bit = poly & -poly
        yield bit.bit_length()-1
        poly ^= bit


def multiply(p, q, limit):
    p, q = trunc(p, limit), trunc(q, limit)
    if p.bit_count() > q.bit_count():
        p, q = q, p
    out = 0
    for k in indices(p):
        out ^= q << k
    return trunc(out, limit)


def dilate(poly, power, limit):
    out = 0
    for n in indices(trunc(poly, limit//power)):
        out |= 1 << (n*power)
    return out


def reverse(poly, limit):
    if limit < 0:
        return 0
    return int(format(trunc(poly, limit), "0"+str(limit+1)+"b")[::-1], 2)


def unit_inverse(parent, limit):
    # I = P I^2 over F_2, with unit constant. Each stage doubles precision.
    inverse = 1
    shift = 1
    while shift <= limit:
        inverse = multiply(inverse, dilate(parent, shift, limit), limit)
        shift *= 2
    return inverse


@cache
def unary(m, a, limit):
    # Emit both signs without solving any conic. The origin is unique.
    out = 1
    for sign in (-1, 1):
        k = 1
        while (degree := k*(m*k//2+sign*a)) <= limit:
            out ^= 1 << degree
            k += 1
    return out


def normalized_root(z, c, limit):
    # l = z^2 + x^c l^2. Bitsets keep the exact degree offset.
    root = 0
    scale = 1
    while (shift := c*(scale-1)) <= limit:
        root ^= dilate(z, 2*scale, limit-shift) << shift
        scale *= 2
    return root


class Splits:
    """Track full requested prefixes, merging identical series across branches."""

    def __init__(self, literal):
        self.literal = literal
        self.values = {}
        self.limits = {}
        self.pairs = {}

    def read(self, kind, m, a, n):
        if n < 0:
            return 0
        key = kind, m, a
        if self.limits.get(key, -1) >= n:
            return trunc(self.values[key], n)
        c = m//2-a
        if kind == "root":
            z = self.read("z", m, a, n//2)
            value = normalized_root(z, c, n)
        elif kind == "inverse":
            parent = unary(m, a, n)
            value = unit_inverse(parent, n)
            self.pairs[key] = sum(1+(n-k)//2 for k in indices(parent))-1
        elif kind == "numerator":
            u = unary(m, c, n)
            v = dilate(unary(4, 1, n//m), m, n)
            value = multiply(u, v, n)
            self.pairs[key] = sum(trunc(u, n-i).bit_count() for i in indices(v))
        elif self.literal:
            assert kind == "z"
            num = self.read("numerator", m, a, n)
            inv = self.read("inverse", m, a, n)
            value = multiply(num, inv, n)
            self.pairs[key] = sum(n+1-i for i in indices(num))
        elif kind == "product":
            y = self.read("y", m, a, n)
            root = self.read("root", m, a, n)
            value = multiply(y, root, n)
            self.pairs[key] = (n+1)*(n+2)//2
        elif kind == "sum":
            y = self.read("y", m, a, n)
            value = y ^ (self.read("product", m, a, n-c) << c)
        elif m == 4:
            value = dilate(unary(4, 1, n//4), 4, n)
        else:
            parent = min(a, c)
            near = a == parent
            source = "product" if near == (kind == "z") else "sum"
            return self.read(source, m//2, parent, n)
        self.limits[key] = n
        self.values[key] = value
        return value

    def profile(self):
        counts = defaultdict(Counter)
        for key, n in self.limits.items():
            kind = key[0]
            counts[kind]["reads"] += n+1
            counts[kind]["ones"] += self.values[key].bit_count()
            counts[kind]["max"] = max(counts[kind]["max"], n)
            counts[kind]["pairs"] += self.pairs.get(key, 0)
        return {kind: dict(row) for kind, row in counts.items()}


def grid(d):
    size = 12*d
    found = {}
    for h in range(1, size, 2):
        if h % 8 not in (1, 7):
            continue
        lo, hi = rectangle(2*h//size, 1, 1)
        stride = (hi-lo)*size//8
        for sign, edge in ((1, lo), (-1, -hi)):
            first = edge*size//4
            for t in range(first+1, first+stride, 4):
                norm = h*h-2*t*t
                if norm % (2*d) != d-1 or norm % 3 != 1:
                    continue
                block = (t, t+stride)
                keep = trim(block, h, size)
                row = (h, block, tuple(keep))
                if not keep:
                    found.setdefault(("empty",), row)
                    continue
                found.setdefault(("first", sign, h % 8), row)
                found["last", sign] = row
                if len(keep) == 2:
                    found.setdefault(("double", sign), row)
    first = [v for k, v in found.items() if k[0] == "first"]
    assert len(first) == 4
    return first, list(dict.fromkeys(found.values()))


def norms(rows, subset=(0, 1), linear=False):
    result = []
    for h, block, clipped in rows:
        for i in subset:
            if block[i] in clipped:
                n = h*h-2*block[i]**2
                if linear:
                    n += 2*(block[i]-block[0])**2
                result.append(n)
    return result


def polynomial(norm_list):
    word = 0
    for n in norm_list:
        assert n % 8 == 7
        word ^= 1 << ((n-7)//8)
    return word


def leaf_weights(weights, depth, omit=False):
    m = 4 << depth
    result = {}
    for a in range(1, m//2, 2):
        offset = 0 if omit else (a*a-1)//8
        # Read each possible coefficient of the chosen parent only once.
        value = weights >> offset
        result[a] = int(bin(value)[2:][::-1][::1 << depth][::-1], 2)
    return result


def pull(weights, depth, splits, stats, omit=False):
    # The leaf indices refer to H_{a,M}, with q^(a^2) removed.
    active = leaf_weights(weights, depth, omit)
    for level in range(depth-1, -1, -1):
        m = 4 << level
        parent = {}
        for a in range(1, m//2, 2):
            c = m//2-a
            even = dilate(active[a], 2, weights.bit_length())
            odd = dilate(active[m-a], 2, weights.bit_length()) << c
            together = even ^ odd
            end = together.bit_length()-1
            if end < c:
                parent[a] = even
                continue
            root = splits.read("root", m, a, end-c)
            length = end-c
            source = reverse(together, end)
            update = reverse(multiply(source, root, length), length)
            parent[a] = even ^ update
            stats["transposed products"] += 1
            stats["transposed pairs"] += sum(length+1-i for i in indices(trunc(source, length)))
        active = parent
    return active[1]


def projection(poly, residue, step):
    return sum(1 << i for i in range(residue, poly.bit_length(), step) if (poly >> i) & 1)


def verify(rows, depth, stats, profile=False, subset=(0, 1)):
    targets = norms(rows, subset)
    query = polynomial(targets)
    k = query.bit_length()-1
    pairs = sum(len(positive_pairs(n, 1, 6)) for n in targets)
    direct = pairs % 2
    stats["queries"] += 1
    if k < 0:
        stats["cancelled or empty"] += 1
        assert direct == 0
        return
    step = 1 << depth
    base = unary(4, 1, k)
    second = dilate(unary(4, 1, k//6), 6, k)
    mask = reverse(query, k)
    supplied = multiply(second, mask, k)
    weights = reverse(supplied, k)
    assert (base & weights).bit_count() % 2 == direct
    stats["weights before"] += weights.bit_count()

    literal = Splits(True)
    ladder = Splits(False)
    costs = Counter()
    comparison = pull(weights, depth, literal, Counter())
    result = pull(weights, depth, ladder, costs)
    assert result == comparison
    assert (result & base).bit_count() % 2 == direct
    stats["weights after"] += result.bit_count()
    stats["input terms after"] += (result & base).bit_count()
    stats["input terms before"] += (weights & base).bit_count()
    product = multiply(base, supplied, k)
    section = projection(product, k % step, step)
    inverse = unit_inverse(base, k)
    expected = multiply(section, inverse, k)
    assert reverse(result, k) == expected
    stats["inverse omitted"] += section != expected
    stats["direct ones"] += direct
    stats["position costs"] += len(targets)
    stats["actual pairs"] += pairs
    # An arbitrary changed input distinguishes the projection operator
    # from the identity restricted to the true unary series.
    changed = trunc(1 ^ (base << 3) ^ (second << 5), k)
    transformed = projection(multiply(changed, inverse, k), 0, step)
    assert (result & changed).bit_count() % 2 == (reverse(product, k) & transformed).bit_count() % 2
    stats["changed response"] += ((weights ^ result) & changed).bit_count() % 2
    if depth == 2:
        missing = pull(weights, depth, Splits(False), Counter(), True)
        stats["wrong offset"] += (missing & base).bit_count() % 2 != direct
        wrong = sum(len(positive_pairs(n, 1, 6)) for n in norms(rows, subset, True))
        stats["wrong quadratic"] += wrong % 2 != direct
    if profile:
        print("Cost", max(h for h, _, _ in rows), "depth", depth, "K", k,
              "positions", len(targets), "pairs", pairs, "before/after",
              (weights.bit_count(), result.bit_count(), (result & base).bit_count()),
              dict(costs))
        print("Literal", literal.profile())
        print("Ladder", ladder.profile())


def run():
    for d in (16, 32, 64):
        first, rows = grid(d)
        stats = Counter()
        print("Grid", d, "first", first)
        for depth in range(1, 5):
            verify(first, depth, stats, True)
            for row in rows:
                for subset in ((0,), (1,), (0, 1)):
                    verify([row], depth, stats, subset=subset)
            verify(rows, depth, stats)
            verify(rows+[rows[0]], depth, stats)
        print("Grid checks", d, dict(stats))
        unary.cache_clear()


if __name__ == "__main__":
    run()
