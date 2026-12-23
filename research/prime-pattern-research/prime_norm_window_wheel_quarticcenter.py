"""Product, addition and dependency counts for a three-point cyclic square."""

from collections import Counter
from itertools import combinations_with_replacement
from random import Random

from prime_norm_window_wheel_quarticprice import old, split_catalog


class Circuit:
    """Straight-line scalar operations. Inputs 0..5 hold x,y,z and 6 holds a root."""

    def __init__(self):
        self.ops = []

    def emit(self, op, x, y):
        self.ops.append((op, x, y))
        return 6+len(self.ops)

    def add(self, x, y):
        return self.emit("+", x, y)

    def sub(self, x, y):
        return self.emit("-", x, y)

    def mul(self, x, y):
        return self.emit("*", x, y)

    def double(self, x):
        return self.add(x, x)

    def plus(self, x, y):
        return self.add(x[0], y[0]), self.add(x[1], y[1])

    def minus(self, x, y):
        return self.sub(x[0], y[0]), self.sub(x[1], y[1])

    def square(self, x):
        a, b = x
        return self.mul(self.sub(a, b), self.add(a, b)), self.double(self.mul(a, b))


def seven(g, x, y, z):
    total = g.square(g.plus(g.plus(x, y), z))
    a, b = g.minus(x, y)
    c, d = g.minus(y, z)
    lo, hi = g.sub(a, b), g.add(a, b)
    aa = g.mul(lo, hi)
    ee = g.mul(g.add(lo, c), g.add(hi, d))
    bb = g.mul(g.sub(c, d), g.add(c, d))
    cc = g.mul(g.sub(a, d), g.add(b, c))
    dd = g.mul(g.add(a, d), g.sub(b, c))
    w = g.sub(cc, dd)
    r = g.sub(aa, bb), g.add(cc, dd)
    j = g.add(bb, w), g.sub(g.double(g.sub(ee, aa)), w)
    h = g.plus(r, j)
    return (g.plus(g.plus(total, r), h), g.plus(g.minus(total, r), j),
            g.minus(g.minus(total, j), h))


def eight(c, x, y, z):
    total = c.square(c.plus(c.plus(x, y), z))
    d0 = c.square(c.minus(y, z))
    d1 = c.square(c.minus(x, y))
    d2 = c.square(c.minus(x, z))
    diff = c.minus(d1, d0), c.minus(d2, d1), c.minus(d0, d2)
    return tuple(c.minus(c.plus(total, diff[j]), diff[j-1]) for j in range(3))


def ten(c, x, y, z, *, halve):
    def transform(a, b, d):
        s = c.plus(b, d)
        t = c.plus(a, s)
        if halve:
            base = c.minus(a, tuple(c.emit("/", v, v) for v in s))
        else:
            base = c.minus(c.plus(a, a), s)
            t = c.plus(t, t)
        # Slot 6 contains sqrt(3)/2 for ordinary or sqrt(3) for doubled.
        delta = c.mul(c.sub(d[1], b[1]), 6), c.mul(c.sub(b[0], d[0]), 6)
        return t, c.plus(base, delta), c.minus(base, delta)

    freq = transform(x, y, z)
    a, b, d = transform(*(c.square(t) for t in freq))
    return a, d, b


def build(kernel, **kwargs):
    graph = Circuit()
    outputs = kernel(graph, (0, 1), (2, 3), (4, 5), **kwargs)
    return graph.ops, outputs


def count(ops, outputs):
    costs = Counter(op for op, _, _ in ops)
    depth = [0]*7
    products = [0]*7
    last = {}
    for i, (op, x, y) in enumerate(ops, 7):
        depth.append(1+max(depth[x], depth[y]))
        products.append((op == "*")+max(products[x], products[y]))
        last[x] = last[y] = i
    for pair in outputs:
        for z in pair:
            last[z] = len(depth)
    # Last-use operands can be overwritten. Retain all outputs to the end.
    peak = max(sum(j <= i < end for j, end in last.items())
               for i in range(6, len(depth)))
    return costs["*"], costs["+"]+costs["-"], costs["/"], max(depth), max(products), peak


def evaluate(graph, data, p=None, root=None):
    ops, outputs = graph
    values = [v for pair in data for v in pair]+[root]
    for op, x, y in ops:
        a, b = values[x], values[y]
        if op == "+":
            z = a+b
        elif op == "-":
            z = a-b
        elif op == "*":
            z = a*b
        else:
            assert op == "/" and p and 0 <= a < p
            z = (a+(a & 1)*p)//2
        values.append(z % p if p else z)
    return [(values[i], values[j]) for i, j in outputs]


def rotate(pair, k):
    a, b = pair
    return ((a, b), (-b, a), (-a, -b), (b, -a))[k % 4]


def reference(data, phase):
    """Ordinary ordered-pair convolution reduced by Z^3 = i^phase."""
    out = [(0, 0)]*3
    for i, (a, b) in enumerate(data):
        for j, (c, d) in enumerate(data):
            wrap, index = divmod(i+j, 3)
            x, y = rotate((a*c-b*d, a*d+b*c), phase*wrap)
            out[index] = out[index][0]+x, out[index][1]+y
    return out


def polynomial_checks(graphs):
    # A homogeneous quadratic in six variables is fixed by six unit
    # vectors and their 15 distinct pairwise sums over the integers.
    checks = 0
    for i, j in combinations_with_replacement(range(6), 2):
        row = [int(k in (i, j)) for k in range(6)]
        data = list(zip(row[::2], row[1::2]))
        expected = [(3*a, 3*b) for a, b in reference(data, 0)]
        for graph in graphs:
            assert evaluate(graph, data) == expected
            checks += 1
    print("integer coefficient probes", checks)


def field_checks(graphs):
    rng = Random(786432)
    checks = faults = 0
    for p, order, root, roots in split_catalog(3, [1])[1]:
        assert len(set(roots)) == 4 and (p+1) % (3 << 33) == 0
        real, imag = old.power(root, order//3, p)
        assert (2*real+1) % p == 0 and (4*imag*imag-3) % p == 0
        probes = [[(0, 0), (1, 0), (0, 0)], [(0, 0), (0, 0), (1, 0)],
                  [(p-1, 0), (p-2, 1), (1, p-1)], [(p-1, p-1)]*3]
        probes.extend([(rng.randrange(p), rng.randrange(p)) for _ in range(3)]
                      for _ in range(128))
        for phase in range(4):
            for data in probes:
                expected = reference(data, phase)
                pre = [tuple(z % p for z in rotate(pair, -j*phase))
                       for j, pair in enumerate(data)]
                for label, graph, scale in graphs:
                    gamma = imag if label == "10 half" else 2*imag % p
                    result = evaluate(graph, pre, p, gamma)
                    actual = [tuple(z % p for z in rotate(pair, j*phase))
                              for j, pair in enumerate(result)]
                    truth = [(scale*a % p, scale*b % p) for a, b in expected]
                    assert actual == truth
                    if data == probes[0]:
                        assert [actual[0], actual[2], actual[1]] != truth
                        faults += 1
                    checks += 1
    print("field checks and detected order swaps", checks, faults)


def replay():
    graphs = [("7", build(seven), 3), ("8", build(eight), 3),
              ("10 half", build(ten, halve=True), 3), ("10 double", build(ten, halve=False), 24)]
    print("kernel, scale, products, add/sub, halves, depth, product depth, live scalars")
    for (label, graph, scale), expected in zip(graphs, ((7, 42, 0), (8, 40, 0),
                                                        (10, 33, 4), (10, 41, 0)), strict=True):
        costs = count(*graph)
        assert costs[:3] == expected
        print(label, scale, *costs)
    polynomial_checks([graph for _, graph, _ in graphs[:2]])
    field_checks(graphs)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    replay()
