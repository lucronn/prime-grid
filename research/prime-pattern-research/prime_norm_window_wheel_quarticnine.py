"""Check and price nine-point centers for negative-twist five-field squares."""

from collections import Counter
from decimal import Decimal as D, localcontext
from functools import cache
from itertools import combinations_with_replacement, product
from math import prod
from random import Random

import prime_norm_window_wheel_quarticcenter as cubic
from prime_norm_window_wheel_quarticfront import CAP, FIVE
from prime_norm_window_wheel_quarticnegfields import scan
from prime_norm_window_wheel_quarticnegpack import conjugate, dft, mul, power
from prime_norm_window_wheel_quarticscale import binary, census
from prime_norm_window_wheel_quartictriple import (
    CHARGES, END, READ, ROWS, WORD, calendar, charges, m, q, reserve,
)


ORDER = 9 << 33
R = FIVE//18
METHODS = ("rotate", "six", "five")
SCALES = ("inverse", "forward")
CENTERS = (7, 8, 10)


def fields():
    records = scan(ORDER, ROWS, 5, -1, range(80000))
    roots = {}
    assert set(records) == set(product(ROWS, (-1, 1)))
    worst = D(0)
    smallest = 2**320
    checks = 0
    for (v, t), row in records.items():
        primes = [p for p, _ in row]
        assert len(set(primes)) == len(primes) == 5
        capacity = prod(primes)
        smallest = min(capacity, smallest)
        bound = CAP*m.cycle(FIVE, 2*END)
        error = D(sum(WORD-p for p in primes))/WORD+D(bound)/capacity
        assert error < D(".5")
        worst = max(error, worst)
        for p, values in row:
            if p not in roots:
                assert (p+1)%ORDER == 0 and (ORDER-1)**2 > p
                roots[p] = q.exact_root(p, ORDER, (2, 3))
            for r, a in product(values, (q.START, END)):
                x = t*r%p
                assert (x**4+t*x**3+v*x*x+1)%p == 0
                _, _, sign = q.twist(p, roots[p], ORDER, FIVE, a, x)
                assert sign == 1
                checks += 1
    print("signed rows, distinct fields, twists, max j", len(records), len(roots),
          checks, (WORD-1-min(roots))//ORDER)
    print("minimum product ratio and maximum rank error", D(smallest)/2**320, worst)
    return [(p, roots[p]) for p in (min(roots), max(roots))]


@cache
def simple(size):
    graph = {7: cubic.build(cubic.seven), 8: cubic.build(cubic.eight),
             10: cubic.build(cubic.ten, halve=True)}[size]
    return graph, cubic.count(*graph)[:3]


class Ring(cubic.Circuit):
    """Use the cubic straight-line primitives on residues and count each operation."""

    def __init__(self, p, generator):
        self.p = p
        self.zeta = power(generator, ORDER//9, p)
        self.gamma = power(self.zeta, 3, p)[1]
        assert 4*self.gamma**2%p == 3
        self.cost = Counter()

    def emit(self, op, x, y):
        self.cost[op] += 1
        if op == "+":
            return (x+y)%self.p
        if op == "-":
            return (x-y)%self.p
        assert op == "*"
        return x*y%self.p

    def half(self, x):
        self.cost["/"] += 2
        return tuple((v+(v & 1)*self.p)//2 for v in x)

    def scale(self, x, c):
        return self.mul(x[0], c), self.mul(x[1], c)

    def turn(self, x):
        return -x[1]%self.p, x[0]

    def rotation(self, x, k):
        a, b = x
        c, d = power(self.zeta, k%9, self.p)
        # The rotation constants c+d and d-c are precomputed.
        u = self.mul(self.add(a, b), c)
        return self.sub(u, self.mul(b, c+d)), self.add(u, self.mul(a, d-c))

    def wrap(self, x, sign):
        u = self.turn(self.scale(x, sign*self.gamma))
        return self.minus(u, self.half(x))

    def outer(self, xyz, scale):
        x, y, z = xyz
        s = self.plus(y, z)
        if scale == "inverse":
            s = self.plus(s, self.plus(s, s))
        dc = self.plus(x, s)
        diff = self.turn(self.minus(y, z))
        base = self.minus(x, self.half(s))
        if scale == "forward":
            base = self.scale(base, 2*self.gamma)
            diff = self.plus(diff, self.half(diff))
        else:
            diff = self.scale(diff, (3 if scale == "inverse" else 1)*self.gamma)
        return dc, self.plus(base, diff), self.minus(base, diff)

    def ordinary(self, xyz, size):
        graph, (mp, ad, halves) = simple(size)
        self.cost.update({"*": mp, "+": ad, "/": halves})
        return cubic.evaluate(graph, xyz, self.p, self.gamma)

    def twisted(self, xyz, sign, method, size):
        if method == "rotate":
            raw = [self.rotation(z, sign*j) if j else z for j, z in enumerate(xyz)]
            out = self.ordinary(raw, size)
            return [self.rotation(z, -sign*j) if j else z for j, z in enumerate(out)]
        x, y, z = xyz
        c0, c4 = self.square(x), self.square(z)
        if method == "six":
            yy = self.square(y)

            def cross(a, b, aa, bb):
                return self.minus(self.minus(self.square(self.plus(a, b)), aa), bb)

            c1 = cross(x, y, c0, yy)
            c2 = self.plus(yy, cross(x, z, c0, c4))
            c3 = cross(y, z, yy, c4)
        else:
            assert method == "five"
            s = self.plus(x, z)
            pos = self.square(self.plus(s, y))
            neg = self.square(self.minus(s, y))
            imag = self.square(self.plus(self.minus(x, z), self.turn(y)))
            even = self.half(self.plus(pos, neg))
            odd = self.half(self.minus(pos, neg))
            ends = self.plus(c0, c4)
            c2 = self.minus(even, ends)
            # i*(P(i) - c0 - c4 + c2) = c3 - c1.
            delta = self.turn(self.plus(self.minus(imag, ends), c2))
            c1 = self.half(self.minus(odd, delta))
            c3 = self.minus(odd, c1)
        return self.plus(c0, self.wrap(c3, sign)), self.plus(c1, self.wrap(c4, sign)), c2

    def nine(self, data, method, size, scale, wrong=False):
        self.cost.clear()
        cols = [self.outer(data[j::3], scale if scale == "forward" else None)
                for j in range(3)]
        a, b, c = zip(*cols)
        zero = self.ordinary(a, size)
        plus = self.twisted(b, -1 if wrong else 1, method, size)
        minus = self.twisted(c, -1, method, size)
        result = [None]*9
        for j, row in enumerate(zip(zero, minus, plus, strict=True)):
            result[j::3] = self.outer(row, scale if scale == "inverse" else None)
        return result

    def prices(self):
        return self.cost["*"], self.cost["+"]+self.cost["-"], self.cost["/"]


def check_center(engine, rng):
    p = engine.p
    cases = []
    for a, b in combinations_with_replacement(range(18), 2):
        row = [int(i in (a, b)) for i in range(18)]
        cases.append(list(zip(row[::2], row[1::2])))
    cases.append([(p-1, p-1)]*9)
    cases.extend([(rng.randrange(p), rng.randrange(p)) for _ in range(9)] for _ in range(20))
    costs = {}
    for row in cases:
        truth = [q.old.dot(row, (row[(k-j)%9] for j in range(9)), p) for k in range(9)]
        truth = [(9*x%p, 9*y%p) for x, y in truth]
        for method, size in product(METHODS, CENTERS):
            for scale in (SCALES if method != "rotate" else ("none",)):
                key = method, size, scale
                assert engine.nine(row, *key) == truth, key
                assert costs.setdefault(key, engine.prices()) == engine.prices()
    print("center cases, variants, checks", len(cases), len(costs), len(cases)*len(costs))
    return costs


def packed(engine, generator, data, wrong):
    p = engine.p
    n = len(data)//18
    rho = power(generator, ORDER//(4*n), p)
    if power(rho, n, p) != (0, 1):
        rho = conjugate(rho, p)
    assert power(rho, n, p) == (0, 1)
    omega = power(rho, 4, p)
    rows = [[None]*n for _ in range(9)]
    for j in range(9*n):
        phase = power(rho, j, p)
        rows[j%9][j%n] = mul((data[j], data[j+9*n]), phase, p)
    spec = [dft(row, omega, p) for row in rows]
    squared = [engine.nine(freq, "five", 7, "inverse", wrong) for freq in zip(*spec)]
    back = [dft(row, conjugate(omega, p), p) for row in zip(*squared)]
    out = [None]*len(data)
    for j in range(9*n):
        phase = power(conjugate(rho, p), j, p)
        out[j], out[j+9*n] = mul(back[j%9][j%n], phase, p)
    return out


def packed_checks(engine, generator, rng):
    p = engine.p
    checks = 0
    for n in (1, 2, 4, 8, 16):
        length = 18*n
        data = [rng.randrange(p) for _ in range(length)]
        data[:2] = [0, p-1]
        expected = [9*n*sum((1 if j <= k else -1)*data[j]*data[k-j]
                            for j in range(length))%p for k in range(length)]
        assert packed(engine, generator, data, False) == expected
        assert packed(engine, generator, data, True) != expected
        checks += length
    print("packed coefficients, wrong phases caught", checks, 5)


def pricing(costs):
    two, three = census()
    mp, ad = binary(R, "scaled")
    five = {}
    for key, (c, a, h) in sorted(costs.items()):
        totals = 20*(18*mp+(36+c)*R), 20*(18*ad+a*R), 20*h*R
        five[key] = totals
        print("center", *key, c, a, h, "full", *totals)
    plan = reserve()
    base = CHARGES[0]-READ
    for projection in (False, True):
        print("projection included", projection)
        for ratio in (1, 2, 3, 4, 5, 8, 12):
            def best(table, words):
                extra = words*(7*ratio+6) if projection else 0
                return min((ratio*mp+a+h+extra, key) for key, (mp, a, h) in table.items())

            z2, name2 = best(two, 8*m.SHORT)
            z3, name3 = best(three, 12*(1 << 20))
            z5, name5 = best(five, 20*FIVE)
            triple = base*z3/z2
            price = base*z5/z2
            rate, setup, handoff = charges(price)
            priced = rate, setup+2000, handoff
            years = [calendar(plan, ns, priced)[0] for ns in (.8, 1)]
            print("ratio, winners, ms, .8/1 years, us vs two/three", ratio, name2, name3,
                  *name5, round(1000*price, 7), *(round(v, 3) for v in years),
                  round((CHARGES[0]-price)*10**6, 3), round((triple-price)*10**6, 3))
            if ratio == 3:
                for ns in (.8, 1):
                    ref = calendar(plan, ns)[0]
                    other = calendar(plan, ns, charges(triple))[0]
                    target = calendar(plan, ns, priced)[0]
                    print("ns, reference years, triple years, saved %", ns, round(ref, 4),
                          round(other, 4), *(round(100*(1-target/v), 5) for v in (ref, other)))
                for extra in (D(".0001"), D(".0003"), D(80*4*FIVE)/m.RATE):
                    print("extra us, .8 ns years", round(extra*10**6, 4),
                          round(calendar(plan, .8, (rate+extra, setup+2000, handoff))[0], 5))


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 44
        rng = Random(20261220383)
        controls = []
        for prime, generator in fields():
            engine = Ring(prime, generator)
            controls.append(check_center(engine, rng))
            packed_checks(engine, generator, rng)
        assert controls[0] == controls[1]
        pricing(controls[0])
