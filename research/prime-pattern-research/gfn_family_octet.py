"""Minimum variable products for a pair of independent terminal polynomial squares."""

from argparse import ArgumentParser
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import prod
from pathlib import Path
from random import Random

from flint import fmpz
import numpy as np

from gfn_discovery_parity_grid import PRIMES, VARIABLE
from gfn_family_power import CORE


ORDER = 1 << 19
R = 1 << 32
TERMINALS = ORDER//2
PREFIX = 3_418_894
TOTAL = 3_603_715
DIGEST = "7c6f842d7df90e9a85b52c13fb00b14f83c5429354f71f489bda2cff817a309f"


class Circuit:
    """Count operations on the input data. Preparation of field constants is free."""

    def __init__(self, q, fault=None):
        self.q = q
        self.fault = fault
        self.adds = self.scales = self.products = 0

    def add(self, a, b):
        self.adds += 1
        return (a+b) % self.q

    def pair(self, a, b):
        return self.add(a, b), self.add(a, -b)

    def scale(self, a, h):
        if h % self.q not in (0, 1, self.q-1):
            self.scales += 1
        return a*h % self.q

    def multiply(self, a, b):
        """One actual input product, followed by a signed Montgomery finish."""
        q = self.q
        a = (a+q//2) % q-q//2
        b = (b+q//2) % q-q//2
        value = a*b
        adjust = (value*(2-q)+R//2) % R-R//2
        high, low = divmod(value-adjust*q, R)
        assert low == 0 and abs(high) < R//2
        perturb = self.products == self.fault
        self.products += 1
        return (high+perturb) % q


@cache
def root(a, q):
    if pow(a, q//2, q) != 1:
        return None
    b = int(fmpz(a).sqrtmod(q))
    assert b*b % q == a
    return b


@cache
def twist(q, w, d):
    """Normalize a whole orbit to roots of unity, including both quartic siblings."""
    if d <= 2:
        return 1
    for beta in range(1, 257):
        target = w*pow(beta, -8, q) % q
        if d == 8:
            leaves = (target,)
        else:
            b = root(target, q)
            leaves = (b, -b)
        if all(root((1-c) % q, q) is not None for c in leaves):
            return beta
    raise ArithmeticError((q, w, d))


@cache
def extra_point(q, c):
    for u in range(2, 257):
        w = pow(u, 8, q)
        s = root((w-c) % q, q)
        if s is not None and w != 1:
            return u, w, s
    raise ArithmeticError((q, c))


def transform(op, values, z, length):
    """Evaluate at z^j with z of order length, skipping padded terms."""
    if len(values) == 1:
        return values*length
    q = op.q
    half = length//2
    even = transform(op, values[::2], z*z % q, half)
    odd = transform(op, values[1::2], z*z % q, half)
    result = [0]*length
    t = 1
    for j in range(half):
        result[j], result[j+half] = op.pair(even[j], op.scale(odd[j], t))
        t = t*z % q
    return result


def at_pair(op, values, u):
    """Evaluate a polynomial at u and -u by two Horner chains."""
    even, odd = values[-2:]
    for i in range(len(values)-4, -1, -2):
        even = op.add(values[i], op.scale(even, u*u))
        odd = op.add(values[i+1], op.scale(odd, u*u))
    return op.pair(even, op.scale(odd, u))


def leaf_square(op, x, c, g):
    q, d = op.q, len(x)
    k = d//2
    a, b = x[:k], x[k:]
    if d == 2:
        # One finite point with t=(1+c)/2, plus the leading product at infinity.
        ab = op.multiply(a[0], b[0])
        combined = op.multiply(op.add(a[0], b[0]), op.add(a[0], op.scale(b[0], c)))
        return [op.add(combined, -op.scale(ab, 1+c)), op.add(ab, ab)]

    s = root((1-c) % q, q)
    z = pow(g, ORDER//d, q)
    assert pow(z, k, q) == q-1 and s is not None

    def sample(left, right, power, disc):
        first = op.add(left, op.scale(right, power+disc))
        second = op.add(left, op.scale(right, power-disc))
        return op.multiply(first, second)

    left = transform(op, a, z, d)
    right = transform(op, b, z, d)
    values = [sample(left[j], right[j], (-1)**j, s) for j in range(d)]
    # Inverse transform without division. The result represents d*H modulo X^d-1.
    low = transform(op, values, pow(z, -1, q), d)
    top = op.multiply(a[-1], b[-1])
    if d == 4:
        low[0] = op.add(low[0], op.scale(top, 2*d*(c-1)))
        return low

    u, w, disc = extra_point(q, c)
    first = at_pair(op, a, u)
    second = at_pair(op, b, u)
    reduced = at_pair(op, low, u)
    samples = [sample(first[j], second[j], pow(u, k, q), disc) for j in range(2)]
    diff = [op.add(op.scale(samples[j], d), -reduced[j]) for j in range(2)]
    even, odd = op.pair(*diff)
    inv = (c-1)*pow(2*(w-1), -1, q) % q
    quadratic = op.scale(top, 2*d*(c-1))
    constant = op.add(op.scale(even, inv), -op.scale(quadratic, u*u))
    low[0] = op.add(low[0], constant)
    low[1] = op.add(low[1], op.scale(odd, inv*pow(u, -1, q)))
    low[2] = op.add(low[2], quadratic)
    return low


def square(op, x, c, g):
    """Recursively split at each square root, then join the smaller squares."""
    if len(x) == 1:
        return [op.multiply(x[0], x[0])]
    q = op.q
    b = root(c, q)
    if b is None:
        return leaf_square(op, x, c, g)
    h = len(x)//2
    children = [op.pair(x[i], op.scale(x[h+i], b)) for i in range(h)]
    positive = square(op, [p for p, _ in children], b, g)
    negative = square(op, [n for _, n in children], q-b, g)
    joined = [op.pair(p, n) for p, n in zip(positive, negative, strict=True)]
    return [a for a, _ in joined]+[op.scale(a, pow(b, -1, q)) for _, a in joined]


def direct(x, w, q):
    literal = [0]*8
    for i, a in enumerate(x):
        for j, b in enumerate(x):
            literal[(i+j) % 8] += a*b*(w if i+j >= 8 else 1)
    return [y*pow(R*(1+i%2), -1, q) % q for i, y in enumerate(literal)]


def check(op, x, g, r, shift, d):
    q = op.q
    beta = twist(q, pow(g, r, q), d)
    unit = beta*pow(g, shift, q) % q
    w = pow(g, r+8*shift, q)
    scaled = [a*pow(unit, i, q) % q for i, a in enumerate(x)]
    target = pow(g, r, q)*pow(beta, -8, q) % q
    assert target*pow(unit, 8, q) % q == w
    result = square(op, scaled, target, g)
    # Each unnormalized sibling join doubles the result. Larger leaves use an unscaled DFT.
    gain = (8//d)*(d if d >= 4 else 1)
    restored = [a*pow(gain*unit**i*(1+i%2), -1, q) % q for i, a in enumerate(result)]
    return restored == direct(x, w, q)


def audit():
    rng = Random(202612230911)
    units = [[int(i == j) for i in range(8)] for j in range(8)]
    probes = units+[[a+b for a, b in zip(x, y)] for x, y in combinations(units, 2)]
    assert len(probes) == 36
    fees = {}
    reps = Counter()
    jobs = perturbations = 0
    for q in PRIMES:
        seed = next(a for a in range(2, 64) if pow(a, q//2, q) == q-1)
        g = pow(seed, (q-1)//ORDER, q)
        assert pow(g, ORDER//2, q) == q-1
        d = next(i for i in (1, 2, 4, 8) if pow(q, i, 8*ORDER) == 1)
        gates = max(8, 12-8//d)
        prices = []
        for r in (1, 3, 5, 7):
            for x in probes:
                op = Circuit(q)
                assert check(op, x, g, r, 0, d) and op.products == gates
            prices.append((op.adds, op.scales, op.products))
            reps[d, *prices[-1]] += 1
            for shift in (0, 65535, rng.randrange(1, 65535)):
                for _ in range(2):
                    x = [rng.randrange(-R//2, R//2) for _ in range(8)]
                    assert check(Circuit(q), x, g, r, shift, d)
                    jobs += 1
                for index in range(gates):
                    assert not check(Circuit(q, index), x, g, r, shift, d)
                    perturbations += 1
                w = pow(g, r+8*shift, q)
                assert direct(x, w, q) != direct(x, -w, q)
            assert prices[-1][2] == gates
        fees[q] = np.sum(prices, axis=0)
    assert sum(reps.values()) == 256 and sum(t[2] for t in fees.values()) == 2540
    print("Degree, adds, fixed, mixed, representatives")
    for key, count in sorted(reps.items()):
        print(*key, count)
        _, adds, scales, gates = key
        for wide in (1, 2):
            # Allow free root decoding, all external rescaling and all input/output folds.
            price = 120+2*(adds+(2+wide)*scales+(3+wide)*gates)
            assert price > max(256+83*wide, 126+161*wide)
    print("Coefficient probes, dense squares, rejected product and root faults",
          36*sum(reps.values()), jobs, perturbations, jobs//2)
    return fees


def inventory(fees, path):
    fixed = np.sum([fees[q] for q in PRIMES[:6]], axis=0)
    variable = np.array([fees[q] for q in VARIABLE])
    line = [q for q in VARIABLE if CORE % q == 0]
    assert len(line) == 5 and prod(line) == CORE
    sample = fixed+np.sum([fees[q] for q in line], axis=0)
    print("Four classes, six fixed and complete line fixture", fixed, sample)
    print("Line products per full square vs triangular", sample[2]*(ORDER//8),
          36*11*TERMINALS)
    if path is None:
        return
    rows = np.memmap(path, mode="r", dtype="<u2", shape=(TOTAL, 6))
    assert path.stat().st_size == TOTAL*12 and sha256(rows).hexdigest() == DIGEST
    for size in (PREFIX, TOTAL):
        hist = Counter()
        tariffs = Counter()
        min_cost = {}
        for begin in range(0, size, 65536):
            indices = rows[begin:min(begin+65536, size), 1:]
            costs = fixed+variable[indices].sum(axis=1)
            adds, scales, gates = costs.T
            assert np.all(gates % 4 == 0)
            hist.update(dict(enumerate(map(int, np.bincount(gates//4)))))
            for wide in (1, 2):
                # Sum over four root classes and eleven fields, with two octets per sibling pair.
                total = (180+3*wide)*44 + 2*(adds+(2+wide)*scales+(3+wide)*gates)
                discounted = 120*44 + 2*(adds+scales+wide*gates)
                for name, values in (("core", total), ("discount", discounted)):
                    key = name, wide
                    cheapest = int(values.min())
                    min_cost[key] = min(min_cost.get(key, cheapest), cheapest)
                    tariffs[key] += int(values.sum())
        assert hist.total() == size
        hist = +hist  # Drop empty bins.
        print("List and frequencies of mixed products for eleven octets", size, sorted(hist.items()))
        print("Products per full square, min, mean, max", min(hist)*TERMINALS,
              sum(k*v for k, v in hist.items())*TERMINALS/size, max(hist)*TERMINALS)
        for key in sorted(tariffs):
            print("Mean sibling price, minimum job average", *key,
                  tariffs[key]/(44*size), min_cost[key]/44)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--rows", type=Path, help="Optional gfn_family_repartition_inputs.py records")
    inventory(audit(), parser.parse_args().rows)
