"""Search all integer equal-weight components in the first six carry rows."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import gcd
from random import Random

from flint import fmpz
from gmpy2 import legendre

from gfn_discovery_ordinary import plan as second
from gfn_discovery_parity_bridge import Bridge
from gfn_discovery_parity_check import (
    BLOCK, CELLS, GUARD, LIMIT, LOW, N, ORDER, Plan, R, RATIO, center, dot,
    field_bounds, mont, output_limit, replay, tag,
)
from gfn_discovery_parity_grid import PRIMES, VARIABLE
from gfn_discovery_parity_kernel import plan as first


def axes(plan):
    a = [q//ORDER for q, *_ in plan.fields[:5]]
    b = [q//ORDER for q in plan.fixed]
    assert min(b) > max(a) and max(b)-min(a) <= 560
    return [[y-x for x in a] for y in b]


def classes(row):
    groups = defaultdict(list)
    for i, w in enumerate(row):
        groups[w].append(i)
    return list(groups.values())


def score(matrix):
    return sum(len(group)//2 for row in matrix for group in classes(row))


def capacity(p, even=False):
    """Integer ceiling on S times the radius. Keep the earlier host h cap."""
    error = Fraction(68 if even else 67, 10**6)
    max_h = 10_801_059 if even else 10_800_829
    allowed = min(1-error, Fraction((max_h-2)*p.radix, 3*p.t))
    # Strict inequality, avoiding any dependence on floating point ties.
    budget = (allowed-GUARD)*p.t*p.s/(p.radix+1)
    return (budget.numerator-1)//budget.denominator


def weights(p):
    return [output_limit(q)*(p.s//q) for q, *_ in p.fields[:5]]


def search(p):
    """Enumerate primitive connected components, then join disjoint subsets."""
    q = [field[0] for field in p.fields[:5]]
    gaps = axes(p)
    mass = weights(p)
    cap = capacity(p)
    max_k = cap//min(mass)
    assert 2*max_k*560 < min(p.fixed)
    targets = [legendre(p.s//prime, prime) for prime in q]
    indices = range(5)

    @cache
    def multiplier(signs):
        # Only odd scales have to be tried because 2 is a square.
        for t in range(1, max_k+1, 2):
            if all(not s or legendre(t, prime) == s for prime, s in zip(q, signs)):
                return t
        return max_k+1

    def record(table, key, candidate):
        if key not in table or candidate < table[key]:
            table[key] = candidate

    pieces = defaultdict(dict)
    pivots = []
    seen = set()
    pending = [tuple(int(i == j) for j in indices) for i in indices]
    while pending:
        v = pending.pop()
        if v in seen:
            continue
        seen.add(v)
        price = dot(v, mass)
        if price > cap:
            continue
        occupied = [i for i, x in enumerate(v) if x]
        mask = sum(1 << i for i in occupied)
        signs = tuple(targets[i]*legendre(v[i], q[i]) for i in indices)
        t = multiplier(signs)
        if price*t <= cap:
            k = tuple(x*t for x in v)
            # Count equal ratios in the component by reduced integer pairs.
            hits = 0
            for row in gaps:
                counts = Counter()
                for i in occupied:
                    divisor = gcd(v[i], row[i])
                    counts[v[i]//divisor, row[i]//divisor] += 1
                hits += sum(n//2 for n in counts.values())
                if len(occupied) == 5 and len(counts) == 1:
                    pivots.append((price*t, k))
            record(pieces[mask], hits, (price*t, k))
        # Extend even a component whose least character scale is too large.
        # Pruning here uses only the primitive radius, which cannot decrease.
        for j, x in enumerate(v):
            if x:
                continue
            for i in occupied:
                for row in gaps:
                    num, den = v[i]*row[j], row[i]
                    divisor = gcd(num, den)
                    num, den = num//divisor, den//divisor
                    if price*den+mass[j]*num <= cap:
                        pending.append(tuple(num if h == j else v[h]*den for h in indices))

    @cache
    def cover(mask):
        if not mask:
            return {0: (0, (0,)*5)}
        best = {}
        for sub, table in pieces.items():
            if sub & mask != sub or not sub & (mask & -mask):
                continue
            for a, (cost, k) in table.items():
                for b, (rest, other) in cover(mask ^ sub).items():
                    if cost+rest <= cap:
                        record(best, a+b, (cost+rest, tuple(x+y for x, y in zip(k, other))))
        return best

    full = cover(31)
    pairs = max(full)
    cost, result = full[pairs]
    assert dot(result, mass) == cost
    return pairs, result, min(pivots)[1] if pivots else None, len(seen)


def rescale(p, k):
    """Install new first-bank factors while retaining the fixed fields."""
    assert len(k) == 5 and min(k) > 0 and dot(k, weights(p)) <= capacity(p)
    for i, factor in enumerate(k):
        q = p.fields[i][0]
        part = factor*(p.s//q)
        square = R*pow((N//8)*part, -1, q) % q
        root = int(fmpz(square).sqrtmod(q))
        scale = min(root, q-root)
        assert scale > 0 and ((N//8)*scale**2*part-R) % q == 0
        p.fields[i] = (q, part, 1, scale)
        p.parts[i] = part

    p.matrix = [[center(R**2*x*pow(p.s*y, -1, q), q) for x in p.parts]
                for q, y in zip(p.fixed, p.cofactors, strict=True)]
    for gaps, row in zip(axes(p), p.matrix, strict=True):
        for i, j in combinations(range(5), 2):
            assert (row[i] == row[j]) == (gaps[j]*k[i] == gaps[i]*k[j])
            assert row[i] != -row[j]
    return p


class PivotPlan(Plan):
    def __init__(self, p, k):
        super().__init__([q for q, *_ in p.fields[:5]], p.fixed, p.d, Counter())
        rescale(self, k)

    def transport(self, row, bit, stats):
        u = row[:5]
        r = dot(u, self.parts)
        beta = (bit-r) & 1
        stats["old tag fails"] += (beta ^ bit ^ sum(u)) & 1
        products = []
        for q, weights_row in zip(self.fixed, self.matrix, strict=True):
            total = 0
            for group in classes(weights_row):
                for start in range(0, len(group), 2):
                    pair = group[start:start+2]
                    narrow = sum(u[i] for i in pair)
                    assert abs(narrow) < LIMIT
                    total += narrow*weights_row[pair[0]]
            assert total == dot(weights_row, u) and abs(total) < 2**63
            products.append(mont(total, q))
        sent = [x-y for x, y in zip(row[5:], products, strict=True)]
        stats["retagged"] += (sent[0] ^ beta) & 1
        sent[0] = tag(sent[0], self.fixed[0], beta)
        return r, products, sent


def certify(p, k, words, even=False):
    """Check the inherited Montgomery, lift, projection and emission bounds."""
    scale = 2 if even else 1
    u = max(words[q] for q in VARIABLE)
    assert 2*u < LIMIT
    v = []
    for q in p.fixed:
        first_dot = 5*u*(q//2)
        reduced = (first_dot+LIMIT*q)//R
        sent = max(reduced+words[q], q)
        second_dot = reduced*(q//2)+sent
        assert max(first_dot, second_dot) < 2**63 and sent < LIMIT
        v.append((second_dot+LIMIT*q)//R)
    mass = sum(v)
    y = Fraction(scale*dot(p.cofactors, v), p.t)
    radius = Fraction(scale*dot(k, weights(p)), p.s)
    assert radius*p.s <= capacity(p, even)
    lift = GUARD+radius*(p.radix+1)/p.t
    mu, minimum = Fraction(3*p.t, LOW), 344*RATIO
    error = 1+Fraction(mass, 2*BLOCK)+Fraction(mass, 2*BLOCK**2)
    top = mu*y+error
    eta = error/minimum+top/(2*BLOCK**2)
    assert eta < Fraction(68 if even else 67, 10**6) and lift+eta < 1
    level, h = int(y+lift), int(3*p.t*lift/p.radix)+2
    assert level <= (25 if even else 13) and h <= (10_801_059 if even else 10_800_829)
    projection = Fraction(mass, 2*BLOCK**2)+Fraction(level, 2*BLOCK)+mu/(LOW-1)
    assert projection < Fraction(4, 65536) and mass+level+2*h < R
    reciprocal = Fraction(BLOCK**2, minimum)+1
    assert max(top, reciprocal, level*(mu+1)+h) < LIMIT
    hi = mu*BLOCK*13*scale/min(p.fixed)+1
    assert max(u, *v)+max(max(p.fixed)//2, hi, BLOCK//2) < LIMIT
    assert (mass//2+BLOCK)*BLOCK < 2**63 and top*reciprocal < 2**63
    assert top*BLOCK+mass//2+BLOCK+level*(BLOCK//2) < 2**63
    return float(radius), float(lift+eta), h


def fixtures():
    yield first()
    yield second()
    for d, indices in CELLS.items():
        yield Plan([VARIABLE[::-1][i] for i in indices], list(PRIMES[:6]), d, Counter())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable carry assertions")
    _, _, words = field_bounds()
    stats = Counter()
    rng = Random(20261222097)
    for original in fixtures():
        pairs, k, pivot, states = search(original)
        print("d, components, maximum pairs, k, full pivot", original.d, states, pairs, k, pivot)
        for candidate in (k, pivot):
            if candidate is None:
                continue
            plan = PivotPlan(original, candidate)
            assert score(plan.matrix) == (pairs if candidate == k else 2)
            print("radius, lift with error, h", certify(plan, candidate, words))
            if 2*dot(candidate, weights(plan)) <= capacity(plan, True):
                print("even basis", certify(plan, candidate, words, True))
            replay(plan, words, rng, stats)
            if plan.d in (484, 538):
                Bridge(plan).check(rng, stats)
    assert stats["old tag fails"] and stats["wrong wrap"] and stats["missing quotient bit"]
    print("Integer replay", dict(stats))
