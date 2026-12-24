"""Independent rectangle tail and exact finite shared-coordinate checks."""

from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, prod


SIDE = 2675
START = 1 << 18
LOW = 805000 * 732181
HIGH = 838956 * 763064
DELTA = F(692427, 10**6)
QUOTA = 1_545_090


def root(n, e):
    """Floor of the positive e-th root, using only integer comparisons."""
    left, right = 0, 1 << ((n.bit_length() + e - 1) // e)
    while right > left + 1:
        mid = (left + right) // 2
        if mid**e <= n:
            left = mid
        else:
            right = mid
    assert left**e <= n < (left + 1)**e
    return left


def smith_charge():
    """Count alternatives in each two-adic strip separately, before bounding gates."""
    assert LOW > 64 and HIGH < 2 * LOW and 5**16 <= HIGH < 5**17
    excess = F()
    for e in range(2, 16**2 + 1):
        totient = sum(gcd(j, e) == 1 for j in range(e))
        # A common e-free part only shortens each real interval. A span of
        # width w contains at most floor(w/6)+1 integers per class mod 6.
        strips = 0
        for shift in range(7):
            width = root(HIGH >> shift, e) + 1 - root(LOW >> shift, e)
            strips += 2 * (width // 6 + 1)
        global_cap = 2 * (root(HIGH, e) // 6 + 1)
        alternatives = min(16, totient) * min(strips, global_cap) - 1
        # The sum over multiples of e is at most the integral from T-e,
        # divided by e. Retain ordered pairs, with no factor of one half.
        excess += F(totient * alternatives, e * (START - e))
    assert F(84, 1000) < excess < F(85, 1000)
    print("Independent ordered excess per product", float(excess))


def rectangle_sweep(rho, exceptions):
    """Use integer capacities at every key count. Relax both K and delta."""
    best = None
    checked = 0
    for keys in range(1, 2 * SIDE + 1):
        t = F(keys, 2 * SIDE)
        if t >= DELTA:
            continue
        threshold = int(t * QUOTA / DELTA) + 1
        capacity = min(keys**2 // 4, int(t * (4_442_222 * t + 585_447)))
        if threshold > capacity:
            continue
        # D <= capacity. A bad product can increase the mean by at most 1-rho.
        gap = threshold - rho * capacity - (1 - rho) * exceptions
        assert gap > 0
        variance = F(3, 5) * capacity
        jump = F(capacity, START)
        exponent = gap**2 / (2 * (variance + jump * gap / 3))
        record = (exponent, keys, threshold, capacity)
        if best is None or record < best:
            best = record
        checked += 1
    exponent, keys, threshold, capacity = best
    assert exponent > 3750 and keys == 3704 and checked == 1722
    # e^.694 > 2 from its first six terms, so the simultaneous tail is < e^-37.
    term = partial = F(1)
    for i in range(1, 6):
        term *= F(694, 1000 * i)
        partial += term
    assert partial > 2 and 3750 - 2 * SIDE * F(694, 1000) > 37
    assert 2**37 > 10**10
    print("Marginal, exceptions, checks, worst keys, need, capacity, exponent",
          rho, exceptions, checked, keys, threshold, capacity, float(exponent))
    return exponent


def exact_tree():
    """Compute every conditional expectation from its terminal subtree."""
    rows = ((1, 0), (1, 2), (0, 1), (1, 1), (1, 3))
    gates = ((2, (0, 0, 1, 0, None)),
             (3, (2, 1, None, 0, 0)),
             (6, (0, 0, 0, 0, 0)))
    d = len(rows)
    choices, rates = [], []
    cov_signs = set()
    for modulus, offsets in gates:
        strikes = [{i for i, (a, b) in enumerate(rows)
                    if (a*x + b*y) % modulus == offsets[i]}
                   for x, y in product(range(modulus), repeat=2)]
        p = [F(sum(i in s for s in strikes), len(strikes)) for i in range(d)]
        for i in range(d):
            assert p[i] == (0 if offsets[i] is None else F(1, modulus))
        for i, j in combinations(range(d), 2):
            joint = F(sum(i in s and j in s for s in strikes), len(strikes))
            covariance = joint - p[i] * p[j]
            cov_signs.add((covariance > 0) - (covariance < 0))
            a, b = rows[i]
            c, v = rows[j]
            assert covariance <= F(gcd(modulus, a*v - b*c) - 1, modulus**2)
        choices.append(strikes)
        rates.append(p)
    assert cov_signs == {-1, 0, 1}
    future = [[prod((1 - p[i] for p in rates[g+1:]), start=F(1))
               for i in range(d)] for g in range(len(gates))]
    diagonal = sum(a*a*p*(1-p) for aa, pp in zip(future, rates)
                   for a, p in zip(aa, pp))
    assert 2 * diagonal <= d - sum(prod(1 - p[i] for p in rates)**2 for i in range(d))
    nodes = leaves = 0
    lowest = F(0)

    def visit(g, live):
        nonlocal nodes, leaves, lowest
        if g == len(gates):
            leaves += 1
            return F(len(live))
        nodes += 1
        modulus = gates[g][0]
        branches = [visit(g + 1, live - s) for s in choices[g]]
        mean = sum(branches) / len(branches)
        increments = [value - mean for value in branches]
        lowest = min(lowest, min(increments))
        p, weight = rates[g], future[g]
        for struck, increment in zip(choices[g], increments):
            assert increment == sum(weight[i] * (p[i] - (i in struck)) for i in live)
            assert increment <= F(len(live), modulus)
        var = sum(value**2 for value in increments) / len(increments)
        bound = sum(weight[i]**2 * p[i] * (1-p[i]) for i in live)
        for i, j in combinations(live, 2):
            a, b = rows[i]
            c, v = rows[j]
            bound += 2 * F(gcd(modulus, a*v - b*c) - 1, modulus**2)
        assert var <= bound
        return mean

    initial = visit(0, set(range(d)))
    assert initial == sum(prod(1 - p[i] for p in rates) for i in range(d))
    assert lowest < -F(d, gates[0][0])
    print("Shared-coordinate nodes, leaves, expectation, smallest jump",
          nodes, leaves, initial, lowest)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    exact_tree()
    smith_charge()
    assert rectangle_sweep(F(55, 100), 0) > 5669
    assert rectangle_sweep(F(55, 100), 10_000) > 5374
    assert rectangle_sweep(F(56, 100), 10_000) > 3837
