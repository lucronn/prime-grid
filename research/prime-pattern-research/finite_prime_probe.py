"""Finite adaptive residue transcript bounds and tiny exact checks."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, factorial, prod


def quartet_counts(fields):
    """Count exceptional *unordered* quartets by common and paired columns."""
    by_rank = Counter()
    for common in range(6):
        for a in range(6 - common):
            for b in range(6 - common - a):
                c = 5 - common - a - b
                paired = (a, b, c)
                positive = sum(t > 0 for t in paired)
                used = common + 2 * sum(paired)
                if positive < 2 or used > fields:
                    continue
                assignments = comb(fields, used) * factorial(used)
                divisor = factorial(common) * prod(factorial(t) ** 2 for t in paired)
                by_rank[positive + 1] += assignments // divisor
    assert all(v % 24 == 0 for v in by_rank.values())
    return by_rank[3] // 24, by_rank[4] // 24


def direct_counts(fields):
    """XOR detects even column sums, ordinary sums detect a signed partition."""
    rows = [sum(4**i for i in row) for row in combinations(range(fields), 5)]
    even = equal = 0
    for a, b, c, d in combinations(rows, 4):
        if a ^ b ^ c ^ d == 0:
            even += 1
            equal += int(a + b == c + d or a + c == b + d or a + d == b + c)
    assert (equal, even - equal) == quartet_counts(fields)
    return comb(len(rows), 4), even, equal


def frequency(rows, k):
    """Convolve the contribution of one independent field at a time."""
    hist = Counter({(0,) * len(rows): 1})
    for field in sorted(set.union(*rows)):
        updated = Counter()
        for value, count in hist.items():
            for shift in range(k):
                changed = tuple((x + shift * (field in row)) % k
                                for row, x in zip(rows, value))
                updated[changed] += count
        hist = updated
    assert len(set(hist.values())) == 1
    return set(hist)


def policy(width, k, h, seed):
    """A binary decision tree. Every success removes one row."""
    def build(state, live, path):
        if not live:
            return path
        i = sorted(live)[state % len(live)]
        y = (i * i + seed + live[i]) % k
        hit = live.copy()
        del hit[i]
        miss = hit.copy()
        if live[i] < h:
            miss[i] = live[i] + 1
        return (i, y, build(3 * state + 5, miss, 2 * path),
                build(7 * state + 4, hit, 2 * path + 1))

    return build(seed, dict.fromkeys(range(width), 1), 1)


def leaf(tree, x):
    while isinstance(tree, tuple):
        i, y, miss, hit = tree
        tree = hit if x[i] == y else miss
    return tree


def expansion(tree, winners):
    """Expand through three probes and count the unsigned remainder terms."""
    low, remainder = Counter(), Counter()

    def visit(node, fixed, requests, sign):
        if isinstance(node, int):
            low[requests] += sign * (node in winners)
            return
        i, y, miss, hit = node
        if i in fixed:
            visit(hit if fixed[i] == y else miss, fixed, requests, sign)
            return
        visit(miss, fixed, requests, sign)
        extended = requests + ((i, y),)
        if len(extended) == 4:
            remainder[extended] += 1
        else:
            visit(hit, {**fixed, i: y}, extended, sign)
            visit(miss, {**fixed, i: None}, extended, -sign)

    visit(tree, {}, (), 1)
    return low, remainder


def check_tree(rows, k, h, seed):
    width = len(rows)
    dependent = frequency(rows, k)
    full = list(product(range(k), repeat=width))
    tree = policy(width, k, h, seed)
    observed = Counter(leaf(tree, x) for x in dependent)
    control = Counter(leaf(tree, x) for x in full)
    winners = {t for t in observed if observed[t] * len(full) > control[t] * len(dependent)}
    low, remainder = expansion(tree, winners)
    by_support = Counter()
    for term, count in remainder.items():
        by_support[frozenset(i for i, _ in term)] += count
    assert all(len(s) == 4 and count <= 8 * h**4 for s, count in by_support.items())
    low_dep = low_iid = rem_dep = rem_iid = 0
    for x in full:
        def evaluate(terms):
            return sum(count for term, count in terms.items()
                       if count and all(x[i] == y for i, y in term))
        prediction, error = evaluate(low), evaluate(remainder)
        assert abs(int(leaf(tree, x) in winners) - prediction) <= error
        low_iid += prediction
        rem_iid += error
        if x in dependent:
            low_dep += prediction
            rem_dep += error
    assert low_iid * len(dependent) == low_dep * len(full)
    tv = (Fraction(sum(observed[t] for t in winners), len(dependent))
          - Fraction(sum(control[t] for t in winners), len(full)))
    assert tv <= Fraction(rem_dep, len(dependent)) + Fraction(rem_iid, len(full))
    return tv


def controls():
    print("quartets, even, equal", direct_counts(7), direct_counts(8))
    rectangle = [{a, b, 4, 5, 6} for a in (0, 1) for b in (2, 3)]
    edges = list(combinations(range(4), 2))
    torsion = [{i for i, edge in enumerate(edges) if j in edge} | {6, 7}
               for j in range(4)]
    simple = [{0, 1, 2, 3, i} for i in range(4, 8)]
    mixed = rectangle + [{0, 1, 4, 5, 6}]
    for k in (2, 3, 4, 5, 6):
        assert len(frequency(rectangle, k)) == k**3
        assert len(frequency(torsion, k)) == k**4 // (2 if k % 2 == 0 else 1)
        assert len(frequency(simple, k)) == k**4
    tests = 0
    for rows in (rectangle, torsion, simple, mixed):
        for k, h in [(2, 1), (3, 1), (3, 2), (4, 1), (4, 2)]:
            for seed in (1, 2):
                tv = check_tree(rows, k, h, seed)
                if rows == simple or (rows == torsion and k % 2):
                    assert tv == 0
                if rows == rectangle and k == 2:
                    assert tv == Fraction(1, 2)
                tests += 1
    print("15 ranks and", tests, "adaptive tests")
    # Target residue zero. Guess the first h other values, then stop.
    checks = 0
    for k in range(2, 18):
        for h in range(1, k):
            for positive in (False, True):
                law = Counter()
                independent = Counter()
                for x, y in product(range(k), repeat=2):
                    if (x == 0) == positive:
                        law[x if 1 <= x <= h else None] += 1
                        independent[y if 1 <= y <= h else None] += 1
                delta = sum(abs(law[t] - independent[t])
                            for t in law.keys() | independent.keys())
                assert Fraction(delta, 2 * sum(law.values())) == Fraction(
                    h, k if positive else k * (k - 1))
                checks += 1
    print(checks, "single-row conditional TV checks")


def physical():
    k0 = 234858361249 * 2**22
    n = comb(115, 5)
    r, t = quartet_counts(115)
    print("K, rows, dependent, torsion", k0, n, r, t)
    numerator = 2 * comb(n, 4) - r + t
    bound = 8 * (Fraction(r, 2 * (k0 - 1)**2)
                 + Fraction(numerator, 3 * (k0 - 1)**3))
    for h in (1, 2, 16, 64, 1024):
        print("h, TV", h, float(bound * h**4))
    assert bound < Fraction(1, 10**16) and bound * 1024**4 < Fraction(1, 10000)
    for h in (1, 15, 63, 1023):
        replace = bound * (h + 1)**4
        general = replace + Fraction(2 * h * n, k0 - 1)
        binary = replace + Fraction(2 * h * 4301440, 2000000 * (k0 - 1))
        print("h off-target, general, binary", h, float(general), float(binary))
    assert general < Fraction(32, 10**7)


if __name__ == "__main__":
    physical()
    controls()
