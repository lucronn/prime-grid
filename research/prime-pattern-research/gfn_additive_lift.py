"""Small exact controls for sparse additive symbols and their physical degree bounds."""

from collections import Counter, defaultdict
from itertools import combinations, product

from flint import arb, ctx, fmpz_poly


def square_modulus(root, order):
    """Sparse squaring in Z[X]/(X^order+1)."""
    result = Counter()
    for i, a in root.items():
        for j, b in root.items():
            wraps, k = divmod(i + j, order)
            result[k] += (-1)**wraps * a * b
    return {j: c for j, c in result.items() if c}


def clusters(root, order, degree):
    indices = sorted(root)
    cuts = [i for k, i in enumerate(indices) if (i - indices[k - 1]) % order > degree]
    if not cuts:
        return []
    parts = []
    for start, stop in zip(cuts, cuts[1:] + [cuts[0]], strict=True):
        part = {}
        for i, value in root.items():
            offset = (i - start) % order
            if start == stop or offset < (stop - start) % order:
                part[offset] = -value if i < start else value
        parts.append((start, part))
    assert sum(len(part) for _, part in parts) == len(root)
    return parts


def derivative(root, polynomial, offset=0):
    """Coefficients of 2G(delta+offset)W - (delta G)W before cyclic reduction."""
    result = Counter()
    for i, a in root.items():
        for j, b in polynomial.items():
            result[i + j] += (2 * (i + offset) - j) * a * b
    return result


def check(root, order):
    g = square_modulus(root, order)
    folded = Counter()
    for i, value in derivative(root, g).items():
        wraps, j = divmod(i, order)
        folded[j] += (-1)**wraps * value
    assert all(value % order == 0 for value in folded.values())
    if g.get(0) != 1 or len(g) == 1:
        return "outside"
    height = sum(map(abs, g.values()))
    degree = max(g)
    assert sum(x * x for x in root.values()) <= height
    applies = order > 2 * degree * height**2
    parts = clusters(root, order, degree)
    if not parts:
        assert not applies
        return "no gap"
    exact = True
    for start, v in parts:
        assert max(v) <= degree * (len(v) - 1)
        assert all(c % order == 0 for c in derivative(v, g, start).values())
        diff = Counter()
        for i, a in v.items():
            for j, b in v.items():
                diff[i + j] += a * b
        for j, b in g.items():
            diff[j] -= v[0]**2 * b
        nonzero = [j for j, c in diff.items() if c]
        if nonzero:
            exact = False
            j = min(nonzero)
            assert j * diff[j] == v[0] * derivative(v, g)[j]
            assert (j * diff[j]) % order == 0
            assert abs(j * diff[j]) <= 2 * degree * height**2
            assert not applies
    return "lift" if applies else "exact outside" if exact else "obstruction"


def cyclic():
    cases = Counter()
    for values in product((-1, 0, 1), repeat=7):
        root = {0: 1}
        root.update({i: c for i, c in enumerate(values, 1) if c})
        cases[check(root, 8)] += 1
    # A cyclic square of odd reduced degree can fail to lift when the bound fails.
    wrapped = {0: 1, 3: 1}
    assert square_modulus(wrapped, 4) == {0: 1, 2: -1, 3: 2}
    assert check(wrapped, 4) == "no gap"
    for m, n in combinations(range(1, 7), 2):
        for a, c in product((-1, 1), repeat=2):
            f = fmpz_poly([1] + [0] * (m - 1) + [a] + [0] * (n - m - 1) + [a * c])
            star = fmpz_poly([1] + [0] * (n - m - 1) + [c] + [0] * (m - 1) + [a * c])
            p = f * star
            x5 = fmpz_poly([0] * 5 + [1])
            w = p * p(x5)
            root = {i: int(value) for i, value in enumerate(w) if value}
            bound = 2 * (2 * w.degree()) * sum(abs(int(t)) for t in w * w)**2
            order = 1 << bound.bit_length()
            assert check(root, order) == "lift"
            cases["lift"] += 1
    print("Cyclic checks", sorted(cases.items()))


def key(m, n, a, c):
    """One representative per normalized reversal and exceptional 3:5 pair."""
    if m > n or (m == n and a > c):
        m, n, a, c = n, m, c, a
    if m == n and a == c:
        return "geometric"
    if n == 4 * m and c == a**4:
        return m, 2 * m, -a, -a**2
    return m, n, a, c


def parity(poly):
    unit, factors = poly.factor()
    assert abs(unit) == 1
    return frozenset(tuple(map(int, factor)) for factor, power in factors if power % 2)


def aliases():
    x = fmpz_poly([0, 1])
    seen = {}
    canonical = {}
    small = []
    count = Counter()
    for degree in range(2, 25):
        for m, a, c in product(range(1, degree), (-1, 1), (-1, 1)):
            n = degree - m
            f = 1 + a * x**m + a * c * x**degree
            star = 1 + c * x**n + a * c * x**degree
            name = key(m, n, a, c)
            factors = parity(f * star)
            assert (not factors) == (name == "geometric")
            if factors:
                assert len(factors) == 2
            assert seen.setdefault(factors, name) == name
            assert canonical.setdefault(name, factors) == factors
            count[name] += 1
            if degree <= 9:
                small.append((f * star, name))
    pairs = equal = 0
    for (p, first), (q, second) in combinations(small, 2):
        polynomial = p * q
        # Reconstruct a formal square root, independently of the factorizations above.
        root = [1]
        for j in range(1, polynomial.degree() // 2 + 1):
            residue = int(polynomial[j]) - sum(root[i] * root[j - i] for i in range(1, j))
            if residue % 2:
                break
            root.append(residue // 2)
        exact = fmpz_poly(root)**2 == polynomial
        assert exact == (first == second)
        pairs += 1
        equal += exact
    assert key(1, 2, 1, -1) == key(1, 4, -1, 1)
    print("Forms, classes incl. geometric, geometric rows, 3:5 classes, pairs, squares",
          sum(count.values()), len(count), count["geometric"],
          sum(size == 4 for size in count.values()), pairs, equal)


def threshold(slack):
    # K > M/2^63, u+1 < 2^64. Use d' <= 2m(u+1) M/2^slack, H <= 81^m.
    def fits(m):
        bits = 129 + arb(m).log() / arb(2).log() + 2 * m * arb(81).log() / arb(2).log()
        return bits < slack

    lo, hi = 1, slack
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if fits(mid):
            lo = mid
        else:
            hi = mid
    assert fits(lo) and not fits(hi)
    return lo


def physical():
    length = 2**23
    max_bits = 333192839
    allowed = (64, 46, 27, 14)
    remaining = [0] * 4
    slack = [max_bits] * 4
    for shift in range(1, 11):
        suffix = shift * length
        mixed = 332192804 - 372 - suffix - 2
        tail = (suffix - 24) // 2
        spent = (mixed // 2 - 1, 3 * mixed // 4 - 1, mixed, mixed + tail)
        dropped = (2 * (mixed // 4), mixed // 4, 0, -tail)
        for stage in range(4):
            remaining[stage] = max(remaining[stage], max_bits - spent[stage])
            slack[stage] = min(slack[stage], suffix + dropped[stage])
            assert 100 * remaining[stage] < allowed[stage] * max_bits
    print("Upper remaining percentages", [round(100 * x / max_bits, 6) for x in remaining])
    print("Stage slack, all-phase thresholds", [(bits, threshold(bits)) for bits in slack])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    cyclic()
    aliases()
    with ctx.workprec(128):
        physical()
