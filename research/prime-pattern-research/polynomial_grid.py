"""Integer checks for the five-factor interpolation and congruence obstruction."""

from collections import Counter
from itertools import combinations, product
from math import comb, factorial, gcd, isqrt, lcm, prod

from gfn_aligned_octet_axes import POOL, fixed_grid, transpose_count
from polynomial_panel import BOUND, HIGH, LOW, PANEL, QUOTA


MINIMUM = 53_601
WIDTH = HIGH - LOW


def grid_check():
    left, right, masks = fixed_grid()
    assert (len(left), len(right)) == (3_350, 1_950)
    assert QUOTA == 1_600_003 and PANEL == 5_312_089
    assert MINIMUM < QUOTA < 1_616_166 < 4_301_440 < PANEL
    assert BOUND == 234_858_361_249 * 2**44
    assert sum(m.bit_count() for m in masks) == transpose_count(left, right) == PANEL

    axes = []
    for size, axis in ((3, left), (2, right)):
        assert len({v for v, *_ in axis}) == len(axis)
        factors = set()
        for value, row, *_ in axis:
            assert len(set(row)) == len(row) == size
            assert value == prod(POOL[i] for i in row)
            factors.update(row)
        axes.append(factors)
    triples, pairs = axes
    assert triples <= pairs and (len(triples), len(pairs)) == (87, 115)
    assert min(pairs) >= 6 and len(pairs | set(range(6))) == 121
    fields = {POOL[i] for i in pairs}
    assert len(fields) == 115 and min(fields) == 663_224_321
    assert max(fields) == 1_205_862_401 < BOUND
    for p in fields:
        assert p % 2 and all(p % d for d in range(3, isqrt(p) + 1, 2))
    assert max(y for y, *_ in right) < BOUND

    # Check every accepted cell against repeated factors with one bitset per prime.
    containing = {p: 0 for p in pairs}
    for i, (_, row) in enumerate(left):
        for p in row:
            containing[p] |= 1 << i
    assert list(left) == sorted(left)
    lo, hi = [], []
    for (y, (a, b), original), mask in zip(right, masks, strict=True):
        assert mask >> len(left) == 0 and mask & ~original == 0
        assert not mask & (containing[a] | containing[b])
        if mask:
            lo.append(left[(mask & -mask).bit_length() - 1][0] * y)
            hi.append(left[mask.bit_length() - 1][0] * y)
    assert min(lo) == LOW and max(hi) == HIGH
    print("Grid, variable fields, minimum prime, coordinate width", PANEL, len(fields),
          min(fields), WIDTH)
    return len(fields), min(fields), len(left), lo


def obstruction(fields, least, triples):
    assert 2 * WIDTH < LOW < HIGH < 2**150
    assert factorial(47) > 2**197 and 3**256 > 2**255 * WIDTH
    degrees = [k for k in range(1, 256)
               if ((MINIMUM - 1) // k)**k <= 2**(k - 1) * WIDTH]
    assert degrees == list(range(1, 14)) and max(degrees) < least
    assert 2 * least**5 > WIDTH and least**6 > 8 * WIDTH
    assert comb(fields - 3, 2) == 6_216 < MINIMUM
    limits = {}
    for k in degrees[1:]:
        for fixed in range(3):
            free = 5 - fixed
            pool = fields - fixed
            if k >= 3 and fixed + k >= 5:
                assert least**fixed * (2 * least)**k > 2**(k - 1) * WIDTH
                cap = pool * 2 * k**2 // free
                case = "single"
            elif k >= 3:
                assert least**(fixed + 2*k) > 2**(k - 1) * WIDTH
                cap = comb(pool, 2) * k**3 // comb(free, 2)
                case = "pairs"
            elif fixed:
                assert 3 <= free <= 4 and LOW > 2 * WIDTH
                cap = comb(pool, 2) * k**3
                case = "largest pair"
            else:
                assert least**(3*k) > 2**(k - 1) * WIDTH
                cap = triples * k**4
                case = "grid triple"
            limits[case] = max(cap, limits.get(case, 0))
    assert max(limits.values()) == MINIMUM - 1
    print("Maximum M per case", limits)


def congruence_controls():
    """Exhaust small Newton polynomials with and without fixed primes."""
    primes = (5, 7, 11, 13)
    cases = classes = saturated = 0
    for k in (1, 2, 3):
        for values in product((-1, 0, 1), repeat=k+1):
            if values[-1] == 0:
                continue
            for scale in (1, 5, 5*7):
                images = [scale * sum(a * comb(x, i) for i, a in enumerate(values))
                          for x in range(144)]
                fixed = [p for p in primes if all(y % p == 0 for y in images[:k+1])]
                common = prod(fixed)
                assert common == scale
                width = max(images) - min(images)
                free = set(primes) - set(fixed)
                for r in (1, 2):
                    for factors in combinations(sorted(free), r):
                        modulus = prod(factors)
                        roots = {x for x in range(modulus) if images[x] % modulus == 0}
                        assert len(roots) <= k**r
                        counts = Counter(x % modulus for x, y in enumerate(images) if y % modulus == 0)
                        assert counts.keys() == roots
                        spacing = 1
                        while common * (spacing * modulus)**k <= 2**(k - 1) * width:
                            spacing += 1
                        assert all(n <= spacing * k for n in counts.values())
                        saturated += sum(n == spacing * k for n in counts.values())
                        classes += len(roots)
                cases += 1
    assert saturated
    print("Small polynomials, root classes, equalities", cases, classes, saturated)


def degree_controls(outputs):
    """Construct altered sampled polynomials when the degree tests are omitted."""
    nodes = sorted(set(outputs))[:12]
    assert len(nodes) == 12
    # Add a monic vanishing polynomial to X. At a prime larger than all
    # factors, the value at zero changes from zero to a nonzero residue.
    assert all(x + prod(x-y for y in nodes) == x for x in nodes)
    assert prod(nodes) % (2**61 - 1) != 0

    reordered = [nodes[0], nodes[2], nodes[1], *nodes[3:]]
    deltas = reordered.copy()
    newton = []
    while deltas:
        newton.append(deltas[0])
        deltas = [b-a for a, b in zip(deltas, deltas[1:])]
    assert [sum(a * comb(x, i) for i, a in enumerate(newton))
            for x in range(len(nodes))] == reordered
    assert newton[2] and newton[-1] % factorial(len(nodes)-1)
    print("Off-panel control degrees", len(nodes), len(newton)-1)


def composite_control():
    """Remove exactly the nonmandatory roots in a toy finite interval."""
    nodes = range(1, 6)
    primes = [q for q in range(14, 128)
              if all(q % j for j in range(2, isqrt(q)+1))]
    exponent = lcm(6, *(q-1 for q in primes))
    degree = 1 + len(nodes) * exponent
    assert gcd(degree, 9 * 2**21) == 1
    before = after = 0
    for q in primes:
        def substitution(x):
            vanish = prod(x-s for s in nodes)
            return x * (1 - pow(vanish, exponent, q)) % q

        assert all(substitution(x) == x for x in nodes)
        old = {x for x in range(q) if (1 + (2*x)**4) % q == 0}
        new = {x for x in range(q) if (1 + (2*substitution(x))**4) % q == 0}
        assert new == old.intersection(nodes)
        before += len(old)
        after += len(new)
    assert (len(primes), before, after) == (25, 24, 3)
    print("Composite toy, exponent, degree, roots before and after", exponent, degree, before, after)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    count, minimum, size, examples = grid_check()
    obstruction(count, minimum, size)
    congruence_controls()
    degree_controls(examples)
    composite_control()
