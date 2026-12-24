"""Fixed-field interval checks for two erased branches and a common low tag."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import comb, factorial, gcd

from gfn_discovery_interval_repair import GUARD, MISSING, norm_one, roots
from gfn_discovery_quarter_mask import (
    N, PRIMES, balance, branch_factor, energy, evaluate, first, multiply,
    norm_adjoint, rotate, second,
)


@cache
def field_roots(q):
    values = roots(q)
    assert len(set(values)) == 4 and all(pow(x, 4, q) == q-1 for x in values)
    return values


def pairs(fields):
    return combinations(((q, r) for q in fields for r in field_roots(q)), 2)


def factors(left, right):
    """F vanishes at the two omitted roots. Its integral complement has FG=U."""
    p = left[0] * right[0]
    u = left[0] if left[0] == right[0] else p
    f = balance(multiply(branch_factor(*left), branch_factor(*right)))
    norm, adjoint = norm_adjoint(f)
    assert norm == p and energy(f)**2 <= 2*p
    assert all(x % (p//u) == 0 for x in adjoint)
    g = tuple(x // (p//u) for x in adjoint)
    assert multiply(f, g) == (u, 0, 0, 0)
    assert energy(g)**2 * p <= 2*u**4
    for q in {left[0], right[0]}:
        for root in field_roots(q):
            erased = (q, root) in (left, right)
            assert (evaluate(f, root, q) == 0) == erased
            assert (evaluate(g, root, q) != 0) == erased
    return f, g, u


@cache
def representatives(cap):
    """Multiplying by Y permutes the coordinates up to sign."""
    seen = set()
    result = []
    for z in sorted(product(range(-cap, cap+1), repeat=4), key=energy):
        if not any(z) or z in seen:
            continue
        result.append(z)
        for _ in range(8):
            seen.add(z)
            z = rotate(z)
    assert len(seen) == 8*len(result) == (2*cap+1)**4 - 1
    return result


def zero_ambiguous(f, g, u, bits):
    """A nonzero lift of zero here is equivalent to a pair at one more bit."""
    cap = 199*norm_one(f) // (200 << bits)
    limit = 199*u // (200 << bits)
    for z in representatives(cap):
        step = multiply(g, z)
        if max(map(abs, step)) <= limit:
            assert any(step) and multiply(f, step) == tuple(u*x for x in z)
            return True
    return False


def reduced():
    """Independently vary both missing values in the inverse four-point map."""
    checked = images = 0
    for left, right in pairs((17, 41)):
        f, g, u = factors(left, right)
        columns = [tuple((u//q)*pow(r, -j, q) for j in range(4)) for q, r in (left, right)]
        direct = set()
        for a, b in product(range(left[0]), range(right[0])):
            row = tuple((a*x+b*y+u//2) % u - u//2 for x, y in zip(*columns))
            assert all(t % u == 0 for t in multiply(f, row))
            direct.add(row)
        assert len(direct) == left[0]*right[0]
        images += len(direct)
        radius = min(max(map(abs, row)) for row in direct if any(row))
        for bits in range(1, 6):
            assert zero_ambiguous(f, g, u, bits) == ((radius << bits) <= GUARD*u)
            checked += 1
    print("Toy images and zero-observation checks", images, checked)


def two_quarters():
    grids = {"inventory": set(PRIMES)}
    fixed = set(sorted(PRIMES)[-6:])
    assert all((q-1) % (2*N) != 0 for q in fixed)
    for plan in (first(), second()):
        fields = {q for q, *_ in plan.fields}
        assert len(fields) == 11 and fields <= grids["inventory"]
        assert {q for q, *_ in plan.fields[5:]} == fixed and MISSING in fixed
        assert all(plan.radix % q == 0 for q in fields - fixed)
        assert plan.radix > 2 * max(PRIMES)**2 + 1
        assert all(gcd(pow(plan.radix, N, q)+1, q) == 1 for q in fields)
        grids[plan.d] = fields
    counts = {label: Counter() for label in grids}
    largest = F(0)
    for left, right in pairs(PRIMES):
        f, g, u = factors(left, right)
        largest = max(largest, F(norm_one(g), u))
        assert (200 << 14)**2 * energy(g) < (199*u)**2
        unique = not zero_ambiguous(f, g, u, 15)
        assert not zero_ambiguous(f, g, u, 16)
        simple = 199*norm_one(f) < (200 << 15)
        assert not simple or unique
        kind = "same" if left[0] == right[0] else "different"
        for label, grid in grids.items():
            if left[0] in grid and right[0] in grid:
                if label != "inventory" and unique:
                    assert MISSING not in (left[0], right[0])
                    assert left[0] not in fixed or right[0] not in fixed
                counts[label][kind, "total"] += 1
                counts[label][kind, "exact"] += unique
                counts[label][kind, "simple"] += simple
    print("Grid, fields, all masks, exact at 16, simple at 16")
    for label, grid in grids.items():
        for kind in ("same", "different"):
            row = counts[label]
            total = len(grid)*6 if kind == "same" else comb(len(grid), 2)*16
            assert row[kind, "total"] == total
            assert 0 < row[kind, "exact"] < total
            print(label, kind, total, row[kind, "exact"], row[kind, "simple"])
    print("Largest normalized row sum", largest)
    for bits in range(9, 15):
        choices = (2*GUARD / (largest * (1 << bits))) // 1
        print("Tag bits, per coordinate, per block", bits, choices, max(2, choices**4))


def grouped():
    low = min(PRIMES)
    assert N == 2**21 and low == 810_024_961 and len(set(PRIMES)) == 64
    assert all((q-1) % 32 == 0 for q in PRIMES)
    # Integer clipped eight-tuples. Bound binomial arguments uniformly in Q.
    minimum = low**11
    assert (GUARD/1024 - F(1, 1030))*minimum > 8
    assert (F(1, 2050) - GUARD/2048)*minimum > 1
    ratio = (F(2**8 * low**3, factorial(8)) * (F(1, 1030**8) - F(8, 2050**8)))
    assert ratio > 1
    print("Clipped tuple ratio above", float(ratio))
    for width in (4, 8, 16):
        missing = width//4 + 1
        masks = comb(44, 2) if width == 4 else 44*(11*width - width//4)
        blocks = N // width
        # Each interval contains more than 1.989999 Q integers.
        side = F(1_989_999, 1_000_000)
        assert (2*GUARD - side)*minimum > 1
        for bits in (9, 10):
            density = low**missing * (side / (1 << bits))**width
            floor_bits = (density // 1).bit_length() - 1
            deficit = blocks*floor_bits - (masks-1).bit_length()
            assert deficit > 0
            print("Width, bits, count ratio, deficit", width, bits, float(density), deficit)
        threshold = next(b for b in range(1, 20)
                         if low**missing * (side/(1 << b))**width <= 1)
        prior = low**missing * (side/(1 << (threshold-1)))**width
        assert prior**2 > 2 and (1 << (blocks//2)) > masks
        print("Masks, necessary uniform bits", masks, threshold)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable interval checks")
    assert GUARD == F(199, 200)
    reduced()
    two_quarters()
    grouped()
