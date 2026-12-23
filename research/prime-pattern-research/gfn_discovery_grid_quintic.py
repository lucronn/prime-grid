"""Finite and height checks for the quintic substitution screen."""

from collections import Counter
from hashlib import sha256
from itertools import combinations, permutations, product
from math import comb, isqrt, prod
from random import Random

from flint import fmpz_mat, fmpz_poly, nmod_poly
from structure import primes_through, progression_primes


def inventory(level, constant, multiple, bits):
    size = 1 << level
    bound = ((size - 20)**2 - 1) // constant**2
    records = []
    total = 1
    for q in progression_primes(2 * size, bound):
        k = (q - 1) // (2 * size)
        if k % multiple:
            continue
        assert 2 * size * k + 1 == q and k < 2 * size
        assert constant**2 * q < (size - 20)**2
        witness = next(a for a in range(2, q) if pow(a, (q - 1) // 2, q) == q - 1)
        records.append((q, witness))
        total *= q
        if total > 1 << bits:
            break
    report(level, bits, records)


def torus_inventory(level):
    size = 1 << level
    limit = 2000
    small = primes_through(isqrt(2 * size * limit))
    records = []
    total = 1
    for k in range(2, limit + 1, 2):
        q = 2 * size * k - 1
        if q % 5 != 1 or any(q % p == 0 for p in small):
            continue
        assert (q + 1)**2 > (4 * k - 2)**2 * q
        records.append((q, k))
        total *= q
        if total > 1 << 652:
            break
    report(level, 652, records)


def report(level, bits, records):
    total = prod({q for q, _ in records})
    assert total > 1 << bits and total // records[-1][0] <= 1 << bits
    raw = "".join(f"{q} {a}\n" for q, a in records)
    print("Inventory", level, bits, len(records), records[0][0], records[-1][0],
          total.bit_length(), sha256(raw.encode()).hexdigest())


LETTERS = tuple(range(5))
CYCLE = (1, 2, 3, 4, 0)
SYMMETRIC = frozenset(permutations(LETTERS))
WEIGHTS = ((2, 0, -2, 0, 1, -1, 1),
           (2, 0, -1, -1, -1, 1, 1),
           (1, 1, -1, -1, 0, 0, 1))


def compose(a, b):
    return tuple(a[i] for i in b)


def generated(generators):
    found = {LETTERS}
    todo = [LETTERS]
    while todo:
        a = todo.pop()
        for b in generators:
            c = compose(a, b)
            if c not in found:
                todo.append(c)
                found.add(c)
    return frozenset(found)


def cycles(g):
    seen = set()
    lengths = []
    for i in LETTERS:
        if i in seen:
            continue
        start = len(seen)
        while i not in seen:
            seen.add(i)
            i = g[i]
        lengths.append(len(seen) - start)
    return tuple(sorted(lengths, reverse=True))


def character(pattern):
    fixed = pattern.count(1)
    pairs = pattern.count(2)
    sign = (-1)**(5 - len(pattern))
    v = fixed - 1
    w = comb(fixed, 2) + pairs - fixed
    y = (v*v - v - 2*pairs) // 2
    return (1, sign, v, sign*v, w, sign*w, y)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def weights(pattern):
    return tuple(dot(row, character(pattern)) for row in WEIGHTS)


def subgroups():
    initial = generated([CYCLE])
    known = {initial}
    todo = [(initial, [CYCLE])]
    while todo:
        group, generators = todo.pop()
        for g in SYMMETRIC - group:
            new = generated(generators + [g])
            if new not in known:
                known.add(new)
                todo.append((new, generators + [g]))
    return sorted(known, key=len)


def check_groups():
    groups = subgroups()
    assert [len(group) for group in groups] == [5, 10, 20, 60, 120]
    drops = {}
    for g in SYMMETRIC:
        pattern = cycles(g)
        row = weights(pattern)
        assert row == (5*(pattern == (5,)) + 6*(pattern == (3, 2)),
                       5*(pattern == (5,)) + 4*(pattern == (4, 1)),
                       5*(pattern == (5,)))
        for r in (1, 2):
            fixed = any({g[i] for i in s} == set(s) for s in combinations(LETTERS, r))
            assert fixed == (row[r-1] == 0)
        inertia = generated([g])
        loss = []
        traces = [character(cycles(x)) for x in inertia]
        for values, dim in zip(zip(*traces), character(cycles(LETTERS)), strict=True):
            assert sum(values) % len(inertia) == 0
            loss.append(dim - sum(values) // len(inertia))
        costs = tuple(dot(tuple(map(abs, coeff)), loss) for coeff in WEIGHTS)
        assert drops.setdefault(pattern, costs) == costs
        assert max(costs[:2]) <= 12 * (5 - len(pattern))
    assert drops[(5,)] == (20, 20, 12) and drops[(2, 2, 1)][2] == 8
    print("Weighted drops", sorted(drops.items()))
    quotients = []
    for group in groups:
        totals = [sum(weights(cycles(g))[i] for g in group) for i in range(3)]
        if len(group) <= 10:
            assert totals[2] >= 2 * len(group)
        if len(group) == 20:
            low = [g for g in group if 5 - len(cycles(g)) in (0, 2, 4)]
            assert generated(low) == groups[1]
            assert all(5 - len(cycles(g)) != 1 for g in group)
        for kernel in [frozenset([LETTERS]), *groups]:
            if not kernel < group:
                continue
            if any({compose(g, x) for x in kernel} != {compose(x, g) for x in kernel}
                   for g in group):
                continue
            # The image of one cyclic subgroup must fill the quotient.
            cyclic = (generated([g]) for g in group)
            if any(len(sub) * len(kernel) == len(sub & kernel) * len(group) for sub in cyclic):
                quotients.append((len(group), len(group) // len(kernel)))
    assert quotients == [(5, 5), (10, 2), (20, 4), (20, 2), (120, 2)]
    for coset in (groups[3], SYMMETRIC - groups[3]):
        for i in (0, 1):
            assert sum(weights(cycles(g))[i] for g in coset) == 2 * len(coset)
    assert all(weights(cycles(g)) == (0, 0, 0) for g in groups[1] - groups[0])
    print("Proper cyclic quotients (group, index)", quotients)


def invariants(poly):
    a, b, c, d, e = (int(poly[i]) for i in range(5, 0, -1))
    return (25*a*a*d - 15*a*b*c + 4*b**3,
            20*a*c*c - 100*a*a*e + 5*a*b*d - 7*b*b*c)


def minor(poly):
    row = [10 * int(poly[5-j]) // comb(5, j) for j in range(6)]
    return max(abs(row[i]*row[j+1] - row[i+1]*row[j]) for i, j in combinations(range(5), 2))


def resultant(a, c):
    rows = []
    for form in (a, c):
        values = [int(form[i]) for i in range(6)]
        for j in range(5):
            rows.append([0]*j + values + [0]*(4-j))
    return abs(int(fmpz_mat(rows).det()))


def check_heights():
    rng = Random(20261221)
    x = fmpz_poly([0, 1])
    for i in range(240):
        beta, gamma, d, e = [rng.randint(-100, 100) for _ in range(4)]
        u, v = x + beta, gamma*(x + beta) + 1
        if i % 2:
            u, v = v, -u
        scale = 1 + i % 13
        offset = i % 7
        h = u**5 - 5*offset*u**3*v**2 + 5*offset**2*u*v**4
        if i % 3 == 0:
            h += u*v**4
        p, r = scale*h, (i + 1)*v**5
        a, c = p + d*r, e*(p + d*r) + r
        height = max(abs(int(z)) for form in (a, c) for z in form.coeffs())
        assert resultant(a, c) == (scale * (i + 1))**5
        assert scale * (i + 1) <= 6*height**2
        assert minor(v**5) == 0 and max(minor(a), minor(c)) <= 200*height**2
        translated = (x + beta)**5 - 5*offset*(x + beta)**3 + 5*offset**2*(x + beta)
        if i % 3 == 0:
            translated += x + beta
        assert (invariants(scale*translated + d) == (0, 0)) == (i % 3 != 0)
        assert invariants(scale*translated + (x + beta)**2)[0] == 25*scale**2
    assert minor(x**5) == minor(fmpz_poly([1])) == 0
    assert minor(x**4) > 0
    for size in (2, 4, 8):
        y = x**size
        assert (y + 1)*(y**4 - y**3 + y**2 - y + 1) == x**(5*size) + 1
    print("Checked 240 coordinate changes and three off-grid factorizations")


def fiber(poly):
    """Homogeneous degree five, with multiplicity at infinity inferred from degree."""
    infinity = 5 - poly.degree()
    assert 0 <= infinity <= 5
    _, factors = poly.factor()
    singular = infinity > 1 or any(m > 1 for _, m in factors)
    assert singular == (infinity > 1 or poly.gcd(poly.derivative()).degree() > 0)
    if singular:
        return ()
    direct = [p.degree() for p, _ in factors] + [1]*infinity
    q = poly.modulus()
    x = nmod_poly([0, 1], q)
    first = x.pow_mod(q, poly)
    m = (first - x).gcd(poly).degree()
    n = (first.pow_mod(q, poly) - x).gcd(poly).degree()
    assert n >= m and (n - m) % 2 == 0
    inferred = [1]*(m + infinity) + [2]*((n - m)//2)
    if n < poly.degree():
        inferred.append(poly.degree() - n)
    assert sorted(inferred) == sorted(direct) and sum(direct) == 5
    return tuple(sorted(direct, reverse=True))


def roots(q, size):
    assert (q - 1) % (2*size) == 0
    a = next(a for a in range(2, q) if pow(a, (q - 1)//2, q) == q - 1)
    z = pow(a, (q - 1)//(2*size), q)
    values = sorted({pow(z, j, q) for j in range(1, 2*size, 2)})
    assert len(values) == size and all(pow(x, size, q) == q - 1 for x in values)
    return values, a


def census():
    x = nmod_poly([0, 1], 11)
    counts = Counter()
    for coeff in product(range(11), repeat=4):
        f = nmod_poly([*coeff, 0, 1], 11)
        forward = f + 1
        flipped = nmod_poly(list(reversed(forward.coeffs())), 11)
        pattern = fiber(forward)
        assert fiber(flipped) == pattern and fiber((f + 1) + (f - 1)) == fiber(f)
        counts[pattern] += 1
    assert counts[(3, 2)] and counts[()] and len(counts) == 8
    assert not fiber((x**5 + 1) - (x**5 - 1))
    print("Depressed q=11, singular=()", sorted(counts.items()))
    assert len({(t**5 + 1) % 13 for t in range(13)}) == 13
    assert any(655361 % p == 0 for p in primes_through(isqrt(655361)))
    independent = {
        41: (["311"]*4, ["221", "221", "5", "5"]),
        241: (["5"]*8, ["311", "41", "41", "2111", "311", "221", "221", "2111"]),
    }
    for q, size in ((41, 4), (241, 8), (163841, 16384)):
        assert all(q % p for p in primes_through(isqrt(q)))
        values, nonresidue = roots(q, size)
        x = nmod_poly([0, 1], q)
        f = x**5 + x
        one = x**0
        arms = [("ordinary", f, one), ("inverse", one, f), ("fraction", f + 1, f - 1)]
        if q == 163841:
            assert (size - 20)**2 > 34**2*q
            dickson = x**5 - 5*x**3 + 5*x
            arms.extend([("translated", x**5 + 1, one), ("Dickson", dickson, one),
                         ("pure", x**5, one), ("reflection", dickson - 2, dickson + 2),
                         ("rescaled", nonresidue*(dickson - 2), dickson + 2)])
        for label, a, c in arms:
            types = [fiber(a - value*c) for value in values]
            if q in independent:
                expected = independent[q][1] if label == "fraction" else independent[q][0]
                assert ["".join(map(str, t)) for t in types] == expected
                continue
            counts = Counter(types)
            scores = [sum(n*weights(t)[i] for t, n in counts.items() if t) for i in (0, 1)]
            print("Panel", q, label, "singular", counts[()], "5", counts[(5,)], "weights", scores)
            if label in ("pure", "reflection"):
                pattern = (1, 1, 1, 1, 1) if label == "pure" else (2, 2, 1)
                assert counts[pattern] == size and scores == [0, 0]
            else:
                assert min(scores) > 0


def torus(q, size):
    """Parametrize z in F_q[i] by its real/imaginary coordinates on the unit circle."""
    assert q % 4 == 3 and q % 5 == 1 and q + 1 == 4*size
    assert all(q % p for p in primes_through(isqrt(q)))
    squares = {t*t % q: t for t in range(q)}
    lifts = []
    for t in range(q):
        inv = pow(1 + t*t, -1, q)
        real = (1 - t*t)*inv % q
        imag = 2*t*inv % q
        # z^(2D)=-1 iff z is nonsquare on the cyclic norm-one torus.
        if (2*(real + 1)) % q not in squares:
            lifts.append((real, imag))
    assert len(lifts) == 2*size
    totals = []
    for b in (1, -1, 2, -2, 3, -3, 5):
        if b % q in squares:
            r, s = squares[b % q], 0
        else:
            r, s = 0, squares[-b % q]
        count = 0
        for x, y in lifts:
            numerator = (r + x)**2 + (s + y)**2
            denominator = (r - x)**2 + (s - y)**2
            norm = numerator * pow(denominator, -1, q) % q
            assert norm
            count += pow(norm, (q - 1)//5, q) == 1
        assert count % 2 == 0
        totals.append(count//2)
    expected = [2, 2, 0, 0, 2, 2, 2] if q == 31 else [378, 378, 426, 426, 408, 408, 412]
    assert totals == expected
    print("Torus", q, totals)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable validation")
    for level in (21, 23):
        inventory(level, 34, 5, 647)
        inventory(level, 34, 1, 2060)
        inventory(level, 14, 5, 1700)
        torus_inventory(level)
    check_groups()
    check_heights()
    census()
    torus(31, 8)
    torus(8191, 2048)
