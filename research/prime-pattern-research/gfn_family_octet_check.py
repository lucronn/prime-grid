"""Independent scalar checks of the terminal octet square, including its product count.

In a product of r fields of total dimension D the square spans all outputs
by polarization. Pick D independent product-output columns. At most r of
their dual basis functionals together cover every field. A combination
nonzero on each field exists since q > r (avoid r proper subspaces).
It kills at least D-r columns. Its contracted polar form is nonsingular
by invertibility in each field, and each surviving product has rank at
most two. Thus at least max(D, D-r+ceil(D/2)) products are necessary.
This also applies to two independent jobs, doubling D and r.
"""

from collections import Counter
from itertools import combinations_with_replacement, count
from math import isqrt
from random import Random


ORDER = 1 << 19


def square_root(n, q, nonsquare):
    """Tonelli-Shanks for the nonzero square discriminants."""
    odd = q - 1
    while odd % 2 == 0:
        odd //= 2
    order = (q - 1) // odd
    z = pow(nonsquare, odd, q)
    root = pow(n, (odd + 1) // 2, q)
    residue = pow(n, odd, q)
    while residue != 1:
        size = 1
        test = residue
        while test != 1:
            test = test * test % q
            size *= 2
        assert size < order
        step = pow(z, order // (2 * size), q)
        root = root * step % q
        z = step * step % q
        residue = residue * z % q
        order = size
    assert root * root % q == n
    return root


def interpolation_column(t, nodes, q):
    coefficients = [1]
    denominator = 1
    for other in nodes:
        if other == t:
            continue
        denominator = denominator * (t - other) % q
        shifted = [0] + coefficients
        for i, value in enumerate(coefficients):
            shifted[i] = (shifted[i] - other * value) % q
        coefficients = shifted
    scale = pow(denominator, -1, q)
    return [a * scale % q for a in coefficients]


def leaf(d, c, q, nonsquare):
    if d == 1:
        yield [1], [1], [1]
        return
    k = d // 2
    nodes = {}
    for t in count():
        discriminant = (pow(t, d, q) - c) % q
        assert discriminant and t < q
        if pow(discriminant, (q - 1) // 2, q) == 1:
            nodes[t] = square_root(discriminant, q, nonsquare)
            if len(nodes) == 3*k - 1:
                break
    for t, s in nodes.items():
        row = [pow(t, i, q) for i in range(k)]
        left = row + [x * (t**k + s) % q for x in row]
        right = row + [x * (t**k - s) % q for x in row]
        # Interpolate the degree <= 3k-2 polynomial before folding X^d=c.
        column = interpolation_column(t, nodes, q)
        for i, a in enumerate(column[d:]):
            column[i] = (column[i] + a * c) % q
        yield left, right, column[:d]


def circuit(q, nonsquare, r, copies):
    # Enumerate all leaves directly. Each root of X^d-c has order 8*ORDER,
    # so its Frobenius orbit length d proves the leaf irreducible.
    d = 8 // copies
    assert next(i for i in range(1, 9) if pow(q, i, 8*ORDER) == 1) == d
    root = pow(nonsquare, (q-1) // (copies*ORDER), q)
    constants = {pow(root, r + j*ORDER, q) for j in range(copies)}
    assert len(constants) == copies
    w = pow(root, r*copies, q)
    gates = []
    basis = []
    for c in sorted(constants):
        assert pow(c, copies, q) == w
        if d > 1:
            assert pow(c, (q-1)//2, q) == q-1
        # The CRT projector is (1/copies) sum_j (X^d/c)^j.
        powers = [pow(c, j, q) for j in range(copies)]
        projector = [pow(copies * h, -1, q) for h in powers]
        for i, (left, right, column) in enumerate(leaf(d, c, q, nonsquare)):
            u = [h*x % q for h in powers for x in left]
            v = [h*x % q for h in powers for x in right]
            z = [h*x % q for h in projector for x in column]
            gates.append((u, v, z))
            if i < d:
                basis.append(z + [int(i == d-1)])
    assert len(gates) == max(8, 12-copies) and len(basis) == 8
    return w, gates, basis


def eliminate(rows, q):
    """Require an invertible leading square block and reduce it to identity."""
    for i in range(len(rows)):
        pivot = next(j for j in range(i, len(rows)) if rows[j][i])
        rows[i], rows[pivot] = rows[pivot], rows[i]
        inverse = pow(rows[i][i], -1, q)
        rows[i] = [a * inverse % q for a in rows[i]]
        for j, row in enumerate(rows):
            if i != j and row[i]:
                rows[j] = [(a - row[i]*b) % q for a, b in zip(row, rows[i], strict=True)]


def dot(u, v):
    return sum(a*b for a, b in zip(u, v, strict=True))


def rank_check(q, w, gates, basis, copies):
    eliminate(basis, q)
    dual = [row[-1] for row in basis]
    weights = [dot(dual, z) % q for _, _, z in gates]
    assert weights.count(0) == 8-copies
    matrix = []
    for i in range(8):
        row = []
        for j in range(8):
            coefficient = sum(a*(u[i]*v[j] + u[j]*v[i])
                              for a, (u, v, _) in zip(weights, gates, strict=True))
            expected = 2 * dual[(i+j) % 8] * (w if i+j >= 8 else 1)
            assert (coefficient - expected) % q == 0
            row.append(coefficient % q)
        matrix.append(row)
    eliminate(matrix, q)
    for jobs in (1, 2):
        assert jobs * len(gates) == max(8*jobs, (12-copies)*jobs)


def school(f, w, q):
    result = [0] * 8
    for i, a in enumerate(f):
        for j, b in enumerate(f):
            result[(i+j) % 8] += a * b * (w if i+j >= 8 else 1)
    return [x % q for x in result]


def products(gates, f, q):
    return [dot(u, f) * dot(v, f) % q for u, v, _ in gates]


def combine(gates, values, q):
    result = [0] * 8
    for value, (_, _, column) in zip(values, gates, strict=True):
        for i, coefficient in enumerate(column):
            result[i] += value * coefficient
    return [x % q for x in result]


def replay(q, w, gates, g, r, rng, totals):
    # The eight squares and 28 pair sums determine every quadratic coefficient.
    for i, j in combinations_with_replacement(range(8), 2):
        f = [0] * 8
        f[i] = f[j] = 1
        assert combine(gates, products(gates, f, q), q) == school(f, w, q)
        totals["basis probes"] += 1

    # Every odd exponent has a unique expression r+8u, 0<=u<ORDER/8.
    # Substituting aX with a=g^u reduces that terminal to this representative.
    for u in (0, 1, 17_209, ORDER//8 - 1):
        a = pow(g, u, q)
        target = pow(g, r + 8*u, q)
        assert pow(a, 8, q)*w % q == target
        shifts = [pow(a, i, q) for i in range(8)]
        first = None
        for job in range(2):
            f = [rng.randrange(1, q) for _ in range(8)]
            scaled = [x*h % q for x, h in zip(f, shifts, strict=True)]
            values = products(gates, scaled, q)
            result = combine(gates, values, q)
            expected = school(f, target, q)
            assert result == [x*h % q for x, h in zip(expected, shifts, strict=True)]
            totals["job squares"] += 1
            if job == 0:
                first = values
                for i in range(len(values)):
                    wrong = values.copy()
                    wrong[i] = (wrong[i] + 1) % q
                    assert combine(gates, wrong, q) != result
                    totals["product faults"] += 1
            else:
                i = next(i for i in range(len(values)) if values[i] != first[i])
                values[i] = first[i]
                assert combine(gates, values, q) != result
                totals["job mixups"] += 1


def main():
    primes = [q for q in range(810_024_961, 1_103_626_242, ORDER)
              if all(q % a for a in range(3, isqrt(q)+1, 2))]
    assert len(primes) == 64 and all((q-1) % ORDER == 0 for q in primes)
    degrees = Counter()
    totals = Counter()
    rng = Random(2026122308)
    for q in primes:
        nonsquare = next(a for a in count(2) if pow(a, (q-1)//2, q) == q-1)
        g = pow(nonsquare, (q-1)//ORDER, q)
        assert pow(g, ORDER//2, q) == q-1
        copies = next(m for m in (8, 4, 2, 1) if (q-1) % (m*ORDER) == 0)
        degrees[8//copies] += 1
        for r in (1, 3, 5, 7):
            w, gates, basis = circuit(q, nonsquare, r, copies)
            assert w == pow(g, r, q)
            rank_check(q, w, gates, basis, copies)
            replay(q, w, gates, g, r, rng, totals)
            totals["representatives"] += 1
            totals["products per set of representatives"] += len(gates)
    print("Fields by irreducible degree", dict(sorted(degrees.items())))
    print("Terminals by scaling", len(primes)*ORDER//2)
    print("Products per complete set of terminals",
          totals["products per set of representatives"] * (ORDER//8))
    for name, total in totals.items():
        print(name, total)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
