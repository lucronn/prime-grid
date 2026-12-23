"""Exact small determinants, inverse columns, permutation cycles and trace checks."""

from collections import Counter
from math import gcd

from character import jacobi
from cycle_bit import SMALL_EXPONENTS, WITNESSES, first_witness, order_twos
from order_check import order
from overlap_check import factor
from structure import primes_through


def solve_column(n, b):
    """Sparse Gaussian elimination on (I+U_b)w=e_1 in characteristic three."""
    inverse = pow(b, -1, n)
    pivots = {}
    used = 0
    determinant = 1
    for x in range(1, n):
        y = x*inverse % n
        row = {x: 1}
        row[y] = row.get(y, 0)+1
        right = int(x == 1)
        while row:
            j = min(row)
            if j not in pivots:
                break
            pivot, constant = pivots[j]
            scale = row[j]*pivot[j] % 3  # Nonzero elements are self-inverse.
            for k, v in pivot.items():
                entry = (row.get(k, 0)-scale*v) % 3
                if entry:
                    row[k] = entry
                else:
                    row.pop(k, None)
            right = (right-scale*constant) % 3
        if not row:
            return 0, None
        # Reordering the triangular rows costs the sign of their pivot permutation.
        if (used >> j).bit_count() % 2:
            determinant = -determinant
        used |= 1 << j
        determinant = determinant*row[j] % 3
        pivots[j] = row, right
    result = [0]*n
    for j in range(n-1, 0, -1):
        row, right = pivots[j]
        result[j] = row[j]*(right-sum(v*result[k] for k, v in row.items())) % 3
    return determinant, result


def cycles(n, g):
    seen = set()
    for x in range(1, n):
        if x in seen:
            continue
        orbit = []
        y = x
        while y not in seen:
            seen.add(y)
            orbit.append(y)
            y = y*g % n
        assert y == x
        yield orbit


def local_parity(parts, g, s):
    return sum(e for q, e in parts if (q-1) % 2**s == 0
               and pow(g, (q-1)//2, q) == q-1) % 2


def controls():
    counts = Counter()
    primes = primes_through(100)
    for n in range(3, 96, 2):
        parts = factor(n, primes)
        for g in range(2, 10):
            if gcd(g, n) != 1:
                continue
            lengths = [len(o) for o in cycles(n, g)]
            assert all(lengths[0] % length == 0 for length in lengths)
            orders = [order(q, g, False, counts) for q, _ in parts]
            for (q, _), value in zip(parts, orders):
                assert 2**order_twos(q, g) == value & -value
            for s in range(1, 6):
                b = pow(g, 2**(s-1), n)
                determinant, column = solve_column(n, b)
                orbits = list(cycles(n, b))
                singular = any(len(o) % 2 == 0 for o in orbits)
                assert determinant == int(not singular)
                assert singular == any(v % 2**s == 0 for v in orders)
                assert singular == (lengths[0] % 2**s == 0)
                parity = sum(length % 2**s == 0 for length in lengths) % 2
                assert parity == local_parity(parts, g, s)
                counts["matrices"] += 1
                counts["singular"] += singular
                counts["odd parity"] += parity
                counts["even with singular"] += singular and not parity
                if column is not None:
                    expected = [0]*n
                    for j, x in enumerate(orbits[0]):
                        expected[x] = (2 if j % 2 == 0 else 1)
                    assert column == expected
                    counts["inverse columns"] += 1
            for j in range(1, 9):
                scale = pow(g, j, n)
                divisor = gcd(scale-1, n)
                for shift in range(4):
                    fixed = sum((scale*x+shift) % n == x for x in range(n))
                    assert fixed == (divisor if shift % divisor == 0 else 0)
                    counts["affine traces"] += 1
    print("cycle and trace controls", dict(counts))
    for n in (25, 1365):
        lengths = [len(o) for o in cycles(n, 2)]
        hits = sum(v % 4 == 0 for v in lengths)
        assert hits > 0 and hits % 2 == 0 and solve_column(n, 4)[0] == 0
        assert not local_parity(factor(n, primes), 2, 2)
        print("parity counterexample, Jacobi, qualifying cycles", n, jacobi(2, n), hits)
    assert jacobi(2, 1365) == -1


def independent_census():
    """Use Euler's phi and full order reduction, independently of the powered tests."""
    totals = Counter()
    fallback = []
    for m in SMALL_EXPONENTS:
        d = 2**m
        primes = primes_through(d)
        for k in range(d//2+1, d, 2):
            n = 1+k*d
            parts = factor(n, primes)
            if parts[0][0] <= 23:
                continue
            prime = parts == [(n, 1)]
            totals["proved by division"] += prime
            negative = [g for g in WITNESSES if local_parity(parts, g, 1)]
            g = negative[0] if negative else None
            assert g == first_witness(n)
            period = None
            if g is None:
                fallback.append((n, prime))
            else:
                period = n
                for q, _ in parts:
                    period = period//q*(q-1)
                for q, e in factor(period, primes):
                    for _ in range(e):
                        if pow(g, period//q, n) != 1:
                            break
                        period //= q
                assert pow(g, period, n) == 1
                assert (period % d == 0) == prime
                for s in (3, 4, m):
                    assert (period % 2**s == 0) == any(
                        order_twos(q, g) >= s for q, _ in parts)
            for key, s in (("s=3", 3), ("s=4", 4), ("s=m", m)):
                totals[key] += period is None or period % 2**s == 0
    print("independent census", dict(totals), "fallback (N, prime)", fallback)


if __name__ == "__main__":
    controls()
    independent_census()
