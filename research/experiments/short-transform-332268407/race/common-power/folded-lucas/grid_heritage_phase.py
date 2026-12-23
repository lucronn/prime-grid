"""Exact reduced checks of dyadic Jacobi sums on the generalized Fermat grid."""
from collections import Counter
from itertools import product
from math import prod

from flint import fmpz

from grid_heritage_frobenius import phase


def multiply_linear(poly, base, j):
    """Multiply by 1 - base*X^(-j) modulo X^D+1."""
    degree = len(poly)
    out = poly.copy()
    for i, value in enumerate(poly):
        index = (i-j) % (2*degree)
        out[index % degree] -= base*value if index < degree else -base*value
    return out


def predicted(base, m, powers, sign):
    """Every nonprincipal tuple, with sign -1 for the prime prediction."""
    degree = m//2
    out = [sign**(len(powers)-1)] + [0]*(degree-1)
    for j in range(1, m, 2):
        inv = pow(j, -1, m)
        total = sum((-a*inv) % m for a in powers)
        for _ in range((total-1)//m):
            out = multiply_linear(out, base, j)
    return out


def root_indices(base, m, q):
    table = {pow(base, j, q): j for j in range(m)}
    assert len(table) == m and (q-1) % m == 0
    return [-1] + [table[pow(x, (q-1)//m, q)] for x in range(1, q)]


def field_counts(logs, k):
    """Count tuples of nonzero field elements summing to one."""
    q = len(logs)
    counts = Counter()
    for prefix in product(range(1, q), repeat=k-1):
        x = (1-sum(prefix)) % q
        if x:
            counts[tuple(logs[t] for t in prefix)+(logs[x],)] += 1
    return counts


def combine(counts, local, m):
    out = Counter()
    for left, a in counts.items():
        for right, b in local.items():
            index = tuple((x+y) % m for x, y in zip(left, right))
            out[index] += a*b
    return out


def jacobi(counts, m, powers):
    degree = m//2
    coeffs = [0]*degree
    for indices, count in counts.items():
        exponent = sum(x*y for x, y in zip(indices, powers)) % m
        coeffs[exponent % degree] += count if exponent < degree else -count
    return coeffs


def root_mod_prime(p, order):
    # Each order here is a power of two or a prime.
    least_prime = 2 if order % 2 == 0 else order
    for x in range(2, p):
        y = pow(x, (p-1)//order, p)
        if pow(y, order//least_prime, p) != 1:
            return y
    raise AssertionError("missing root")


def direct_gauss(base, n, m, logs, sign):
    """Direct Gauss sums for the squarefree ring, at a separate split prime."""
    p = 1+m*n
    while not fmpz(p).is_prime():
        p += m*n
    root = root_mod_prime(p, m)
    additive = prod(root_mod_prime(p, q) for q in logs) % p
    sums = [0]*m
    for x in range(1, n):
        if any(x % q == 0 for q in logs):
            continue
        index = sum(row[x % q] for q, row in logs.items()) % m
        term = pow(additive, x, p)
        unit = pow(root, index, p)
        for a in range(m):
            sums[a] += term
            term = term*unit % p
    assert sums[0] % p == sign % p
    for a in range(1, m):
        for b in range(m):
            c = -(a+b) % m
            target = sign
            for j in range(1, m, 2):
                inv = pow(j, -1, m)
                total = sum((-t*inv) % m for t in (a, b, c))
                assert total % m == 0
                target *= pow(1-base*pow(root, -j, p), total//m, p)
            assert (sums[a]*sums[b]*sums[c]-target) % p == 0
        value = prod(pow(1-base*pow(root, -j, p), (-a*pow(j, -1, m)) % m, p)
                     for j in range(1, m, 2))
        assert (pow(sums[a], m, p)-value) % p == 0
    return (m-1)*(m+1)


def check_label(base, r, arities):
    m = 1 << r
    n = base**(m//2)+1
    factors = {int(q): int(e) for q, e in fmpz(n).factor()}
    assert prod(q**e for q, e in factors.items()) == n
    assert all(fmpz(q).is_prime() for q in factors)
    sign = (-1)**sum(factors.values())
    logs = {q: root_indices(base, m, q) for q in factors}
    if r >= 3:
        assert sum(e*logs[q][3] for q, e in factors.items()) % m == phase(base, r)
    assert sum(e*logs[q][4] for q, e in factors.items()) % m == 0
    counts = Counter(labels=1)
    if fmpz(n).is_prime():
        counts["primes"] += 1
    elif max(factors.values()) > 1:
        counts["repeated"] += 1
    else:
        counts["squarefree odd" if sign < 0 else "squarefree even"] += 1
    if n <= 65537 and max(factors.values()) == 1:
        counts["Gauss products"] += direct_gauss(base, n, m, logs, sign)

    for k in arities:
        table = Counter({(0,)*k: 1})
        for q, e in factors.items():
            local = field_counts(logs[q], k)
            for _ in range(e):
                table = combine(table, local, m)
        expected = prod((((q-1)**k-(-1)**k)//q)**e for q, e in factors.items())
        assert sum(table.values()) == expected
        prime_total = ((n-1)**k-(-1)**k)//n
        ratio = (-sign)**(k-1)
        offset, remainder = divmod(prime_total-ratio*expected, m**k)
        assert remainder == 0 and offset % 2 == 0
        for powers in product(range(m), repeat=k):
            prime_count = offset + ratio*table[powers]
            assert prime_count >= 0 and (prime_count-table[powers]) % 2 == 0
            counts["bins"] += 1
            if not any(powers):
                continue
            actual = jacobi(table, m, powers)
            assert actual == predicted(base, m, powers, sign)
            prime_prediction = predicted(base, m, powers, -1)
            assert (actual == prime_prediction) == (ratio == 1)
            counts["Jacobi sums"] += 1
            if ratio == 1 and not counts["primes"]:
                if counts["repeated"]:
                    counts["formal repeated matches"] += 1
                else:
                    counts["squarefree composite matches"] += 1
    return counts


def reduction_at_three():
    """Check the two-carry product as a polynomial over F_3."""
    checks = 0
    for r in range(3, 11):
        m = 1 << r
        for base in (8, 16, 24):
            poly = [1]+[0]*(m//2-1)
            for j in range(1, m, 2):
                for _ in range(2-(3*pow(j, -1, m))//m):
                    poly = [x % 3 for x in multiply_linear(poly, base, j)]
            target = [0]*(m//2)
            index = -3*phase(base, r) % m
            target[index % (m//2)] = 1 if index < m//2 else 2
            assert poly == target
            checks += 1
    return checks


if __name__ == "__main__":
    total = Counter()
    for r, bases in [(2, (8, 16, 24, 32, 72, 568)),
                     (3, (8, 16, 24, 40, 64, 1600)), (4, (8, 40))]:
        for base in bases:
            arities = [2]
            if r == 2 and base in (8, 32, 72):
                arities.extend((3, 4))
            if r == 3 and base == 8:
                arities.append(3)
            total.update(check_label(base, r, arities))
    print("checks", dict(total))
    print("F_3 reductions", reduction_at_three())
    print("target pair entries", (1 << 44)-1)
