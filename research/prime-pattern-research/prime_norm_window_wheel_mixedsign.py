"""Mixed Euler endpoints, mod-four projection, exact identities and affine controls."""

from collections import Counter
from itertools import product
from math import gcd

from character import jacobi
from prime_norm_window_wheel_oddsign import TRIAL, divisors, insert
from prime_norm_window_wheel_quarterroot import R


def projection(level, j, b, c):
    """Labels of 1+c X^j Z^b after taking the odd coefficient modulo four."""
    assert c % 2 and j > 0
    b = (b + (level//2 if c % 4 == 1 else 0)) % level
    while 2*b >= level:
        b -= level//2
        yield j, b
        j *= 2
        b *= 2
    yield j, b


def rank(columns):
    labels = {}
    basis = {}
    for support in columns:
        mask = 0
        for term in support:
            index = labels.setdefault(term, len(labels))
            mask ^= 1 << index
        insert(basis, mask)
    return len(basis)


def square_mod_four(coeff):
    degree = len(coeff)
    square = [0]*degree
    for j, x in enumerate(coeff):
        for k, y in enumerate(coeff):
            index = j+k
            square[index % degree] += x*y if index < degree else -x*y
    return tuple(v % 4 for v in square)


def local_check():
    for degree in (2, 4, 8):
        counts = Counter()
        # A change by twice an integral vector preserves the square modulo four.
        for w in product(range(2), repeat=degree):
            if sum(w) % 2 == 0:
                continue
            result = square_mod_four(w)
            counts["unit"] += 1
            if any(result[1::2]):
                counts["upstairs"] += 1
                continue
            even, odd = w[::2], w[1::2]
            if any(even):
                assert not any(odd)
                assert result[::2] == square_mod_four(even)
                counts["square"] += 1
            else:
                value = square_mod_four(odd)
                assert result[::2] == ((-value[-1]) % 4,) + value[:-1]
                counts["twist"] += 1
        print("local degree", degree, dict(counts))


def prime(n):
    assert 1 < n < 50000**2
    for q in TRIAL:
        if q*q > n:
            return True
        if n % q == 0:
            return False
    raise AssertionError("incomplete table")


def signs_mod_prime(p, x, z, level, u):
    bits = 0
    signs = {}
    powers = [pow(z, b, p) for b in range(level)]
    for j in range(1, 4):
        y = pow(x, j, p)
        for b, zb in enumerate(powers):
            v = (1-y*zb) % p
            symbol = jacobi(v, p)
            assert symbol and pow(v, (p-1)//2, p) == symbol % p
            signs[j, b] = symbol
            bits = (bits << 1) | (symbol < 0)
    for b in range(level//2):
        assert signs[1, b]*signs[1, b+level//2] == signs[2, 2*b]
    assert (-1)**sum(signs[1, b] < 0 for b in range(level)) == jacobi(1-pow(x, u, p), p)
    return bits


def cosets(level, m):
    checks = []
    basis = {}
    counts = Counter()
    q = 2
    while q <= level:
        stride = level//q
        for j in range(1, 4):
            target = q*j % m
            direction = 1
            if target > m//2:
                target = m-target
                direction = -1
            if target > 3:
                continue
            for b in range(stride):
                # With inversion the monomial contributes sign (-1)^(q*b) = 1.
                last = direction*q*b % level
                mask = 1 << (3*level-1-((target-1)*level+last))
                for offset in range(b, level, stride):
                    mask ^= 1 << (3*level-1-((j-1)*level+offset))
                before = len(basis)
                insert(basis, mask)
                if len(basis) > before:
                    counts[q, j] += 1
                checks.append(mask)
        q *= 2
    return checks, 3*level-len(basis), dict(counts)


def column_audit():
    trial = [p for p in TRIAL if p <= 251]
    for residue in (1, 3):
        vectors = [0]*(len(FEATURES)+1)
        rows = 0
        for r in range(16, 46):
            level = 2**r
            for u in range(3, 1534, 6):
                if u % 4 != residue:
                    continue
                m = level+u
                n = 1+m*level
                if any(n % q == 0 for q in trial) or pow(6, (n-1)//2, n) != n-1:
                    continue
                x = -pow(3, level//2, n)
                z = pow(3, u, n)*x*x % n
                shifts = {-1: -m, 0: 1, 1: level}
                values = [jacobi(1+sign*shifts[d]*pow(x, j, n)*pow(z, b, n), n)
                          for d, j, b, sign in FEATURES]
                if 0 in values:
                    continue
                for col, value in enumerate([-1]+values):
                    vectors[col] = 2*vectors[col]+(value < 0)
                rows += 1
        dimension = 0
        while any(vectors):
            pivot = max(vectors)
            vectors = [min(v, v ^ pivot) for v in vectors]
            dimension += 1
        print("transposed u mod 4, rows, rank", residue, rows, dimension)


def auxiliary():
    total = Counter()
    for r, u in product(range(3, 7), (3, 9)):
        level = 1 << r
        m = level+u
        factors = divisors(m)
        checks, dimension, counts = cosets(level, m)
        projected = rank(projection(level, j, b, -1)
                         for j in range(1, 4) for b in range(level))
        assert projected == 3*level-level//2
        basis = {}
        rows = 0
        for k in range(1, 65536, 2):
            p = 1+level*m*k
            if p % 24 != 17 or not prime(p):
                continue
            x = -pow(3, level*k//2, p) % p
            z = pow(3, m*k, p)
            assert pow(z, level//2, p) == p-1 and pow(x, m, p) == 1
            if any(pow(x, m//q, p) == 1 for q in factors):
                total["nonprimitive"] += 1
                continue
            bits = signs_mod_prime(p, x, z, level, u)
            assert all((bits & mask).bit_count() % 2 == 0 for mask in checks)
            total["coset checks"] += len(checks)
            insert(basis, bits)
            rows += 1
            if rows == 3*level+48:
                break
        assert len(basis) <= dimension <= projected - (u == 3)
        print("coset dimension, independent laws by (q,j)", dimension, counts)
        total["rows"] += rows
        total["signs"] += rows*3*level
        total["doubling"] += rows*level//2
        print("aux r,u, rows, projected, observed, deficit",
              r, u, rows, projected, len(basis), projected-len(basis))
    print("auxiliary", dict(total))


FEATURES = list(product((-1, 0, 1), (1, 3, 5, 7), range(3), (-1, 1)))


def projected_ranks(u):
    level = 1 << 16
    first, second = [], []
    for d, j, b, sign in FEATURES:
        c = sign*pow(-u, d, 4)
        first.append([(0, term) for term in projection(level, j, b, c)])
        second.append([(1, term) for term in projection(level, j+2*b, 0, c*(-1)**b)])
    return rank(first), rank(second), rank(a+b for a, b in zip(first, second))


def actual_row(level, m, n, u, x, z):
    shift = pow(3, u, n)
    assert z == shift*x*x % n
    indices = {j+2*b for _, j, b, _ in FEATURES}
    xp = {j: pow(x, j, n) for j in indices}
    zp = [1, z, z*z % n]
    factors = {d: pow(level, d, n) for d in (-1, 0, 1)}
    for d in factors:
        assert factors[d] == pow(-m, -d, n)
    bits = 1
    zeros = 0
    for d, j, b, sign in FEATURES:
        value = (1+sign*factors[d]*xp[j]*zp[b]) % n
        assert value == (1+sign*pow(-m, -d, n)*xp[j+2*b]*pow(shift, b, n)) % n
        symbol = jacobi(value, n)
        assert pow(value, (n-1)//2, n) == symbol % n
        zeros += symbol == 0
        bits = (bits << 1) | (symbol < 0)
    return bits, zeros


def direct():
    trial = [p for p in TRIAL if p <= 251]
    sample = {u: Counter() for u in (1, 3)}
    bases = {u: {} for u in sample}
    wrap_example = None
    for r in range(16, 46):
        level = 1 << r
        for u in range(3, 1534, 6):
            m = level+u
            n = 1+level*m
            stats = sample[u % 4]
            stats["raw"] += 1
            if any(n % q == 0 for q in trial):
                continue
            stats["screened"] += 1
            label = pow(3, (n-1)//2, n) == n-1
            assert label == (pow(6, (n-1)//2, n) == n-1)
            x = -pow(3, level//2, n) % n
            z = pow(3, m, n)
            assert (pow(z, level//2, n) == n-1) == (pow(x, m, n) == 1) == label
            if not label:
                if wrap_example is None:
                    a, b = 1+x, 1-x*pow(z, level//2, n)
                    if gcd(a*b, n) == 1 and jacobi(a, n) != jacobi(b, n):
                        wrap_example = r, u, n, jacobi(a, n), jacobi(b, n)
                continue
            stats["prime"] += 1
            bits, zeros = actual_row(level, m, n, u, x, z)
            stats["zeros"] += zeros
            if zeros:
                continue
            stats["complete"] += 1
            insert(bases[u % 4], bits)
    print("wrap composite", wrap_example)
    for residue, stats in sample.items():
        print("u mod 4, counts, projections, affine matrix rank", residue, dict(stats),
              projected_ranks(residue), len(bases[residue]))


if __name__ == "__main__":
    assert 4*(3**16+1)*2**57 < 2**(113-28)
    assert R+1 < 2**28 and (R+2)*(R+1) < 2**57
    print("113 square ceiling, percent, T4 days", 11300/(2*R-1),
          113*.0066899224*1_926_362/86400)
    local_check()
    auxiliary()
    direct()
    column_audit()
