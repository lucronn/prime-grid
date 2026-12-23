"""Check the rational neighboring-moment series and inverse-orbit obstruction."""

import resource
from itertools import product
from time import process_time

from flint import fq_default_ctx

from grid_inspector_mersenne_moments import column, moments
from grid_inspector_mersenne_neighbors import active_indices
from grid_inspector_mersenne_subset import square_row


def binomial(n):
    """Coefficients of (1+T)^n packed low degree first."""
    value = 1
    while n:
        bit = n & -n
        value ^= value << bit
        n -= bit
    return value


def formal_checks():
    checks = 0
    for h in range(4, 12):
        limit = 1 << (h - 3)
        for t in range(limit):
            g = 1 + 8 * t
            denominator = binomial(g) >> 1
            remainder = (binomial(7 * t) ^ binomial(8 * t)) >> 1
            selected = []
            for j in range(1, limit):
                if remainder & 1:
                    selected.append(j)
                    remainder ^= denominator
                remainder >>= 1
            assert selected == active_indices(column(g, h), h)
            checks += limit - 1
    print("Formal coefficients", checks)


def insert(pivots, bits):
    while bits:
        pivot = bits.bit_length()
        if pivot not in pivots:
            pivots[pivot] = bits
            return True
        bits ^= pivots[pivot]
    return False


def orbit_bit(w, j):
    return int((w ** (8 * j - 1) + (w + 1) ** (8 * j - 1) + 1).trace())


def spectral_checks():
    for p in (5, 7, 9, 11, 13):
        field = fq_default_ctx(2, p, "x")
        modulus = (1 << p) - 1
        row = square_row(modulus)
        series = moments(row, p)
        limit = 1 << (p - 3)
        expected = [(series >> (8 * j - 1) ^ series >> 1) & 1 for j in range(1, limit)]
        # The all-ones row evaluates to zero away from the identity.
        if row.bit_count() > modulus // 2:
            row ^= (1 << modulus) - 1
        support = [i for i in range(modulus) if row >> i & 1]
        visited = set()
        active = 0
        actual = [0] * (limit - 1)
        for index in range(1, modulus):
            if index in visited:
                continue
            orbit = {
                sign * (index << i) % modulus for i in range(p) for sign in (-1, 1)
            }
            visited.update(orbit)
            a = field.gen() ** index
            value = sum((a**r for r in support), field.zero())
            assert value == 0 or value == 1
            if value == 1:
                active += len(orbit)
                w = a / (1 + a)
                for j in range(1, limit):
                    actual[j - 1] ^= orbit_bit(w, j)
        assert len(visited) == modulus - 1 and actual == expected
        rank = active + (active // 2) % 2
        if rank and len(expected) >= 2 * rank + 1:
            packed = sum(bit << i for i, bit in enumerate(expected))
            pivots = {}
            for i in range(rank + 1):
                insert(pivots, (packed >> i) & ((1 << (rank + 1)) - 1))
            assert len(pivots) == rank
            print("Hankel dimension and rank", rank + 1, rank)
        print("p, active points, exact neighboring bits", p, active, len(expected))


def dependent_example(field):
    # Weights with a 16-dimensional cyclic span at p=257.
    small = fq_default_ctx(2, 16, "a")
    z = small.gen() ** 255
    assert z != 1 and z**257 == 1
    a, x, w = small.one(), field.gen(), field.zero()
    for _ in range(257):
        if int(a.trace()):
            w += x
        x *= x
        a *= z
    return w


def independent_products(terms):
    pivots = {}
    basis = []
    for value, indices in terms:
        bits = sum(int(b) << i for i, b in enumerate(value.to_list()))
        if insert(pivots, bits):
            basis.append((value, indices))
    return basis


def check_expansion(w, h, indices):
    degree = len(indices)
    terms = []
    for shifts in product((0, 1), repeat=degree):
        j = sum(1 << (i + b - 3) for i, b in zip(indices, shifts))
        assert 1 <= j < 1 << (h - 3) and j.bit_count() <= degree
        terms.append(orbit_bit(w, j))
    assert sum(terms) % 2 == 1


def orbit_checks():
    for p in (131, 137, 257):
        field = fq_default_ctx(2, p, "x")
        w = dependent_example(field) if p == 257 else field.gen()
        u = w * w + w
        h = (p + 3) // 4
        start = independent_products((u ** (1 << i), (i,)) for i in range(3, h - 3))
        assert len(start) == (16 if p == 257 else h - 6)
        basis = [(field.one(), ())]
        sizes = []
        witnesses = []
        for degree in range(1, 6):
            basis = independent_products(
                (v * x, indices + choice) for v, indices in basis for x, choice in start
            )
            sizes.append(len(basis))
            assert len(basis) >= min(p, degree * (len(start) - 1) + 1)
            for value, indices in basis:
                if int((value / u).trace()):
                    check_expansion(w, h, indices)
                    witnesses.append(degree)
                    break
            if len(basis) == p or p == 257:
                break
        assert witnesses and (sizes[-1] == p or 1 in witnesses)
        for degree in range(2, 6):
            # Force carries by using the same conjugate in every factor.
            i = next(
                i for i in range(3, h - 3) if int((u ** (degree << i) / u).trace())
            )
            check_expansion(w, h, (i,) * degree)
        print("p, product dimensions, witness degrees", p, sizes, witnesses)


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (5, 6))
    started = process_time()
    formal_checks()
    spectral_checks()
    orbit_checks()
    print("CPU seconds", process_time() - started)
