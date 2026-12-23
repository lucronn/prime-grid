"""One binomial row for a batch and bounds on its normalized weights."""

import resource
from itertools import combinations, product
from math import comb, prod
from random import Random
from time import process_time

from flint import fmpz, fmpz_mod_poly_ctx, fmpz_poly, nmod_mat

FIELD = 65537


def integer_lucas(p):
    trace = 4
    for _ in range(p - 2):
        trace = trace * trace - 2
    return trace


def signed_progression(h):
    return sum(
        (-1 if (k - h) % 12 else 1) * comb(2 * h, k) for k in range(h % 6, 2 * h + 1, 6)
    )


def signed_product(exponents):
    offsets = [2 ** (p - 2) for p in exponents[:-1]]
    result = 0
    for signs in product((-1, 1), repeat=len(offsets)):
        h = 2 ** (exponents[-1] - 2) + sum(s * j for s, j in zip(signs, offsets))
        result += 3 * signed_progression(h) - 2**h
    return result


def weights(poly, top):
    return [int(poly[k]) * pow(comb(top, k), -1, FIELD) % FIELD for k in range(top + 1)]


def rank(row, r):
    return nmod_mat([row[i : i + r + 1] for i in range(len(row) - r)], FIELD).rank()


def recurrence_order(row):
    # Dependence of the derivative columns persists at the next order.
    lo, hi = 0, (len(row) + 1) // 2
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if rank(row, mid) == mid + 1:
            lo = mid
        else:
            hi = mid
    return hi


def direct():
    x = fmpz_poly([0, 1])
    phi = x**4 - x**2 + 1
    alpha = 2 + 2 * x - x**3
    cases = ((3, 5), (3, 7), (5, 7), (3, 5, 7), (3, 5, 7, 11))
    for group in cases:
        scales = [2 ** (p - 1) for p in group]
        a, n = min(scales), sum(scales)
        f = prod(1 + x**d for d in scales)
        assert sum(bool(c) for c in f) == 2 ** len(group)
        g = prod(x**d + (1 + x) ** (2 * d) for d in scales)
        answer = prod(integer_lucas(p) for p in group)
        assert answer == signed_product(group)
        assert g % phi == x**n * (alpha ** (n // 2) % phi) * answer % phi
        if group[-1] > 7:
            continue
        orders = []
        for c in (0, 1, -3):
            polynomial = g - c * x**n
            row = weights(polynomial, 2 * n)
            shifted = weights(polynomial(x - 1), 2 * n)
            order = recurrence_order(row)
            assert order == recurrence_order(shifted)
            floor = 2 * a + 1 if c == 1 else a
            assert order >= floor
            assert rank(shifted, floor - 1) == floor
            orders.append(order)
        print("Row", group, "n", n, "orders for c = 0, 1, -3", orders)
    print("Exact signed and polynomial identities", len(cases))


def groups():
    exponents = [p for p in range(3, 132, 2) if fmpz(p).is_prime()]
    labels = {p: 2**p - 1 for p in exponents}
    accepted = {p: bool(fmpz(m).is_prime()) for p, m in labels.items()}
    count = hits = many = 0
    for size in (2, 3, 4):
        for group in combinations(exponents, size):
            if group[-1] > 2 * group[0] - 2:
                continue
            modulus = prod(labels[p] for p in group)
            ring = fmpz_mod_poly_ctx(modulus)
            x = ring.gen()
            phi = x**4 - x**2 + 1
            value = ring.one()
            for p in group:
                term = pow(x, 2 ** (p - 1), phi) + pow(1 + x, 2**p, phi)
                value = value * term % phi
            observed = [p for p in group if all(int(c) % labels[p] == 0 for c in value)]
            assert observed == [p for p in group if accepted[p]]
            count += 1
            hits += len(observed)
            many += len(observed) >= 2
    print("Batches, prime occurrences, multiple-hit batches", count, hits, many)


def generic_orders():
    x = fmpz_poly([0, 1])
    rng = Random(27)
    checks = 0
    for d in (4, 8, 16, 32, 64):
        low = d + 1
        for _ in range(20):
            q = fmpz_poly([rng.randrange(-5, 6) for _ in range(d + 1)])
            if q(1) == 0:
                q += 1
            f = (1 + x**d) * q
            order = recurrence_order(weights(f, 2 * d))
            assert 4 * order * order >= d
            assert order == recurrence_order(weights(f(x - 1), 2 * d))
            low = min(low, order)
            checks += 1
        print("D, minimum sampled order", d, low)
    print("Alternate mask checks", checks)


def main():
    resource.setrlimit(resource.RLIMIT_CPU, (4, 5))
    start = process_time()
    direct()
    groups()
    generic_orders()
    print("CPU seconds", process_time() - start)


if __name__ == "__main__":
    main()
