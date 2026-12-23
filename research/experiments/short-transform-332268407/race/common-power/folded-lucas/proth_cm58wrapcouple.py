"""A characteristic-two anti-diagonal readout of the CRT zero-product kernel."""

from functools import reduce
from itertools import product
from math import gcd, isqrt, prod
from operator import xor
from random import Random
from statistics import median
from time import process_time

from flint import ctx, fmpz, fq_default_ctx, fq_default_poly_ctx

from proth_cm58wrapkernel import M, N, decode_checks, proth, scan
from proth_divisor_cycles import solve


BITS = 24
LIMIT = 12
FIELD = fq_default_ctx(2, BITS, "b")
POLYS = fq_default_poly_ctx(FIELD)


def field(value):
    return FIELD([(value >> j) & 1 for j in range(BITS)])


def integer(value):
    return sum(int(bit) << j for j, bit in enumerate(value.to_list()))


def weight(rank):
    assert 1 <= rank < 1 << BITS
    a = field(rank)
    return sum(integer(a**(2 * j + 1)) << (BITS * j) for j in range(LIMIT))


def decode(word):
    """The caller supplies a promise of at most twelve distinct nonzero ranks."""
    mask = (1 << BITS) - 1
    sums = [None]
    for j in range(1, 2 * LIMIT + 1):
        if j % 2:
            sums.append(field((word >> (BITS * (j // 2))) & mask))
        else:
            sums.append(sums[j // 2].square())
    for r in range(LIMIT, 0, -1):
        coefficients = solve([sums[i + 1:i + r + 2] for i in range(r)])
        if coefficients is not None:
            roots = POLYS(coefficients + [FIELD.one()]).roots()
            assert len(roots) == r
            result = sorted(integer(root) for root, _ in roots)
            assert 0 < result[0] <= result[-1] <= N
            assert reduce(xor, map(weight, result), 0) == word
            return result
    assert word == 0
    return []


def coupled(values, weights):
    """Visit each anti-diagonal entry of the global, unnormalized kernel once."""
    h = prod(values)
    answer = 0
    nonzero = 0
    for x in range(h):
        if x * (1 - x) % h:
            continue
        residues = [x % n for n in values]
        if all(residues):
            nonzero += 1
            for r, n, w in zip(residues, values, weights, strict=True):
                if 2 * r < n:
                    answer ^= w
    return answer, nonzero


def project(n):
    """Parity of local idempotents in the lower positive half."""
    bit = 1
    for r in range(2, (n + 1) // 2):
        bit ^= r * (r - 1) % n == 0
    return bit


def unitary(n):
    bit = 1
    for d in range(3, isqrt(n) + 1, 2):
        if n % d == 0 and gcd(d, n // d) == 1:
            bit ^= 1
    return bit


def contract(values, weights, probe):
    return reduce(xor, (w for n, w in zip(values, weights, strict=True) if probe(n)), 0)


def small_controls():
    for values in ((17, 41, 65), (65, 161, 17), (9, 25, 49), (15, 77, 13), (105, 11, 13)):
        assert all(gcd(n, prod(values) // n) == 1 for n in values)
        omega = [len(fmpz(n).factor()) for n in values]
        hits = [i for i, count in enumerate(omega) if count == 1]
        basis = [1 << i for i in range(len(values))]
        compact = [weight(i + 1) for i in range(len(values))]
        combined = [b + (c << len(values)) for b, c in zip(basis, compact, strict=True)]
        expected = reduce(xor, (combined[i] for i in hits), 0)
        start = process_time()
        direct, entries = coupled(values, combined)
        middle = process_time()
        collapsed = contract(values, combined, project)
        end = process_time()
        assert direct == collapsed == contract(values, combined, unitary) == expected
        assert entries == prod(2**a - 1 for a in omega)
        assert decode(direct >> len(values)) == [i + 1 for i in hits]
        print("Inputs, H, retained entries, bit mask, full and local CPU ms",
              values, prod(values), entries, direct % (1 << len(values)),
              round(1000 * (middle - start), 5), round(1000 * (end - middle), 5))


def sparse_controls():
    rng = Random(21873)
    cases = 0
    for r in range(LIMIT + 1):
        for _ in range(4):
            ranks = rng.sample(range(1, N + 1), r)
            assert decode(reduce(xor, map(weight, ranks), 0)) == sorted(ranks)
            cases += 1
    edge = [1, N] + [N - j for j in range(1, 11)]
    assert decode(reduce(xor, map(weight, edge), 0)) == sorted(edge)
    print("Decoded synthetic sets including endpoints, bit budget", cases + 1, BITS * LIMIT)


def rank_controls():
    """Exhaust all sums of fewer than m binary product tensors for m through four."""
    for m in range(1, 5):
        products = []
        for rows in product((1, 2, 3), repeat=m):
            tensor = 1
            for j, row in enumerate(rows):
                upper = tensor << (1 << j) if row & 2 else 0
                tensor = (tensor if row & 1 else 0) | upper
            products.append(tensor)
        short = {0}
        for _ in range(m - 1):
            short.update({a ^ b for a in short for b in products})
        parity = sum((x.bit_count() % 2) << x for x in range(1 << m))
        full = (1 << (1 << m)) - 1
        assert parity not in short and parity ^ full not in short
        assert any(parity ^ b in short for b in products)
        print("Binary modes, nonzero product tensors, distinct tensors below target rank",
              m, len(products), len(short))


def benchmark():
    values, truth = decode_checks()
    batches = []
    for n in values:
        for group in batches:
            if len(group) < LIMIT and gcd(n, prod(group)) == 1:
                group.append(n)
                break
        else:
            batches.append([n])
    expected = {n for n, flag in zip(values, truth, strict=True) if flag}
    cases = [(group, [weight(i + 1) for i in range(len(group))]) for group in batches]
    for group, weights in cases:
        wanted = [i + 1 for i, n in enumerate(group) if n in expected]
        assert decode(contract(group, weights, unitary)) == wanted
    print("Coprime batch sizes", [len(group) for group in batches])
    for name, probe, repeats in (("Norm", lambda n: scan(n) == 0, 1),
                                 ("Anti-diagonal", project, 1),
                                 ("Unitary", unitary, 50),
                                 ("Proth", proth, 50)):
        timings = []
        for _ in range(3):
            start = process_time()
            for _ in range(repeats):
                observed = [contract(group, weights, probe) for group, weights in cases]
            timings.append((process_time() - start) / repeats)
            for (group, weights), word in zip(cases, observed, strict=True):
                assert word == contract(group, weights, expected.__contains__)
        print(name, "median CPU ms", round(1000 * median(timings), 5))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    assert N < 1 << BITS
    small_controls()
    sparse_controls()
    rank_controls()
    benchmark()
    minimum_bits = N * (M + 28)
    print("Product lower exponent and negative base-2 log probability bound",
          minimum_bits, minimum_bits - N * ((M + 63) // 29))
    print("CPU", process_time() - start)
