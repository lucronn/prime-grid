"""Exact cyclic projections of the whole quadratic grid, including giant periods."""

from collections import Counter
from functools import reduce
from itertools import product
from math import prod
from operator import xor

from flint import ctx, fmpz, fq_default_ctx

from grid_parallel_pelldiskmidnine import SIZE, Q, T, label, screen
from grid_parallel_pelldiskmidpowers import readings, recover
from grid_parallel_pellproject import word


def support(radius, period=None):
    """Parity of g(u)+h(v), without materializing the big integer exponents."""
    counts = Counter()
    for u in range(-radius, radius):
        for v in range(-4 * radius, 4 * radius):
            g = 16 * u * u + 11 * u
            h = 2 * v * v + v
            value = g + h
            counts[value if period is None else value % period] += 1
    return {e for e, n in counts.items() if n % 2}


def index(t, j):
    answer, rem = divmod(label(t, j) - 129, 64)
    assert not rem
    return answer


def check_short():
    # A literal rectangle and a reduced one give the same cyclic products.
    checked = 0
    for q in (14, 16):
        for bits in range(3, q - 5):
            width = 1 << (q - 6)
            r = 1 << ((q - 6) % bits)
            for lift in range((q - 6) % bits + 1):
                modulus = ((1 << bits) - 1) << lift
                assert (width - r) % modulus == 0
                xs = Counter(
                    (16 * u * u + 11 * u) % modulus for u in range(-width, width)
                )
                ys = Counter(
                    (2 * v * v + v) % modulus for v in range(-4 * width, 4 * width)
                )
                direct = set()
                for x, n in xs.items():
                    if n % 2:
                        direct.symmetric_difference_update(
                            (x + y) % modulus for y, m in ys.items() if m % 2
                        )
                assert direct == support(r, modulus)
                checked += 1
    print("Literal versus folded products", checked)


def small_period():
    bits = 29
    period = (1 << bits) - 1
    primes = (233, 1103, 2089)
    assert prod(primes) == period and all(fmpz(p).is_prime() for p in primes)
    assert (Q // 2 - 4) % bits == 0 and (Q - 6) % bits == 2
    assert pow(2, Q // 2, period) == 16
    values = support(4, period)
    assert len(values) == 164
    tables = []
    weights = []
    for p in primes:
        table = {}
        for j in range(p):
            table.setdefault(index(16, j) % p, []).append(j)
        tables.append(table)
        weights.append((period // p) * pow(period // p, -1, p))
    indices = []
    for value in values:
        choices = [
            table.get(value % p, []) for p, table in zip(primes, tables, strict=True)
        ]
        for residues in product(*choices):
            j = sum(a * b for a, b in zip(residues, weights, strict=True)) % period
            if j < SIZE:
                assert index(16, j) % period == value
                indices.append(j)
    indices.sort()
    assert len(set(indices)) == len(indices) == 54
    assert sum(indices) == 4_080_091_321 and reduce(xor, indices) == 89_314_199
    print(
        "29-bit fold hits, sum, xor", len(indices), sum(indices), reduce(xor, indices)
    )
    field = fq_default_ctx(2, 29, "a")
    sums = readings([SIZE + j for j in indices], field, 11)
    print("Folded readings", list(map(word, sums)))
    try:
        recover(sums, field)
    except ValueError:
        print("No consistent support through 11")
    else:
        raise AssertionError("Expected the 54-hit projection to exceed capacity")
    flags = screen(Q, SIZE, T)
    clean = [j for j in indices if flags[j]]
    assert clean == [
        16522913,
        25900597,
        35512310,
        78462027,
        82823168,
        120672140,
        121624777,
        129823450,
    ]
    print("Trial survivors of folded hits", clean)


def huge_period():
    bits = Q // 2 - 4
    assert bits == 83_048_199 and bits % 4 and bits % 29 == 0
    assert (Q - 6) % bits == 2
    # At t=16 all indices from j=1 onward increase, and all fit below the period.
    assert label(16, SIZE - 1).bit_length() == 69 < bits
    terms = support(4)
    assert max(terms) < index(16, 2)
    hits = [j for j in (0, 1) if index(16, j) in terms]
    assert (
        hits == [1]
        and label(16, 1) == (32 * 2 + 11) ** 2 + 8 * (4 * 4 + 1) ** 2 == 7937
    )
    p = 467893
    assert fmpz(p).is_prime() and p % 8 == 5
    rem = label(pow(2, Q // 2, 10 * p * p), 1) % (p * p)
    assert rem == 367728 * p
    print("Large fold degree, singleton j, exact-once divisor", bits, hits, p)


def zero_band(q, width):
    """Certify the inequalities using exponents alone."""
    ell_bits = (1 + 10 * (width - 1)).bit_length()
    stop = (q // 2 - ell_bits - 4) // 2
    assert stop >= 6 and stop + ell_bits + 4 < q // 2
    assert 2 * stop + ell_bits + 4 <= q // 2
    assert q // 2 >= ell_bits + 4
    count = stop - 5
    return q - stop, q - 6, count * (count + 1) // 2


def zeros():
    assert zero_band(Q, SIZE) == (124_572_322, 166_096_400, 862_124_589_161_160)
    print("Empty band start, end, total with dyadic factors", zero_band(Q, SIZE))
    q = 70
    width = 64
    low, high, total = zero_band(q, width)
    t = 1 << (q // 2)
    primes = [j for j in range(width) if fmpz(label(t, j)).is_prime()]
    assert primes == [8, 23]
    checked = 0
    for bits in range(low, high + 1):
        for d in range(q - bits - 5):
            period = ((1 << bits) - 1) << d
            reduced = support(1 << (q - bits - 6), period)
            assert all(index(t, j) % period not in reduced for j in range(width))
            checked += 1
    assert checked == total
    print("Reduced periods with empty answers, actual prime positions", checked, primes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    check_short()
    huge_period()
    zeros()
    small_period()
