"""Check a three-reading multiplicative projection of the shifted Proth family."""

from collections import Counter
from itertools import combinations
from math import gcd, isqrt, prod
from subprocess import run
from tempfile import TemporaryDirectory
from time import perf_counter, process_time

from flint import ctx, fmpz, fq_default_ctx, fq_default_poly_ctx

from grid_parallel_pellgap import LABEL_PRIME, SURVIVORS, T
from grid_parallel_pellmatch import LIVE, masks
from grid_scalar_double import compile_native
from grid_strip_holdout import small_primes


def word(value):
    return sum(int(bit) << i for i, bit in enumerate(value.to_list()))


def field_for(degree):
    field = fq_default_ctx(2, degree, "a")
    alpha = field.gen()
    order = (1 << degree) - 1
    p = 2 * order + 1
    assert fmpz(p).is_prime() and pow(7, order, p) == p - 1
    assert alpha**order == 1
    for q, _ in fmpz(order).factor():
        assert alpha ** (order // int(q)) != 1
        assert pow(7, 2 * order // int(q), p) != 1
    return field


def encode(tags, field):
    return tuple(sum((x**j for x in tags), field.zero()) for j in (1, 3, 5))


def decode(readings, field):
    """Recover up to three distinct nonzero field tags. Reject inconsistent readings."""
    first, third, fifth = readings
    mixed = third + first**3
    if mixed == 0:
        tags = [first] if first != 0 else []
    else:
        pair = (fifth + first**2 * third) / mixed
        triple = mixed + pair * first
        polynomial = fq_default_poly_ctx(field)([triple, pair, first, 1])
        roots = polynomial.roots()
        if len(roots) != 3:
            raise ValueError("Expected three distinct roots, including any zero padding")
        tags = [x for x, _ in roots if x != 0]
    if encode(tags, field) != readings:
        raise ValueError("Inconsistent readings")
    return tags


def small_table(field):
    p = 127
    value, tag = 1, field.one()
    table = {}
    for _ in range(p // 2):
        table[value] = table[p - value] = tag
        value = 7 * value % p
        tag *= field.gen()
    assert len(table) == p - 1 and len(set(table.values())) == p // 2
    assert all(table[i] * table[j] == table[i * j % p] for i in table for j in table)
    return table


def projected(m, k, wheel, table, field):
    """Visit the inverse pairs on a reduced grid. The sum uses no per-position counter."""
    q = 1 << m
    cap = 24 * q  # 6 T Q with T=4
    inv3 = pow(3, -1, 127)
    result = [field.zero() for _ in range(3)]
    terms = 0
    for a in range(1, isqrt(cap) + 1, 2):
        if gcd(a, wheel) != 1:
            continue
        start = k * pow(a, -1, q) % q
        for b in range(start, cap // a + 1, q):
            if b < a or a * b % 3 != 2 or gcd(b, wheel) != 1:
                continue
            x, y = (a, b) if a % 3 == 1 else (b, a)
            length = x.bit_length() - 1 + ((y // 3).bit_length() - 1)
            if length > m + 1 or not fmpz(x).moebius_mu():
                continue
            assert x * y < 12 * q
            left, right = table[x % 127], table[y * inv3 % 127]
            for i, j in enumerate((1, 3, 5)):
                result[i] += left**j * right**j
            terms += 1
    return tuple(result), terms


def repeated_square(wheel, table, field):
    """Exercise a survivor that would give a false prime signal with unweighted parity."""
    m = 29
    q = 1 << m
    k = 1 + (807 << 17)
    labels = [k + (2 + 3 * t) * q for t in range(4)]
    assert all(gcd(k + h * q, wheel) > 1 for h in range(14, 24, 3))
    assert [gcd(n, wheel) for n in labels] == [1, 5, 11, 79]
    assert labels[0] == 149**2 * 53_129 and fmpz(149).is_prime() and fmpz(53_129).is_prime()
    assert not any(fmpz(n).is_prime() for n in labels)
    result, count = projected(m, k, wheel, table, field)
    assert count == 2 and decode(result, field) == []
    print("Repeated-square survivor rejected", labels[0])


def reduced():
    field = field_for(6)
    table = small_table(field)
    tags = [field.gen() ** i for i in range(63)]
    checked = 0
    for n in range(4):
        for subset in combinations(tags, n):
            assert set(decode(encode(subset, field), field)) == set(subset)
            checked += 1
    print("Checked supports of size zero through three", checked)
    wheel = prod(small_primes(127))
    histogram = Counter()
    distinct_labels = set()
    distinct_primes = set()
    endpoints = 0
    mismatches = 0
    terms = 0
    times = [0.0, 0.0]
    for m in range(13, 26, 2):
        q = 1 << m
        e = (m + 5) // 2
        for z in range(0, 1 << (m - e), 3):
            k = 1 + (z << e)
            if any(gcd(k + h * q, wheel) == 1 for h in range(14, 24, 3)):
                continue
            labels = [k + (2 + 3 * t) * q for t in range(4)]
            residues = [n * pow(3, -1, 127) % 127 for n in labels]
            if 0 in residues or len({table[r] for r in residues}) < 4:
                continue
            row = {table[r]: t for t, r in enumerate(residues)}
            start = process_time()
            answer, count = projected(m, k, wheel, table, field)
            positions = sorted(row[x] for x in decode(answer, field))
            middle = process_time()
            direct = [t for t, n in enumerate(labels) if fmpz(n).is_prime()]
            times[0] += middle - start
            times[1] += process_time() - middle
            assert positions == direct
            assert positions == [
                t for t, n in enumerate(labels) if pow(3, (n - 1) // 2, n) == n - 1
            ]
            distinct_labels.update(labels)
            distinct_primes.update(labels[t] for t in direct)
            survivors = [tag for tag, t in row.items() if gcd(labels[t], wheel) == 1]
            endpoints += len(survivors)
            mismatches += encode(survivors, field) != answer
            terms += count
            histogram[len(positions)] += 1
    assert histogram == {0: 39, 1: 37, 2: 17, 3: 1} and terms == 240
    assert (len(distinct_labels), len(distinct_primes)) == (369, 72)
    assert (endpoints, mismatches) == (155, 62)
    print(
        "Grids by prime count, contributing terms, projected vs direct CPU seconds",
        dict(histogram),
        terms,
        times,
    )
    print("Distinct inputs and primes", len(distinct_labels), len(distinct_primes))
    print("Endpoints, proper terms, grids changed", endpoints, terms - endpoints, mismatches)
    repeated_square(wheel, table, field)


def planted(field, selected):
    # Use the forward weight definition to choose three test positions on the actual mask.
    indices = {}
    for i in range(5000):
        r = pow(7, i, LABEL_PRIME)
        t = min(r, LABEL_PRIME - r) - 1
        if t < T and selected[t // 8] & (1 << (t % 8)):
            indices[t] = field.gen() ** i
            if len(indices) == 3:
                break
    assert sorted(indices) == [1_525_085, 2_862_161, 28_685_845]
    values = encode(indices.values(), field)
    roots = decode(values, field)
    assert set(roots) == set(indices.values())
    return sorted(indices), [str(word(x)) for x in roots]


def full_width():
    field = field_for(30)
    assert sum(int(bit) << i for i, bit in enumerate(field.modulus().coeffs())) == 1073948847
    assert pow(7, (LABEL_PRIME // 2) // 31, LABEL_PRIME) == LABEL_PRIME - (1 << 20)
    assert 20 * 14 % 31 == 1
    selected, removed = masks()
    positions, roots = planted(field, selected)
    payload = selected + removed
    with TemporaryDirectory() as folder:
        exe = compile_native(folder, "grid_parallel_pellproject")
        for args in (roots, ["--direct"]):
            start = perf_counter()
            raw = run(["rtk", "proxy", exe, *args], input=payload, capture_output=True, check=True)
            seconds = perf_counter() - start
            lines = raw.stdout.decode().splitlines()
            found = sorted(int(line.split()[1]) for line in lines[:-2])
            assert found == (positions if args == roots else [])
            readings = [tuple(map(int, line.split())) for line in lines[-2:]]
            assert readings == [
                (LIVE, 1068009034, 664909619, 616757861),
                (SURVIVORS - LIVE, 369448669, 7682306, 43583230),
            ]
            print("Planted positions found, sums by mask, seconds", found, readings, seconds)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this replay")
    ctx.threads = 1
    reduced()
    full_width()
