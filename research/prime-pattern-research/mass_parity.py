"""Product divisors modulo sign, their binary group algebra and the Jacobi series."""

from collections import Counter

from conic_divisor import sufficient, valuation
from dyadic import N_BITS
from dyadic_mass import all_divisors
from inert_cube import POPULATION, inert_pool
from primitive import divisors
from signed_root import factors


def unsigned(d, modulus):
    return (d if d % 4 == 1 else -d) % modulus


def sign_classes(ds, bits):
    odd = set()
    for d in ds:
        odd.symmetric_difference_update([unsigned(d, 1 << bits)])
    return odd


def log_table(t):
    modulus = 1 << t
    table = {pow(5, j, modulus): j for j in range(modulus//4)}
    assert len(table) == modulus//4
    return table


def multiplicity(odd, logs):
    # (1+Y)^j has a coefficient at each submask of j in characteristic two.
    translated = 0
    for residue in odd:
        j = logs[residue]
        index = j
        while index:
            translated ^= 1 << index
            index = (index-1) & j
        translated ^= 1
    return valuation(translated) if translated else len(logs)


def predicted(parts):
    result = 0
    for p, e in parts:
        a = max(valuation(p+1), valuation(p-1))
        result += ((1 << valuation(e+1))-1) << (a-2)
    return result


def grid():
    counts = Counter()
    tables = {t: log_table(t) for t in range(3, 12)}
    first = None
    for value in range(1, 2048, 2):
        ds = divisors(value)
        parts = factors(value)
        expected = predicted(parts)
        for t, logs in tables.items():
            odd = sign_classes(ds, t)
            assert multiplicity(odd, logs) == min(len(logs), expected)
            counts["checks"] += 1
            counts["zero"] += not odd
            if not odd and all(unsigned(p, 1 << t) != 1 for p, _ in parts):
                counts["collective zero"] += 1
                if first is None:
                    first = value, parts, t, expected
    print("all odd inputs", dict(counts), "first collective zero", first)


def blocks():
    values = list(inert_pool())
    hits = {v for v in values if factors(v) == [(v, 1)]}
    nonhit = [v for v in values if v not in hits]
    order = sum(predicted(factors(v)) for v in nonhit)
    assert order == 6 < 2**5 and all((v+1) % 128 == 0 for v in hits)
    counts = Counter()
    for mask in range(1 << len(values)):
        selected = [v for i, v in enumerate(values) if mask >> i & 1]
        ds = all_divisors(selected)
        present = bool(hits.intersection(selected))
        assert (not sign_classes(ds, 7)) == present
        counts["subsets"] += 1
        counts["present"] += present
        counts["insufficient at t=4"] += (not sign_classes(ds, 4)) != present
    print("product parity", dict(counts), "all-composite order", order)


def rotate(word, offset, size):
    offset %= size
    return ((word << offset) | (word >> (size-offset))) & ((1 << size)-1)


def jacobi(limit, t):
    # Coefficients in F2[Z]/(Z^size−1). Z*d/dZ keeps the odd monomials.
    size = 1 << t
    mask = sum(1 << i for i in range(1, size, 2))
    series = [1]+[0]*limit
    for j in range(1, limit+1):
        for power in (0, 1, -1):
            for n in range(limit, j-1, -1):
                series[n] ^= rotate(series[n-j], power, size)
    ratio = [0]
    for n in range(1, limit+1):
        value = series[n] & mask
        for j in range(1, n):
            word = series[j]
            while word:
                value ^= rotate(ratio[n-j], valuation(word), size)
                word &= word-1
        ratio.append(value)
        expected = 0
        for d in divisors(n):
            expected ^= (1 << (d % size)) ^ (1 << (-d % size))
        assert value == expected
        if n % 2:
            assert bool(value) == bool(sign_classes(divisors(n), t))
    print("Jacobi logarithmic derivative", limit, "modulus", size)


def target():
    threshold = 83_065_262
    length = N_BITS+28
    assert sufficient(length, 28, threshold)
    assert POPULATION*length < (threshold-2)*2**25
    bits = threshold+24
    assert bits < N_BITS
    assert 2**22 < POPULATION <= 2**23
    print("target residue bits, log2 class count, root and split queries", bits, bits-2, 24)


if __name__ == "__main__":
    grid()
    blocks()
    jacobi(64, 5)
    target()

