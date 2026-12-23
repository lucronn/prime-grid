"""Sparse Lucas selector, progression lengths and the algebraic seed signal."""

import resource
from collections import Counter
from math import log, log2, prod

from flint import ctx, fmpz
from gmpy2 import isqrt, mpz


def batch_check():
    labels = [p for p in range(61, 114, 2) if fmpz(p).is_prime()]
    moduli = [(1 << p) - 1 for p in labels]
    target = sum(1 << i for i, n in enumerate(moduli) if fmpz(n).is_prime())
    modulus = prod(moduli)
    trace = 4
    values = []
    selected = {p - 2 for p in labels}
    for j in range(labels[-1] - 1):
        if j in selected:
            values.append(trace)
        trace = (trace * trace - 2) % modulus
    assert len(values) == len(labels)
    residues = [1]
    for mask in range(1 << len(labels)):
        if mask:
            bit = mask & -mask
            residues.append(
                residues[mask - bit] * values[bit.bit_length() - 1] % modulus
            )
        result = sum(1 << i for i, n in enumerate(moduli) if residues[mask] % n == 0)
        assert result == mask & target
    print(
        "Labels, masks, comparisons",
        len(labels),
        len(residues),
        len(labels) * len(residues),
    )
    print(
        "Independent prime labels", [p for i, p in enumerate(labels) if target >> i & 1]
    )
    return labels


def support(labels):
    exponents = [0]
    for p in labels:
        weight = 1 << (p - 2)
        exponents = [e + sign * weight for sign in (-1, 1) for e in exponents]
    assert len(set(exponents)) == 1 << len(labels)
    return sorted(exponents)


def moment_check(labels):
    exponents = support(labels)
    differences = Counter(a - b for a in exponents for b in exponents)
    assert sum(n * n for n in differences.values()) == 6 ** len(labels)
    assert differences.pop(0) == 2 ** len(labels)
    assert max(differences.values()) == 2 ** (len(labels) - 1)
    print(
        "Support, fourth moment, maximum nonzero shift overlap",
        len(exponents),
        6 ** len(labels),
        max(differences.values()),
    )


def check_seed():
    labels = [5, 7, 11, 13]
    exponents = support(labels)
    offsets = {a - b for a in exponents for b in exponents if a >= b}
    steps = sorted({d + j for d in offsets for j in range(-2, 3) if d + j > 0})
    # B_k is the sqrt(3) coefficient of (2+sqrt(3))^k.
    limit = max(steps) + max(exponents) + 1
    coeff = [mpz(0), mpz(1)]
    for _ in range(2, limit + 1):
        coeff.append(4 * coeff[-1] - coeff[-2])

    def signed(k):
        return coeff[k] if k >= 0 else -coeff[-k]

    trace = mpz(4)
    value = mpz(1)
    for j in range(labels[-1] - 1):
        if j + 2 in labels:
            value *= trace
        trace = trace * trace - 2
    assert value == sum(coeff[e + 1] - coeff[e - 1] for e in exponents if e > 0)
    checks = 0
    for d in steps:
        count = 0
        for e in exponents:
            if e - d in exponents:
                continue
            b = value * (signed(-e - 1) - signed(d - e - 1))
            # floor(100 * |b| * sqrt(3)) mod 100 determines the distance band.
            cents = isqrt(30000 * b * b) % 100
            assert 19 <= cents <= 80
            count += 1
        assert count * 2 >= len(exponents)
        checks += count
    print("Seed bits, steps, distance checks", value.bit_length(), len(steps), checks)


def packet_limits():
    count = 639877
    first = 332237683
    upper = 449999947
    mixed = count * log2(2 / (3**0.5)) - log2(1 + upper * log(2))
    years = count * first * (first - 2 - 40) / (8 * 320_000_000_000 * 365 * 86400)
    print(
        "Mixed log2 lower bound, common log2 lower bound, dense years",
        mixed,
        count - 3,
        years,
    )


def main():
    resource.setrlimit(resource.RLIMIT_CPU, (5, 6))
    ctx.threads = 1
    labels = batch_check()
    moment_check(labels[:9])
    check_seed()
    packet_limits()


if __name__ == "__main__":
    main()
