"""Exact identities for the first square-root sheet over the GFN radix."""

from collections import Counter
from math import gcd

from gmpy2 import jacobi, mpz, powmod


def primes_to(limit):
    primes = []
    for value in range(2, limit + 1):
        if all(value % p for p in primes if p * p <= value):
            primes.append(value)
    return primes


PRIMES = primes_to(4095)


def primitive_factors(d):
    common = 0
    axes = []
    for q in PRIMES:
        if q * q > d:
            break
        if d % q == 0:
            axes.append(q)
            count = 0
            while d % q == 0:
                d //= q
                count += 1
            common = gcd(common, count)
    if d > 1:
        axes.append(d)
        common = 1
    return axes if common == 1 else []


def full_order_proof(p, axes):
    # Euler at three already certifies the complete two-part.
    for q in axes:
        for witness in range(2, 65):
            y = powmod(witness, (p - 1) // q, p)
            if powmod(y, q, p) != 1:
                return "composite"
            divisor = gcd(y - 1, p)
            if divisor == 1:
                break
            if divisor != p:
                return "composite"
        else:
            return "unresolved"
    return "prime"


def signed(value, p):
    assert value in (1, p - 1)
    return 1 if value == 1 else -1


def trace_indices(b, order):
    terms = range(1, order, 4)
    indices = dict.fromkeys(terms, 0)
    for k in range(1, order.bit_length() + 5):
        low = k & -k
        coeff = b**k // (4 * low) * pow(k // low, -1, 2 * order)
        weighted = 0
        for e in terms:
            i = k * pow(e, -1, order) % order
            weight = e if i < order // 2 else -e
            weighted += weight
            indices[e] -= weight * coeff
        assert weighted * coeff % (2 * order) == 0
    return {e: value % (2 * order) for e, value in indices.items()}


def first_sheet(p, b, order, w, orientation, cross_check):
    z = powmod(w, pow(orientation, -1, order), p)
    assert z * z * b % p == 1
    exponent = (p - 1) // (2 * order)
    signs = []
    for e, index in trace_indices(b, order).items():
        u = powmod(z, e, p)
        sign = jacobi(1 - u, p)
        assert sign and index % 2 == 0
        assert powmod(1 - u * u, exponent, p) * sign % p == powmod(z, index, p)
        inverse = powmod(u, -1, p)
        assert all(jacobi(1 - v, p) == sign for v in (-u, inverse, -inverse))
        if cross_check:
            assert pow(1 - int(u), int(p - 1) // 2, int(p)) == sign % p
        signs.append(sign)
    negative = signs.count(-1)
    parity = (-1) ** negative
    assert signed(powmod(2, exponent // 2, p), p) == parity
    return jacobi(1 - w, p), parity, negative


def panel(length, first):
    order = 2 * length
    h = (pow(3, order // 4, order**2) - 1) // order
    counts = Counter()
    seen, pairs = {}, {}
    checked_classes = set()
    for i in range(first, first + 1024):
        for epsilon in (-1, 1):
            d = 6 * i + epsilon
            axes = primitive_factors(d)
            if not axes:
                continue
            b = 16 * d
            p = mpz(b) ** length + 1
            counts["inputs"] += 1
            if any(p % q == 0 for q in PRIMES if (q - 1) % order == 0):
                continue
            counts["survivors"] += 1
            w = powmod(3, (p - 1) // (2 * order), p)
            e = (h + (order // 2 if epsilon == 1 else 0)) % order
            endpoint = w * w % p == powmod(b, -e, p)
            status = "composite"
            if powmod(w, order, p) == p - 1:
                status = full_order_proof(p, axes)
            counts[status] += 1
            if status != "prime":
                counts["other_endpoint"] += endpoint
                continue
            assert endpoint
            first_check = e not in checked_classes
            literal, parity, negative = first_sheet(p, b, order, w, e, first_check)
            checked_classes.add(e)
            counts["independent_checks"] += first_check * (order // 4)
            counts["signs"] += order // 4
            counts["literal_negative"] += literal == -1
            counts["parity_negative"] += parity == -1
            counts["all_positive"] += negative == 0
            counts["negative_even"] += negative > 0 and parity == 1
            for feature, value in (("literal", literal), ("parity", parity)):
                key = feature, e, b % (8 * order)
                if key in seen and seen[key][1] != value:
                    pairs.setdefault(feature, (e, seen[key], (b, value)))
                seen.setdefault(key, (b, value))
    assert counts["survivors"] == sum(counts[k] for k in ("prime", "composite", "unresolved"))
    print("L", length, dict(counts), "pairs", pairs)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    for offset, length in enumerate((4, 8, 16, 32)):
        panel(length, 1 + 1024 * offset)
