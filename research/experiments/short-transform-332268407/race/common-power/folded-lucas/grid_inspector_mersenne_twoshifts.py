"""Test Frobenius addition when both powers reduce to binary shifts."""

import resource
from hashlib import sha256
from math import lcm, prod
from time import process_time

from flint import fmpz_poly
from gmpy2 import gcd, mpz

from grid_inspector_effort import candidates

X = fmpz_poly([0, 1])
ZERO = fmpz_poly([])
ONE = fmpz_poly([1])
# Exponents of sqrt(2) on the constant, x and y sides.
# The corresponding pair is the order of each complex unit at a zero.
SIGNATURES = {
    (0, 0, 0): (6, 6),
    (1, 0, 0): (8, 8),
    (0, 1, 0): (8, 4),
    (0, 0, 1): (4, 8),
    (2, 0, 0): (1, 1),
    (0, 2, 0): (1, 2),
    (0, 0, 2): (2, 1),
}
LIMITS = (16, 20, 24, 32, 48, 64, 91)


def short_power(x, p, modulus, roots):
    power = 1
    for order in range(1, 17):
        power = power * x % modulus
        if order % p and power in roots:
            a = roots[power]
            quotient, remainder = divmod(modulus, order)
            result = pow(x, remainder, modulus) * 2 ** (a * quotient % p) % modulus
            assert result == pow(x, modulus, modulus)
            return order, a, result
    return None


def examples():
    for p in (5, 7, 11, 13, 17):
        modulus = 2**p - 1
        roots = {2**j: j for j in range(p)}
        found = {}
        for x in range(2, modulus):
            entry = short_power(x, p, modulus, roots)
            if entry:
                found[x] = entry
        pairs = 0
        errors = []
        for x, (d, a, power) in found.items():
            y = modulus + 1 - x
            if y not in found:
                continue
            pairs += 1
            e, b, other = found[y]
            residual = (power + other - 1) % modulus
            if residual:
                errors.append((x, d, e, a, b, residual))
        assert len(errors) == (12 if p == 11 else 0)
        if errors:
            assert errors[0] == (43, 8, 4, 9, 8, 1058)
        print("p, pairs, failures", p, pairs, len(errors))


def lift_limit(n):
    return 3 * n * (3 ** (n + 1)).bit_length()


def exhaustive_lift():
    assert lift_limit(8357) < 332192831 < lift_limit(8358)
    for p in (127, 131):
        modulus = 2**p - 1
        inverse = (p + 1) // 2
        checks = hits = 0
        for left in range(1, 5):
            for right in range(1, 5):
                if lift_limit(left * right) >= p:
                    continue
                expected = set()
                for (w, u, v), (d, e) in SIGNATURES.items():
                    if left % d == right % e == 0:
                        expected.add(
                            (
                                (u - w) * left * inverse % p,
                                (v - w) * right * inverse % p,
                            )
                        )
                first = [X**left - (1 << a) for a in range(p)]
                second = [(1 - X) ** right - (1 << b) for b in range(p)]
                actual = {
                    (a, b)
                    for a, f in enumerate(first)
                    for b, g in enumerate(second)
                    if f.resultant(g) % modulus == 0
                }
                assert expected == actual
                checks += p * p
                hits += len(actual)
        print("p, resultant comparisons, zeros", p, checks, hits)


def multiply(left, right):
    a, b = left
    c, d = right
    return a * c + 2 * b * d, a * d + b * c


def projected(cyclotomic, signature):
    """Clear v in Phi_e((w-uX)/v), then take the norm if needed."""
    coefficients = ((ONE, ZERO), (ZERO, ONE), (2 * ONE, ZERO))
    w, u, v = [coefficients[i] for i in signature]
    base = w[0] - u[0] * X, w[1] - u[1] * X
    a, b = ZERO, ZERO
    power = ONE, ZERO
    for i in range(cyclotomic.degree(), -1, -1):
        a, b = multiply((a, b), base)
        a += cyclotomic[i] * power[0]
        b += cyclotomic[i] * power[1]
        power = multiply(power, v)
    if 1 in signature:
        return a * a - 2 * b * b
    assert not b
    return a


def inventory():
    polynomials = [fmpz_poly.cyclotomic(i) for i in range(1, max(LIMITS) + 1)]
    first = {}
    zeros = set()
    for e, right in enumerate(polynomials, 1):
        for sig, (d0, e0) in SIGNATURES.items():
            if lcm(e, e0) > max(LIMITS):
                continue
            transform = projected(right, sig)
            for d, left in enumerate(polynomials[:e], 1):
                cutoff = max(lcm(d, d0), lcm(e, e0))
                if cutoff > max(LIMITS):
                    continue
                value = abs(int(left.resultant(transform)))
                if not value:
                    assert (d, e) == (d0, e0)
                    zeros.add((d, e, sig))
                    continue
                value //= value & -value
                if value.bit_length() > 76:
                    first[value] = min(first.get(value, cutoff), cutoff)
    assert zeros == {(d, e, s) for s, (d, e) in SIGNATURES.items() if d <= e}
    bounds = []
    for limit in LIMITS:
        values = [v for v, k in first.items() if k <= limit]
        total = sum((v.bit_length() - 1) // 76 for v in values)
        print("Cap, distinct odd values, preliminary bound", limit, len(values), total)
        bounds.append(total)
    assert bounds == [13, 71, 190, 909, 5668, 19739, 84196]
    small = [v for v, k in first.items() if k <= 16]
    assert len(small) == 12
    return mpz(prod(small))


def check_cohort(modulus):
    assert modulus.bit_length() == 1183
    assert sha256(str(modulus).encode()).hexdigest() == (
        "f99962f12b67c26ad6ba7988bb75bdf8778e8f56c385c4ff5327b5d40e93dd0c"
    )
    labels, depths, _ = candidates()
    assert len(labels) == 2329787 and depths.min() >= 76
    assert sha256(labels.astype("<u4").tobytes()).hexdigest() == (
        "0f68d893a65f7b933541a3813b79eddeae8cccf50ed7b0d2b8dac13496b104cc"
    )
    power = total = mpz(1)
    last = 0
    for raw in labels:
        p = int(raw)
        jump = p - last
        if jump > 1024:
            power = pow(mpz(2), p, modulus)
        else:
            power = (power << jump) % modulus
        total = total * (power - 1) % modulus
        last = p
    assert gcd(total, modulus) == 1
    assert sha256(str(total).encode()).hexdigest() == (
        "2f1c27ff0a8abaf400b776aba2ac2d000f6a2b30284714cf48b2f3d97803b288"
    )
    print("All candidate moduli coprime to 12 remaining values through cap 16")


if __name__ == "__main__":
    start = process_time()
    examples()
    exhaustive_lift()
    check_cohort(inventory())
    print(
        "CPU seconds and peak bytes",
        process_time() - start,
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    )
