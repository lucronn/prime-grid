"""Check a binary-field Mersenne parity, orbit contraction and probe budgets."""

import resource
from fractions import Fraction
from math import gcd
from time import process_time

import numpy as np
from flint import fmpz, fq_default_ctx
from gmpy2 import jacobi

from grid_inspector_mersenne_budget import candidate_probabilities


def field_table(p):
    """FLINT supplies a Conway generator. Check its full cycle directly."""
    field = fq_default_ctx(2, p, "z")
    z = field.gen()
    m = 2**p - 1
    a = field.one()
    trace = np.empty(m, dtype=np.int8)
    for i in range(m):
        assert i == 0 or not a.is_one()
        trace[i] = int(a.trace())
        a *= z
    assert a.is_one() and trace.sum() == 2 ** (p - 1)
    return field, trace


def quadratic_bits(p, field, trace):
    """Evaluate the half sum via its trace, with no order-class information."""
    m = len(trace)
    x = np.arange(1, m // 2 + 1, dtype=np.int64)
    residues = x * x % m
    support = np.flatnonzero(np.bincount(residues, minlength=m) % 2)
    h = np.full(m, -1, dtype=np.int8)
    checked = 0
    for i in range(m):
        if h[i] >= 0:
            continue
        value = np.bitwise_xor.reduce(trace[i * support % m])
        if p <= 11 or checked < 12:
            a = field.gen() ** i
            direct = field.zero()
            for exponent in residues:
                direct += a ** int(exponent)
            assert direct == int(value)
            checked += 1
        j = i
        for _ in range(p):
            h[j] = value
            j = 2 * j % m
        assert j == i
    assert h[0] == 1 and h.min() == 0
    return h, checked


def orbit_parity(p, trace, order_bit):
    """Group by inversion and Frobenius. Only trace differences contribute."""
    m = len(trace)
    visited = set()
    count = failures = 0
    for i in range(1, m):
        if i in visited or trace[i] == trace[-i]:
            continue
        orbit = {i * (1 << j) % m for j in range(p)}
        orbit.update({m - k for k in orbit})
        assert not visited.intersection(orbit)
        assert all(
            order_bit[k] == order_bit[i] and trace[k] != trace[-k] for k in orbit
        )
        visited.update(orbit)
        count += 1
        failures += int(not order_bit[i])
    if fmpz(p).is_prime():
        assert len(visited) == 2 * p * count
    previous, current = -2, 1
    for _ in range(2, p + 1):
        previous, current = current, -current - 2 * previous
    assert 2 * len(visited) == m - current
    return count, failures


def trace_fit(p, indices, trace, h, orders):
    """Best truth table on a short list of positive and negative power traces."""
    powers = (1, -1, 3)
    word = np.zeros(len(indices), dtype=np.int64)
    for s in powers[: p // 5]:
        word = 2 * word + trace[s * indices % len(h)]
    bins = np.bincount(2 * word + h[indices], minlength=2 ** (1 + p // 5))
    accuracy = int(bins.reshape(-1, 2).max(axis=1).sum()) / len(indices)
    observed = np.unique(word[orders[indices] == len(h)])
    exceptions = word[orders[indices] % 4 == 1]
    mimicked = int(np.isin(exceptions, observed).sum())
    counts = np.bincount(word)
    failures = np.bincount(exceptions, minlength=len(counts))
    best = max(
        Fraction(int(bad), int(size)) for bad, size in zip(failures, counts) if size
    )
    return round(accuracy, 6), mimicked, len(exceptions), best


def subgroup_expansion(m, orders):
    """Check the signed subgroup mask on every reduced point."""
    coefficient_sum = 1
    sign = np.ones_like(orders)
    for q in range(3, m + 1, 4):
        if m % q or not fmpz(q).is_prime():
            continue
        local = np.ones_like(orders)
        power = q
        e = 0
        while m % power == 0:
            e += 1
            local += 2 * (-1) ** e * ((m // power) % orders == 0)
            power *= q
        sign *= local
        coefficient_sum *= 1 + 2 * e
    assert np.array_equal((1 - sign) // 2, orders % 4 == 1)
    return coefficient_sum


def reduced():
    direct = comparisons = shifts = total_orbits = 0
    for p in range(3, 16, 2):
        field, trace = field_table(p)
        m = len(trace)
        k = np.arange(m, dtype=np.int64)
        orders = m // np.gcd(m, k)
        assert subgroup_expansion(m, orders) >= 3
        bit = orders % 4 == 3
        h, checked = quadratic_bits(p, field, trace)
        assert np.array_equal(h ^ h[-k], bit)
        for s in (-1, 3, 5, 7, 9, 11, 13, 15, 17, 19):
            if gcd(s, m) != 1:
                continue
            for d in np.unique(orders):
                indices = k[orders == d]
                assert np.all(
                    (h[indices] ^ h[s * indices % m]) == (jacobi(s, int(d)) < 0)
                )
            shifts += m
        prime = int(fmpz(m).is_prime())
        assert int((h & trace[-k]).sum()) % 2 == prime
        assert int((bit & trace).sum()) % 2 == prime
        orbits, failures = orbit_parity(p, trace, bit)
        assert (orbits - failures) % 2 == prime
        fit = trace_fit(p, k[1:], trace, h, orders)
        if p == 11:
            assert fit[1:] == (88, 88, Fraction(1, 15))
        print(
            "p, prime, orbits, exceptions, fit, mimicked points and best rate",
            p,
            prime,
            orbits,
            failures,
            fit,
        )
        direct += checked
        comparisons += m
        total_orbits += orbits
    print(
        "Field sums, order checks, shifts, active orbits",
        direct,
        comparisons,
        shifts,
        total_orbits,
    )


def repeated_order():
    # The field at p=21 contains order 49, absent in the smaller examples.
    field = fq_default_ctx(2, 21, "z")
    m = 2**21 - 1
    a = field.gen() ** (m // 49)
    assert a**49 == 1 and a**7 != 1
    assert subgroup_expansion(m, 49 // np.gcd(np.arange(49), 49)) == 15
    values = []
    for i in range(49):
        b = a**i
        d = 49 // gcd(i, 49)
        value = sum((b ** (x * x) for x in range(1, d // 2 + 1)), field.zero())
        value += (m // d // 2) % 2
        assert value == 0 or value == 1
        values.append(int(value == 1))
        if d == 49:
            assert value == 0
    for i in range(49):
        assert (values[i] ^ values[-i]) == (49 // gcd(49, i) % 4 == 3)
    print("Repeated-order controls", 49)


def projection_bounds():
    p = 332_192_831
    # Logarithmic slack, with room for floors and all constants in the bounds.
    path_limit = 15 * p // 32 - 32
    sign_slack = p * (Fraction(15, 128) - Fraction(1, 10))
    assert 3**200 < 2**317
    mask_slack = p * (Fraction(1, 32) - Fraction(317, 200 * 76))
    assert mask_slack > 3_450_010
    print("Adaptive sampler depth and bias margin", 7 * p // 16, int(mask_slack))
    assert 8 * (1 + 10**9 / 76) < 2**27 and sign_slack > 5_700_010
    assert (1 - 2.0**-38) ** (-1e9 / 76) < 1.00005
    print("Adaptive order, fixed sign, adaptive sign", path_limit, p // 5, p // 10)
    print("Sign exponent margin", int(sign_slack))
    labels, depths, probability = candidate_probabilities()
    assert len(labels) == 2_329_787 and labels.min() >= p and labels.max() < 10**9
    assert depths.min() >= 76
    chosen = np.argsort(-probability)[:2_032_620]
    d = depths.astype(np.float64)
    risk = np.ldexp(labels / d, -depths)
    selected = risk[chosen]
    print(
        "Uniform nonprimitive bounds, all sum, chosen sum, chosen max",
        risk.sum(),
        selected.sum(),
        selected.max(),
    )
    assert selected.max() < 7.97e-17 and risk.sum() < 1.551e-10
    assert selected.max() * 1.000001 < 7.97e-17 and 7.97e-17 * 6.27e15 < 0.5


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (12, 13))
    start = process_time()
    reduced()
    repeated_order()
    print("Reduced CPU seconds", process_time() - start)
    projection_bounds()
    print("Total CPU seconds", process_time() - start)
