"""Shared radical shifts for Lucas–Lehmer. Full orbits only on small packets."""
from math import gcd, prod
from time import process_time

from flint import arb, ctx, fmpq_poly, fmpz, fmpz_poly

from principal_trace_fold import exponents

ctx.threads = 1
ctx.prec = 160
X = fmpz_poly([0, 1])


def bounds(ps, d):
    k = d.bit_length() - 1
    assert d == 1 << k
    bits = (sum(ps) + d - 1) // d + 1
    precision = 2 * bits + 2 * k + 8
    initial = min(ps) // d - (2 * len(ps) - 1).bit_length()
    assert initial >= 3
    rounds = 0
    while initial << rounds < precision - bits - k:
        rounds += 1
    return bits, precision, initial, rounds


def bands(ps):
    left = 0
    while left < len(ps):
        right = left + 1
        while right < len(ps) and ps[right] <= 2 * ps[left] - 2:
            right += 1
        yield ps[left:right]
        left = right


def archive():
    ps = exponents()
    weight = sum(ps) - len(ps)
    print("Archive count, sum, weight", len(ps), sum(ps), weight)
    print("Bands", [(b[0], b[-1], len(b)) for b in bands(ps)])
    d = 1 << 20
    bits, precision, initial, rounds = bounds(ps, d)
    print("Archival B, precision, initial, rounds, signed bytes",
          bits, precision, initial, rounds, (bits + 1) * d // 8)
    for j in (28, 29):
        lower = (2 + arb(3).sqrt()).log() / arb(2).log() * 2**j
        length = int(lower.floor().unique_fmpz()) + 1
        assert length - 1 < lower and lower + arb(2)**-100 < length
        limit = weight // (2 * length + 8)
        assert limit < 2**14
        print("Step, exact bit length, degree-count limit", j, length, limit)
    assert 8192 * (length + 510_018_945 + 9) <= weight
    for b in (64, 1024, 65536, 1048576):
        height = b + 12
        gap = max(g for g in range(32) if d * (1 + (2**g + 1) * height) <= weight)
        span = (32 * height - 1).bit_length()
        assert 2**(span - 1) < 32 * height <= 2**span
        width = span + gap
        complete, tail = divmod(min(ps) - 3, width)
        missing = complete * gap + max(0, tail - span)
        print("b, span, gap, window, omitted, consecutive-gap window",
              b, span, gap, width, missing, span + 2 * gap - 1)


def power(e, d):
    blocks, index = divmod(e, d)
    return fmpz_poly([0] * index + [1 << blocks])


def factors(ps, d, phi):
    pi = fmpz_poly([1])
    for p in ps:
        assert gcd(p, d) == 1
        pi = pi * (1 - power(p, d)) % phi
    return pi


def rounded(poly, precision):
    half = 1 << (precision - 1)
    return fmpz_poly([(int(c) + half) >> precision for c in poly.coeffs()])


def reciprocal(ps, d, phi, pi, bits, precision, rounds):
    shift = precision * d - sum(ps)
    z = (-1)**len(ps) * power(shift, d)
    for _ in range(rounds):
        z = 2 * z - rounded(pi * z**2 % phi, precision)
    error = (1 << precision) - (pi * z % phi)
    assert sum(abs(int(c)) for c in error.coeffs()) <= 3 * d * (1 << bits)
    return z


def decoder(group, d, phi):
    modulus = prod(2**p - 1 for p in group)
    pi = factors(group, d, phi)
    assert abs(int(phi.resultant(pi))) == modulus
    # Tiny controls only. At scale the coefficient weights are CRT powers.
    u = fmpz_poly([1])
    for p in group:
        for j in range(d.bit_length() - 1):
            u = u * (1 + power(p << j, d)) % phi
    assert pi * u % phi == (-1)**len(group) * modulus
    assert all(gcd(int(u[j]), modulus) == 1 for j in range(d))
    return modulus, u


def batch(ps, d):
    phi = X**d - 2
    pi = factors(ps, d, phi)
    bits, precision, _, rounds = bounds(ps, d)
    z = reciprocal(ps, d, phi, pi, bits, precision, rounds)
    schedule = {}
    for group in bands(ps):
        modulus, u = decoder(group, d, phi)
        schedule[group[0] - 1] = (group, modulus, u)
        schedule[group[-1]] = (group, modulus, u)
    moduli = [2**p - 1 for p in ps]
    roots = [pow(2, pow(d, -1, p), m) for p, m in zip(ps, moduli)]
    assert all(pow(b, d, m) == 2 for b, m in zip(roots, moduli))
    state = fmpz_poly([4])
    direct = [4] * len(ps)
    checks = hits = cancellations = endpoints = 0
    for j in range(1, ps[-1] + 1):
        square = (state**2 - 2) % phi
        q = rounded(square * z % phi, precision)
        state = (square - pi * q) % phi
        assert all(abs(int(c)) < 1 << bits for c in state.coeffs())
        direct = [(v**2 - 2) % m for v, m in zip(direct, moduli)]
        assert all(int(state(b)) % m == v for b, m, v in zip(roots, moduli, direct))
        checks += len(ps)
        if j not in schedule:
            continue
        group, modulus, u = schedule[j]
        value = state - 2
        dot = sum(int(value[i]) * int(u[d - 1 - i]) for i in range(d))
        endpoint = gcd(dot, modulus)
        assert endpoint == prod(gcd(v - 2, m)
                                for v, m, p in zip(direct, moduli, ps) if p in group)
        assert all(gcd(int((value * u % phi)[i]), modulus) == endpoint for i in range(d))
        endpoints += 1
        if j == group[0] - 1:
            early = endpoint
            cancellations += int(early > 1)
        else:
            winners = [2**p - 1 for p in group if fmpz(2**p - 1).is_prime()]
            assert endpoint == early * prod(winners)
            hits += len(winners)
    return checks, hits, cancellations, endpoints


def order_controls():
    count = hits = factors = 0
    for p in range(5, 201, 2):
        m = 2**p - 1
        t = 4
        prime = bool(fmpz(m).is_prime())
        for j in range(p - 3):
            assert t not in (0, 1, m - 1, m - 2) and t**2 % m != 2
            assert t != 2 or not prime
            t = (t**2 - 2) % m
            count += 1
        assert (t**2 % m == 2) == prime
        assert ((t**2 - 2) % m == 0) == prime
        hits += prime
        if p <= 63:
            for q, _ in fmpz(m).factor():
                q = int(q)
                sign = 1 if pow(3, (q - 1) // 2, q) == 1 else -1
                # Power in the basis 1, sqrt(3).
                a, b = 1, 0
                for bit in bin((q - sign) // 2)[2:]:
                    a, b = (a*a + 3*b*b) % q, 2*a*b % q
                    if bit == "1":
                        a, b = (2*a + 3*b) % q, (a + 2*b) % q
                assert b == 0 and a == sign % q
                factors += 1
    print("Early traces, endpoint hits, local signs", count, hits, factors)


def valuation(x):
    x = abs(int(x))
    assert x
    return (x & -x).bit_length() - 1


def local_checks():
    # Verify the normalized local estimate using exact resultant valuations.
    counts = [0, 0, 0]
    x = fmpq_poly([0, 1])
    for d in (4, 8, 16):
        phi = x**d - 2
        for j in range(1, d, 2):
            for a in range(-3, 4):
                for divisor in (1, 2, 3, 8):
                    alpha = (a + x**j) / divisor
                    conjugate = (a - x**j) / divisor
                    first = (alpha**2 - conjugate**2) % phi
                    if not first:
                        counts[0] += 1
                        continue
                    second = first * (alpha**2 + conjugate**2 - 4) % phi
                    r = 2 if second else 1
                    norm = phi.resultant(second if second else first)
                    v = valuation(norm.numerator) - valuation(norm.denominator)
                    raw = min(j, d * valuation(a)) - d * valuation(divisor)
                    assert v - 2 * 2**r * min(0, raw) >= 3 * d
                    counts[r] += 1
        # Force F^2 to agree under the involution although F disagrees.
        root_two = x**(d // 2)
        even = root_two * (1 - x**2)
        odd = 2 * root_two * x
        denominator = (1 + x**2)**2
        assert (even**2 + odd**2 - 2 * denominator) % phi == 0
        assert (even * odd) % phi != 0
        counts[1] += 1
        # A split trace can descend repeatedly. The nonsplit condition matters.
        alpha = x + x**(d - 1) / 2
        for j in range(d.bit_length() - 1):
            alpha = (alpha**2 - 2) % phi
        assert alpha == fmpq_poly([5]) / 2
    print("Anti-invariant, second-step equality, other local cases", *counts)


if __name__ == "__main__":
    start = process_time()
    archive()
    packets = [([15, 17, 19, 23, 29], 2), ([61, 67, 71, 73, 79, 83, 89, 97], 8),
               ([107, 109, 113, 127, 131, 137, 139], 8),
               ([127, 131, 137, 139, 149, 151, 157, 163], 16),
               ([127, 131, 137, 139, 149, 151, 157, 163, 257, 263], 4)]
    results = [batch(ps, d) for ps, d in packets]
    print("Projected states, hits, early cancellations, endpoints",
          *(sum(row) for row in zip(*results)))
    order_controls()
    local_checks()
    print(f"CPU {process_time() - start:.3f} s")
