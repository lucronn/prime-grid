"""Cubic trace certificates for N=1+F^4 and the exceptional index six."""

import resource
from math import gcd, prod
from time import process_time

from flint import ctx, fmpz, fmpz_mod_poly_ctx, fmpz_poly, fq_default_ctx

from grid_inspector_union import ARCHIVE, VARIABLE, P


def auxiliary(h, prime, z):
    """The caller supplies an established prime divisor of h."""
    if h % prime:
        return False
    a = abs(h) // prime
    if a * a + a + 1 >= prime:
        return False
    d = h * h + h + 1
    z %= d
    return z != 1 and gcd(z, d) == 1 and pow(z, prime + 1, d) == z


def dickson_pair(k, poly):
    """C_k and C_(k+1) modulo the supplied monic cubic."""
    x = poly.context().gen()
    a, b = x, x * x - 2
    for bit in bin(k)[3:]:
        middle = (a * b) % poly - x
        if bit == "1":
            a, b = middle, (b * b) % poly - 2
        else:
            a, b = (a * a) % poly - 2, middle
    return a, b


def cubic(h, a, b):
    """Verify the trace equations. D=h*h+h+1 must be certified separately."""
    if not h or h % 8:
        return False
    n = h**4 + 1
    ring = fmpz_mod_poly_ctx(n)
    u = ring.gen()
    c = a * a - 2 * b - 4
    f = u**3 - a * u * u + b * u - c
    if gcd(int(f(2)), n) != 1:
        return False
    v, w = dickson_pair(abs(h), f)
    if h < 0:
        w = (u * v) % f - w
    return (
        u + v + w == ring(a)
        and (u * v + v * w + w * u) % f == ring(b)
        and (u * v * w) % f == ring(c)
        and v.compose_mod(v, f) == w
        and v.compose_mod(w, f) == u
    )


def produce(h):
    """Small controls use known primes to produce the cubic coefficients."""
    n = h**4 + 1
    d = h * h + h + 1
    assert fmpz(n).is_prime() and fmpz(d).is_prime()
    field = fq_default_ctx(n, 6, "x")
    for j in range(1, 32):
        z = (field.gen() + j) ** ((n**6 - 1) // d)
        if not z.is_one():
            break
    else:
        raise AssertionError("no generator in the control seeds")
    assert (z**d).is_one()
    u = z + z.inverse()
    v, w = u.frobenius(1), u.frobenius(2)
    return int(u + v + w), int(u * v + v * w + w * u)


def checks():
    samples = []
    for t in range(8, 5001, 8):
        if fmpz(t**4 + 1).is_prime():
            for h in (t, -t):
                if fmpz(h * h + h + 1).is_prime():
                    samples.append(h)
    for h in samples:
        a, b = produce(h)
        assert cubic(h, a, b)
        assert not cubic(h, a + 1, b)
    print("Small controls and damaged witnesses", len(samples))
    for p, scale in [(17, -24), (31, 8112), (31, -2496)]:
        prime = 2**p - 1
        assert fmpz(prime).is_prime()
        h = prime * scale
        d = h * h + h + 1
        z = pow(2, (d - 1) // prime, d)
        assert auxiliary(h, prime, z) and not auxiliary(h, prime, 1)
        a, b = produce(h)
        assert cubic(h, a, b)
        print("Two-stage certificate p, scale, z, a, b", p, scale, z, a, b)
    # The trace of a primitive seventh root fools the bare cubic equations.
    assert not fmpz(32**4 + 1).is_prime() and not fmpz(32**2 + 32 + 1).is_prime()
    assert cubic(32, -1, -2)


def identities():
    x = fmpz_poly([0, 1])
    for d in range(2, 49):
        for k in (1, 2, 3):
            composed = fmpz_poly.cyclotomic(d)(1 + x ** (2**k))
            unit, parts = composed.factor()
            assert unit == 1
            if d == 6:
                expected = [fmpz_poly.cyclotomic(3 * 2**j) for j in range(k + 1)]
                assert len(parts) == k + 1 and all((f, 1) in parts for f in expected)
            else:
                assert parts == [(composed, 1)]
    print("Cyclotomic identities", 47 * 3)


def full_bounds():
    # Bound F/P by the sum of lengths of every other factor.
    width = 3 + sum(ARCHIVE) - P + sum(v.bit_length() for v in VARIABLE)
    assert 2 * width + 2 < P
    fixed_bits = sum(ARCHIVE) + 3
    # All archived factors are within 2^-2281 of their leading powers in relative value.
    assert min(ARCHIVE) == 2281
    correction = 2**2281
    endpoint_steps = []
    for value in (1, prod(VARIABLE)):
        n = value.bit_length() - 1
        steps = fixed_bits + n
        if value == 1:
            assert correction > 2 * len(ARCHIVE)
            steps -= 1
        else:
            assert value * (correction - len(ARCHIVE)) > 2**n * correction
        endpoint_steps.append(steps)
    assert endpoint_steps == [83_048_204, 83_109_229]
    print("A bits at most, ladder endpoints", width, *endpoint_steps)


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (7, 8))
    ctx.threads = 1
    started = process_time()
    full_bounds()
    identities()
    checks()
    print("CPU seconds", process_time() - started)
