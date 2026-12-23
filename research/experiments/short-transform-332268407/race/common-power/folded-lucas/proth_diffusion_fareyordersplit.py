"""Restricted divisors, periodic squaring and a real ratio of two local counts."""

from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, prod
from random import Random
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_fareyintervalproduct import (
    FIRST, M, MOD, NORMAL, SIZE, decode, odd, run_interval,
)


def multiplier(index):
    return 29*(FIRST+6*index)**2


def divisor_checks():
    assert M == 31*10_715_897 and all(M % j for j in range(2, 31))
    assert (1 << 28) < multiplier(0) < multiplier(SIZE-1) < (1 << 63) < 29**31
    assert SIZE*(M+63) < (1 << 55)
    assert 3**14_386 > 1 << 22_800
    omega = 14_385+7
    assert omega+1 < 1 << 14
    upper = 22_800+14+65*omega+isqrt(M*omega*22_800)+1
    assert upper < M
    print("Odd-part budgets 63 and 640, upper exponents",
          [65+isqrt(M*b) for b in (63, 640)])
    print("Composite log2 upper bound at 22800-bit periodic budget", upper)

    # Actual divisors in the first 64 labels, with no large integer expansion.
    checks = 0
    for d in range(3, 4096, 2):
        b = odd(d-1)
        a = ((d-1)//b).bit_length()-1
        t, r = divmod(M, a)
        sign = (-1)**t
        scale = pow(2, M, d)
        for j in range(64):
            k = multiplier(j)
            if (1+k*scale) % d:
                continue
            assert (pow(b, t, d)+sign*(k << r)) % d == 0
            assert ((pow(b, t+1, d) << (a-r))-sign*k) % d == 0
            nlow = (1+k*pow(2, M, d << 80)) % (d << 80)
            assert nlow//d == pow(d, -1, 1 << 80)
            checks += 1
    print("Actual small-divisor congruences and complementary inverses", checks)


def local_counts(factors, depth, bits):
    """CRT count from a certified decomposition into prime powers."""
    roots = 1 << (depth-1)
    menu = 1 << bits
    numerator = denominator = 1
    for p, e in factors:
        if (p-1) % (2*roots) == 0:
            numerator *= 1+roots*(menu+p**e)
            denominator *= 1+roots*menu
    return numerator, denominator


def enumerate_counts(n, depth, bits):
    """Independent enumeration on the original ring, without its factorization."""
    masks = [e for e in range(n) if e*e % n == e]
    colors = {z: sum(w*z % n == w for w in masks)**bits for z in masks}
    free = {e: sum(e*y % n == y for y in range(n)) for e in masks}
    numerator = denominator = 0
    for x in range(n):
        support = -pow(x, 1 << (depth-1), n) % n
        if x*support % n != x:
            continue
        assert support in masks
        denominator += colors[support]
        numerator += sum(free[e]*colors[(support-e) % n]
                         for e in masks if e*support % n == e)
    return numerator, denominator


def ring_controls():
    moduli = list(range(3, 150, 2))+[169, 225, 289, 325, 425, 845, 1105, 2405]
    active = 0
    for n in moduli:
        factors = [(int(p), e) for p, e in fmpz(n).factor()]
        units = {x for x in range(n) if gcd(x, n) == 1}
        while True:
            image = {x*x % n for x in units}
            if image == units:
                break
            units = image
        assert len(units) == prod(p**(e-1)*odd(p-1) for p, e in factors)
        for depth in range(1, 7):
            bits = depth+2
            actual = enumerate_counts(n, depth, bits)
            assert actual == local_counts(factors, depth, bits)
            active += actual[0] > actual[1]
    print("Periodic images, exact count pairs, active pairs", len(moduli), 6*len(moduli), active)


def unpack(z, radix_bits, width):
    """Recover up to two multipliers or flag three or more."""
    base = 1 << radix_bits
    if z == 1:
        return []
    if z >= 1 << (2*(radix_bits+width)):
        return None
    code, remainder = divmod(z-1, base)
    assert remainder == 0
    product, total = divmod(code, base)
    if product:
        gap = isqrt(total*total-4*product)
        values = [(total-gap)//2, (total+gap)//2]
        assert prod(values) == product and sum(values) == total
    else:
        values = [total]
    labels = [(isqrt(k//29)-FIRST)//6 for k in values]
    assert all(0 <= i < SIZE for i in labels)
    assert list(map(multiplier, labels)) == values
    return labels


def compare(z, indices, exponent, residue):
    small = exponent != M
    labels = unpack(z, 32, 30) if small else unpack(z, 66, 63)
    if len(indices) > 2:
        assert labels is None
        return
    assert labels == indices
    projected = prod(1+pow(2, exponent, MOD)*multiplier(i) for i in labels) % MOD
    assert projected == residue and decode(projected) == labels


def reduced_controls():
    assert multiplier(255) < 1 << 30
    totals = Counter()
    for m, depth, subset in ((127, 96, [8, 9, 11]), (311, 188, [206, 207, 217])):
        assert 2*depth > m+30 and depth <= m
        values = [1+(multiplier(i) << m) for i in range(256)]
        # Full decomposition on a mixed subset with two primes at each m.
        factors = Counter()
        for i in subset:
            for p, e in fmpz(values[i]).factor(trial_limit=3000):
                assert p.is_prime()
                factors[int(p)] += e
        assert prod(p**e for p, e in factors.items()) == prod(values[i] for i in subset)
        exact = Fraction(*local_counts(factors.items(), depth, m-32))
        direct = [i for i in subset if pow(3, (values[i]-1)//2, values[i]) == values[i]-1]
        assert len(direct) == 2
        compare(round(exact), direct, m, prod(values[i] for i in direct) % MOD)
        print("Factored control", m, subset, "recovered", direct)

        # At these depths proper divisors are excluded by size alone.
        # Use an ordinary primality decision to supply the local terms.
        known = [bool(fmpz(n).is_prime()) for n in values]
        for start in range(0, 256, 16):
            for length in ([12, 16] if start == 0 else [16]):
                inputs, residue, indices = run_interval(start, length, m, NORMAL)
                profile = [(values[i], 1) for i in range(start, start+length) if known[i]]
                exact = Fraction(*local_counts(profile, depth, m-32))
                z = round(exact)
                if len(indices) <= 2:
                    assert abs(exact-z) < Fraction(1, 1 << 20)
                compare(z, indices, m, residue)
                if length == 12:
                    print("Aliased A, exponent, rounded ratio, labels, G", inputs, m, z, indices, residue)
                else:
                    totals[len(indices)] += 1
    print("Intervals by hit count", sorted(totals.items()))


def target_controls():
    # For <=2 genuine labels, accumulated relative log error < 2^-327.
    assert 55+66+63-512 == -328 and 26+66-M < -328
    assert 2*(66+63)-326 == -68 and 3*(66+28) > 2*(66+63)
    rng = Random(33127)
    unit = pow(2, M, MOD)
    for j in range(4096):
        labels = [0, SIZE-1] if j == 2 else sorted(rng.sample(range(SIZE), j % 4))
        ideal = prod(1+(multiplier(i) << 66) for i in labels)
        residue = prod(1+unit*multiplier(i) for i in labels) % MOD
        for sign in (-1, 1):
            z = round(ideal+sign*Fraction(1, 4)+Fraction(1, 1 << 68))
            compare(z, labels, M, residue)
    print("Planted sets at target spacing, two perturbations each", 4096)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    divisor_checks()
    ring_controls()
    reduced_controls()
    target_controls()
    print("CPU seconds", round(process_time()-start, 4))
