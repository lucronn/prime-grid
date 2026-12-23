"""Test a single implicit gcd for the prime product in the divisor family."""

from fractions import Fraction
from itertools import chain
from math import gcd, lcm, log2, prod
from random import Random
from time import perf_counter

from flint import ctx, fmpz

from proth_divisor_count import M, PRIMES, count, divisors
from proth_wilson_signal import bernoulli

RUN = 23
GUARD = 112


def seed_lengths(m, w):
    upper = m + w.bit_length()
    return (3*upper + GUARD + 1)//2, upper+GUARD


def check_budget():
    w = prod(PRIMES)
    upper = M+w.bit_length()
    pair_bits, coefficient_bits = seed_lengths(M, w)
    assert upper == 332_192_986 and 2*pair_bits >= 3*upper+GUARD
    assert coefficient_bits == upper+GUARD
    # At prize size sum 1/q and the repeated-prime terms are each below 2^-200,
    # even after charging the small constants in the union bound.
    assert upper < 1 << 29 and M > 200 + 27 + 30 + 20
    assert max(32*RUN**2 + 4*RUN, 1) < 1 << 20
    assert pair_bits-upper > 200+27
    tail = Fraction(8*(1 << 27), 6**(2*RUN)) * (1+Fraction(6, 2*RUN-1))
    error = tail + Fraction(1+4*RUN, 1 << GUARD) + Fraction(2, 1 << 200)
    assert error < Fraction(1, 1 << 88)
    assert 28*error < Fraction(1, 1 << 83)
    assert 28*error**2 < Fraction(1, 1 << 172)
    print("uniform seed lengths", pair_bits, pair_bits, coefficient_bits)
    print("one error log2 bound, two draws over 28 calls", log2(error), log2(28*error**2))


def arguments(m, w, rng, *, full=False):
    """No candidate moduli enter either argument of the gcd."""
    N = w << m
    first = (fmpz(3)**(N//2) + 1)//2
    seed_bits, coefficient_bits = seed_lengths(m, w)
    x, y = rng.getrandbits(seed_bits), rng.getrandbits(seed_bits)
    z = rng.getrandbits(coefficient_bits)
    bases = chain(range(x, x+RUN), range(y, y+RUN))
    values = []
    for a in bases:
        value = fmpz(a)**(N+1) if full else pow(fmpz(a), N+1, first)
        values.append(value-a)
    total = fmpz(0)
    for value in reversed(values):
        total = total*z + value
        if not full:
            total %= first
    return first, total, values


def compressed(m, w, rng):
    first, total, values = arguments(m, w, rng)
    output = int(first.gcd(total))
    assert (output > 1) == (total.jacobi(first) == 0)
    # Independent reference with all 46 terms, prior to polynomial compression.
    uncompressed = int(first)
    for value in values:
        uncompressed = gcd(uncompressed, int(value))
    assert output == uncompressed
    return output


def from_jacobi(m, factors, rng):
    """Read one zero/nonzero bit at each branch, without forming candidate products."""
    w = prod(factors)

    def present(subset):
        modulus, value, _ = arguments(m, subset, rng)
        return value.jacobi(modulus) == 0

    if not present(w):
        return None
    for p in factors:
        if present(w//p):
            w //= p
    return w


def small_batches():
    cases = [(4, ()), (4, (7,)), (6, ()), (6, (7,)), (6, (13,)),
             (6, (7, 19)), (6, (13, 19)), (8, (13,)), (8, (7, 13)),
             (10, (7,)), (10, (13,))]
    rng = Random(27124)
    times = []
    calls = full = 0
    seen = set()
    for m, factors in cases:
        w = prod(factors)
        start = perf_counter()
        results = [compressed(m, w, rng) for _ in range(3)]
        times.append((m, w, perf_counter()-start))
        if w << m <= 832:
            state = rng.getstate()
            direct = arguments(m, w, rng, full=True)
            rng.setstate(state)
            reduced = arguments(m, w, rng)
            assert direct[0] == reduced[0] and direct[1] % direct[0] == reduced[1]
            assert direct[1].jacobi(direct[0]) == reduced[1].jacobi(reduced[0])
            results.append(gcd(int(direct[0]), int(direct[1])))
            full += 1
        calls += len(results)
        chosen = from_jacobi(m, factors, rng)
        # Three separate reference computations follow the candidate-blind gcd.
        numbers = [1+(h << m) for h in divisors(factors)]
        hits = [p for p in numbers if fmpz(p).is_prime()]
        truth = prod(hits)
        assert (chosen is None and not hits) or (chosen is not None and 1+(chosen << m) in hits)
        assert all(x == truth for x in results)
        assert all(p in hits or gcd(p, truth) == 1 for p in numbers)
        if w < 1 << m:
            assert all((pow(3, (p-1)//2, p) == p-1) == (p in hits) for p in numbers)

        def ordinary(odd, level, width):
            return int((4*bernoulli(odd << level)).floor()) % (1 << width)

        assert count(m, w, len(factors)+1, ordinary) == len(hits)
        assert all((x > 1) == bool(hits) for x in results)
        assert all((x.bit_length()-1)//m == len(hits) for x in results
                   if w.bit_length()*len(hits) < m)
        seen.add(len(hits))
    print("groups, gcd calls, direct power sums, prime counts", len(cases), calls, full, sorted(seen))
    assert seen == {0, 1, 2, 3}
    print("three gcd calls for largest exponent", max(times, key=lambda t: t[1] << t[0]))


def local_checks():
    counts = []
    for m, w, q in [(4, 1, 193), (6, 13, 4993), (6, 7, 8513), (4, 7, 19489)]:
        N = w << m
        assert fmpz(q).is_prime() and pow(3, N//2, q) == q-1
        t = (q-1)//gcd(N, q-1)
        assert t >= 6 and t % 6 in (0, 1)
        roots = [pow(x, N+1, q) == x for x in range(q)]
        assert sum(roots) == 1+(q-1)//t
        good = roots
        curve = []
        for length in range(1, RUN+1):
            if length > 1:
                shift = length-1
                good = [a and b for a, b in zip(good, roots[shift:]+roots[:shift])]
            hits = sum(good)
            assert hits <= q/t**length + length*q**0.5 + length
            if length <= 5:
                curve.append(hits)
        counts.append((q, t, curve))
    print("extraneous q, index, consecutive-root counts through five", counts)
    for p, N in [(17, 16), (113, 112), (257, 256)]:
        assert N % (p-1) == 0
        assert sum(pow(x, N+1, p*p) == x for x in range(p*p)) == p
    # This deliberate weight choice makes the compressed gcd overcount.
    A = (3**8+1)//2
    assert A == 17*193
    assert gcd(A, 1**17-1) == A and gcd(A, 2**17-2) == 17


def order_blocks():
    """Check the support restriction without factoring the large block values."""
    checks = 0
    for m, factors in [(4, (7,)), (6, (13,)), (6, (7, 13)), (8, (7,))]:
        B = 1 << m
        w = prod(factors)
        A = (3**(B*w//2)+1)//2
        blocks = {}
        for h in sorted(divisors(factors)):
            value = (3**(B*h//2)+1)//2
            previous = prod(block for g, block in blocks.items() if h % g == 0)
            quotient, remainder = divmod(value, previous)
            assert quotient > 1 and not remainder
            blocks[h] = quotient
        assert prod(blocks.values()) == lcm(*blocks.values()) == A
        for exponent in chain(range(1, 104), range(B//2, 2*B*w+1, B//2)):
            for sign in (-1, 1):
                actual = gcd(A, 3**exponent-sign)
                expected = prod(block for h, block in blocks.items()
                                if exponent % (B*h) == (0 if sign == 1 else B*h//2))
                assert actual == expected
                checks += 1
    print("single-base gcd checks", checks)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    ctx.threads = 1
    check_budget()
    local_checks()
    order_blocks()
    small_batches()
