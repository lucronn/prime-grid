"""Terminal Jacobi translations, common exponent lifts and fixed-scale collisions."""
from math import comb, isqrt, lcm, prod
from statistics import median
from time import process_time

from flint import ctx, fmpz, fmpz_poly
import numpy as np

from grid_strip_holdout import small_primes
from proth_eta import EXPONENT
from proth_eta_window import indices


SIZE = 1024
BLOCK = 8192
PRIMES = list(small_primes(BLOCK))[1:]


def cyclotomic(n):
    """Evaluate the terminal raw product by explicit square divisors."""
    return prod(int(fmpz_poly.cyclotomic(n//(d*d))(1))
                for d in range(1, isqrt(n)+1) if n % (d*d) == 0)


def terminal():
    checked = 0
    for n in range(17, 8192, 24):
        a = b = 1
        count = 0
        for d in range(1, n+1):
            if n % d:
                continue
            count += 1
            if sum(e for _, e in fmpz(d).factor()) % 2:
                b *= n//d
            else:
                a *= n//d
        sign = cyclotomic(n)
        assert sign*b == a and sign % 3 == 1+(count//2 % 2)
        checked += 1
    group = [1+(k << 8) for k in range(1, 64, 3)]
    value, ms = timed(lambda: prod(cyclotomic(n) for n in group) % 3)
    unit, unit_ms = timed(lambda: prod(fmpz_poly.cyclotomic(n)(1) for n in group) % 3)
    primes, proth_ms = timed(proth_bits, group)
    raw = sum(sum(n % d == 0 for d in range(1, isqrt(n)+1)) for n in group) % 2
    assert value == 1+raw and unit == 1+primes.bit_count() % 2
    assert primes.bit_count() == sum(int(fmpz(n).is_prime()) for n in group)
    print("Cyclotomic controls, batch, raw bit, primes, raw/unit/Proth ms",
          checked, len(group), raw, primes.bit_count(), ms, unit_ms, proth_ms)


def descent():
    """Direct search for small Pell solutions, then descend each to (1,1)."""
    solutions = steps = 0
    for n in range(5, 257):
        for y in range(2, 4097):
            if (y*y-1) % n:
                continue
            x = isqrt(y*y-(y*y-1)//n)
            if n*x*x-(n-1)*y*y != 1:
                continue
            solutions += 1
            assert y % 2 == 1
            while y > 1:
                a = (2*n-1)*x-2*(n-1)*y
                b = (2*n-1)*y-2*n*x
                assert a > 0 and 0 < b < y and (y-b) % 2 == 0
                assert n*a*a-(n-1)*b*b == 1
                x, y = a, b
                steps += 1
            assert x == y == 1
    print("Pell solutions and descent steps", solutions, steps)


def geometric(x, n, h):
    if x == 0:
        return 1
    if x == 1:
        return n % h
    # Keep the exact division by x-1 valid for composite h.
    return (int(pow(fmpz(x), fmpz(n), fmpz(h*(x-1))))-1)//(x-1) % h


def lifted():
    """Small exact lift, with only the needed periods included in the step."""
    # A positive control at the first label of the actual support.
    control = 1+(7 << 120)
    assert pow(3, (control-1)//2, control) == control-1 and fmpz(control).is_prime()
    step = lcm(17*16, 65*4*12, 120)
    assert step == 53_040
    shifts = rings = binomials = 0
    for k in (1, 4):
        n = 1+(k << 4)
        larger = 1+(k << (4+step))
        quotient, rest = divmod(larger, n)
        assert rest == 0 and quotient % n == 1
        assert not fmpz(quotient).is_square()
        for t in range(-16, 17):
            a = fmpz(1+((k+3*t) << 4))
            b = fmpz(1+((k+3*t) << (4+step)))
            assert a.jacobi(n) == b.jacobi(larger)
            shifts += 1
        for h in range(2, 17):
            assert (larger-n) % h == 0
            for x in range(h):
                assert geometric(x, n, h) == geometric(x, larger, h)
                rings += 1
        for j in range(5):
            difference = comb(larger, j)-comb(n, j)
            for h in range(2, 5):
                assert difference % h == 0
                binomials += 1
        for j in range(5):
            for t in range(1, 5):
                a = comb(1+((k+3*t) << 4), j)
                b = comb(1+((k+3*t) << (4+step)), j)
                assert fmpz(a).jacobi(n) == fmpz(b).jacobi(larger)
                shifts += 1
    print("Actual shifted signs, geometric evaluations, binomial residues",
          shifts, rings, binomials)


def controls(m, start):
    """Consecutive reduced inputs with complete factor and Proth checks."""
    numbers = []
    truth = 0
    for u in range(start, start+BLOCK):
        n = 1+((3*u+1) << m)
        factors = fmpz(n).factor()
        if min(p for p, _ in factors) <= BLOCK:
            continue
        prime = int(fmpz(n).is_prime())
        raw = prod(e+1 for _, e in factors)//2 % 2
        assert raw == prime == (pow(3, (n-1)//2, n) == n-1)
        truth |= prime << len(numbers)
        numbers.append(n)
        if len(numbers) == SIZE:
            return numbers, truth
    raise AssertionError("Too few controls")


def signatures(numbers):
    """One packed row per odd prime q. Entries indicate (q/n) = -1."""
    values = np.array(numbers, np.int64)
    assert np.all(values % 24 == 17)
    for q in PRIMES:
        residues = np.arange(1, (q+1)//2)
        negative = np.ones(q, bool)
        negative[residues**2 % q] = False
        packed = np.packbits(negative[values % q], bitorder="little")
        yield int.from_bytes(packed, "little")


def eliminate(pivots, v, tag):
    while v:
        i = v.bit_length()-1
        if i not in pivots:
            break
        row, key = pivots[i]
        v ^= row
        tag ^= key
    return v, tag


def cutoff(rows, target):
    """First prime spanning target and a dual collision before that insertion."""
    pivots = {}
    residual, fit = target, 0
    for pos, row in enumerate(rows):
        v, tag = eliminate(pivots, row, 1 << pos)
        if not v:
            continue
        old = residual
        pivot = v.bit_length()-1
        pivots[pivot] = v, tag
        residual, fit = eliminate(pivots, residual, fit)
        if residual:
            continue
        del pivots[pivot]
        witness = 1 << (old.bit_length()-1)
        for i in sorted(pivots):
            if (witness & pivots[i][0]).bit_count() % 2:
                witness |= 1 << i
        assert all((witness & r).bit_count() % 2 == 0 for r in rows[:pos])
        assert (witness & target).bit_count() % 2 == 1
        assert witness.bit_count() % 2 == 0
        return PRIMES[pos], fit, witness
    raise AssertionError("Increase the available prime range")


def jacobi_bits(numerator, numbers):
    return sum((numerator.jacobi(n) < 0) << i for i, n in enumerate(numbers))


def proth_bits(numbers):
    return sum((pow(fmpz(3), (n-1)//2, n) == n-1) << i for i, n in enumerate(numbers))


def timed(func, *args):
    durations = []
    for _ in range(7):
        start = process_time()
        result = func(*args)
        durations.append(process_time()-start)
    return result, round(1000*median(durations), 3)


def fixed(m):
    train, truth = controls(m, 0)
    unseen, answers = controls(m, BLOCK)
    start = process_time()
    rows = list(signatures(train))
    last, fit, witness = cutoff(rows, truth)
    numerator = fmpz(prod(PRIMES[i] for i in indices(fit)))
    setup = round(1000*(process_time()-start), 3)
    assert jacobi_bits(numerator, train) == truth
    # Independently compare the complete Jacobi signatures of the two halves.
    selected = list(indices(witness))
    size = len(selected)//2
    left = prod(train[i] for i in selected[:size])
    right = prod(train[i] for i in selected[size:])
    for q in PRIMES:
        same = fmpz(q).jacobi(left) == fmpz(q).jacobi(right)
        if q == last:
            assert not same
            break
        assert same
    predicted, jacobi_ms = timed(jacobi_bits, numerator, unseen)
    verified, proth_ms = timed(proth_bits, unseen)
    assert verified == answers
    print("m, first successful q, collision size per side, primes in fitted product, bits",
          m, last, size, fit.bit_count(), numerator.bit_length())
    print("Held-out predicted ones, true ones, joint ones, correct",
          predicted.bit_count(), answers.bit_count(), (predicted & answers).bit_count(),
          SIZE-(predicted ^ answers).bit_count())
    print("Fit, held-out Jacobi, held-out Proth (ms)", setup, jacobi_ms, proth_ms)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    assert 25*13_000_000+7_000_000+24 < EXPONENT-1
    terminal()
    descent()
    lifted()
    for m in (32, 40, 48):
        fixed(m)
    print("CPU seconds", round(process_time()-start, 4))
