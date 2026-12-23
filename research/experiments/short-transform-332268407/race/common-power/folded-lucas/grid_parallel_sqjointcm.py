"""An exact test for primes one above an even square from one fixed Euler product."""
from collections import Counter
from itertools import product
from math import isqrt, prod
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly
import numpy as np

from grid_parallel_sqjointcmread import circle_values
from grid_parallel_sqjointlevels import buckets, eligible, valuation


def euler(step, length):
    entries = [0]*length
    bound = isqrt(length)
    for j in range(-bound, bound+1):
        k = step*j*(3*j-1)//2
        if k < length:
            entries[k] = 1-2*(j % 2)
    return fmpz_poly(entries)


def eta(length):
    first = euler(1, length)
    pair = first.mul_low(euler(2, length), length)
    return pair.mul_low(pair, length)


def jacobi(length):
    """Jacobi's sparse triangular and square series, in one integer product."""
    left = [0]*length
    right = [0]*length
    right[0] = 1
    for j in range(isqrt(length-1)+1):
        sign = 1-2*(j % 2)
        if j*(j+1) < length:
            left[j*(j+1)] = sign*(2*j+1)
        if j:
            right[j*j] = 2*sign
    return fmpz_poly(left).mul_low(fmpz_poly(right), length)


def circle_scan(length):
    """Use a shared add for each triangular offset, no integer convolution."""
    j = np.arange(isqrt(length-1)+1, dtype=np.int64)
    squares = j*j
    right = 2-4*(j % 2)
    right[0] = 1
    values = np.zeros(length, dtype=np.int64)
    for i in range(isqrt(length-1)+1):
        k = i*(i+1)
        if k >= length:
            break
        end = np.searchsorted(squares, length-k)
        values[k+squares[:end]] += (1-2*(i % 2))*(2*i+1)*right[:end]
    return values


def one_square(h):
    total = 2*(1-2*(h % 2))
    for i in range(1, h):
        rem = h*h-i*(i+1)
        j = isqrt(rem)
        if j*j == rem:
            total += (2*i+1)*(1-2*((i+j) % 2))*(1 if j == 0 else 2)
    return total


def measure(call, repeats=3):
    times = []
    for _ in range(repeats):
        start = process_time()
        output = call()
        times.append(process_time()-start)
    return output, round(1000*median(times), 4)


def compare(bits):
    length = 1 << bits
    h = list(range(1, isqrt(length-1)+1))
    values, eta_ms = measure(lambda: eta(length))
    via_jacobi, jacobi_ms = measure(lambda: jacobi(length))
    assert values == via_jacobi
    direct, scan_ms = measure(lambda: circle_scan(length))
    assert np.array_equal(values.coeffs(), direct[:len(values)]) and not np.any(direct[len(values):])
    separate, separate_ms = measure(lambda: [one_square(x) for x in h])
    assert separate == [int(values[x*x]) for x in h]
    primes, flint_ms = measure(lambda: [x for x in h if fmpz(4*x*x+1).is_prime()], 9)
    signed = np.flatnonzero(abs(direct) == 2).tolist()
    good = [k for k in signed if direct[k] == 2*(1-2*(k % 2))]
    bad = [k for k in signed if direct[k] != 2*(1-2*(k % 2))]
    assert good == [x*x for x in primes]
    assert bad == [25*x*x+6 for x in primes if x != 1 and 25*x*x+6 < length]
    assert all(abs(direct[x*x]) >= 2 for x in h)
    print("bits, square indices, hits, reversed", bits, len(h), len(good), len(bad))
    print("CPU ms Euler, Jacobi, circle, separate squares, FLINT",
          eta_ms, jacobi_ms, scan_ms, separate_ms, flint_ms)
    print("Composites passing residues", [(m, sum(
        (separate[i-1]-2*(1-2*(i % 2))) % m == 0 for i in h)-len(good))
        for m in (4, 8, 16, 32, 64, 128, 256)])
    return direct


def local_checks():
    """Compute U_j at split primes and check the two exceptional magnitudes."""
    counts = Counter()
    for a in range(1, 160, 2):
        for b in range(2, 160, 2):
            q = a*a+b*b
            if not fmpz(q).is_prime():
                continue
            trace = 2*a*(1-2*((a//2+b//2) % 2))
            previous, current = 0, 1
            for j in range(2, 97):
                previous, current = current, trace*current-q*previous
                assert current and current % 2 == j % 2
                assert (abs(current) == 1) == (q == 5 and j == 3)
                assert (abs(current) == 2) == (a == 1 and j == 2)
                counts["trials"] += 1
                if abs(current) <= 2:
                    counts["unit" if abs(current) == 1 else "two"] += 1
    print("Lucas terms", dict(counts))


def compare_dyadic(direct):
    bound = 4*len(direct)
    signed = circle_values((bound+6)//24)
    hits = odd = 0
    labels = eligible(bound, 5)
    for n in labels:
        a, b = int(direct[n//4]), 4*signed[n//24]
        assert a != 0 and b != 0
        euler_count = 1
        valuation_sum = 0
        for q, e in fmpz(n).factor():
            q = int(q)
            assert q % 4 == 1
            euler_count *= int(e)+1
            if q % 3 == 2 and e % 2:
                x, y = q, int(fmpz(q-1).sqrtmod(q))
                while y*y > q:
                    x, y = y, x % y
                r = isqrt(q-y*y)
                assert y*y+r*r == q
                valuation_sum += valuation(y if y % 2 == 0 else r)
        c = euler_count//2
        assert valuation(abs(a)) == valuation(c)+1
        assert valuation(abs(b)) == valuation(c)+valuation_sum
        odd += c % 2
        prime = a % 4 == 2 and b % 32 == 0
        assert prime == bool(fmpz(n).is_prime())
        hits += prime
    print("Dyadic labels, odd, prime", len(labels), odd, hits)


def partitions(total, minimum=1):
    if total == 0:
        yield ()
    for entry in range(minimum, total+1):
        for rest in partitions(total-entry, entry):
            yield (entry,)+rest


def five_bits(direct):
    passing = set()
    for size in range(1, 7):
        for t in range(0, size+1, 2):
            for exponents in partitions(size-t):
                c = (t+1)*prod(2*f+1 for f in exponents)
                for kinds in product((1, 5), repeat=len(exponents)):
                    h = (t+1)*prod(2*f+1 for f, kind in zip(exponents, kinds, strict=True)
                                   if kind == 1)
                    if (4*h-3*c) % 32 == 1:
                        assert size == 6 and t == 0
                        passing.add(exponents)
    assert passing == {(1,)*6, (1, 1, 2, 2), (1, 2, 3), (1, 5)}
    print("First possible false-pass shapes", sorted(passing))
    for v in range(1, isqrt(len(direct)-1)//4+1):
        n = 1+(8*v)**2
        counts = buckets(n)
        c = sum(counts.values())
        assert (int(direct[n//4])//2 - c + 8*counts[2]) % 32 == 0
        if c % 2:
            h = 1
            for q, e in fmpz(n).factor():
                if q % 8 == 1:
                    h *= int(e)+1
            assert 2*counts[2] == c-h//2


def target():
    # Rosser and Schoenfeld's explicit prime counting estimates.
    b = 192
    count_lower = (arb(2)**b/b - arb("1.25506")*arb(2)**(b-1)/(b-1))/arb(2).log()
    divisors = 332_192_877//(b-1)
    error = 700_750_247*divisors/count_lower
    assert error < arb(2)**-133
    print("Distinct possible large prime divisors, union bound", divisors, error)
    print("Index exponent lower bound, square root exponent lower bound",
          332_192_818-2, (332_192_818-2)//2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 144
    local_checks()
    for size in (14, 16, 18):
        sequence = compare(size)
    compare_dyadic(sequence)
    five_bits(sequence)
    target()
