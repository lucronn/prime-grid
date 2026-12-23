"""Explicit character-sum bounds for the wide adaptive sign comparison."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import factorial, gcd, isqrt, prod

from character import jacobi
from conic_orbit_bounds import orbit_rows
from overlap_check import factor
from probe import HI, LO, M, check_constants
from structure import primes_through


SIEVE = 2**26
TF_FLOOR = Q(62, 1000)  # cf_sieve.py verifies 0.06203297 < V_TF26
MILLION = 10**6


def inverse_two(bits):
    return Q(1, 1 << bits)


def exp_below(x):
    return sum(x**j/factorial(j) for j in range(24))


def density(log_w, floor):
    # Beyond TF26 use p_i >= 2^26+2i-1 and log(1+1/(p-1)) <= 1/(p-1).
    extra = Q(log_w, 26)
    assert floor**2*(1+2*extra/SIEVE) < (TF_FLOOR*(1-Q(1, SIEVE)))**2
    return Q(279, 100)+extra/SIEVE


def final_cap(floor, level, relative, rank, name):
    # relative is the certified raw discrepancy exponent before conditioning.
    assert relative >= 10
    harmonic = (1+level*HI)**3
    error = harmonic*inverse_two(relative-2)
    cap = 2/(floor*level*LO)+error
    print(name, "rank, level, relative bits, sieve error, cap, 15 attempts",
          rank, level, relative, float(error), float(cap), float(15*cap))
    return cap


def direct():
    assert exp_below(Q(279, 100)) > 1/TF_FLOOR
    trial = Q(279, 100)
    assert trial**64/factorial(64) < inverse_two(200)
    for bits, level, floor in ((M, 40*MILLION, Q(562, 10000)),
                               ((19*M+9)//10, 3*MILLION, Q(518, 10000))):
        density(bits, floor)
        # <=2^1664 squarefree truncation divisors, with one Pólya bound each.
        assert 2*(1+bits*HI) < 2**30
        slack = M-2-2*level-(bits+1)//2-1664-30-MILLION
        assert slack > MILLION
        assert inverse_two(199)/floor < inverse_two(194)
        cap = final_cap(floor, level, 194, MILLION, f"PV {bits}")
        assert cap < (Q(13, 10**7) if bits == M else Q(186, 10**7))


def local_check(depth, prime_bits, numerator, denominator):
    """Prove 2^d/sqrt(p) + 3^d/(2p) <= p^(-a/b) at p>=2^prime_bits."""
    # Divide by the proposed right side. Each term then decreases in p.
    # The classical product of multipliers of the hypercube has degree 2^d.
    x = Q(2**depth, 2**(prime_bits//2))
    if prime_bits % 2:
        x *= Q(708, 1000)
        assert 2*708**2 > 1000**2
    y = Q(3**depth, 2**(prime_bits+1))
    assert (x+y)**denominator * 2**(prime_bits*numerator) < 1


def peel_bound(depth, period_min, period_max, local_power, shifts, length, saving):
    """Leave one period, replacing each final shift by its CRT-uniform law."""
    # Error terms R/H, d*R/T and the complete average <= R^(-local_power).
    single = min(length-period_max, shifts-period_max-depth.bit_length(),
                 int(period_min*local_power))
    # Summing three terms loses at most two bits before reversing Cauchy.
    assert 6**5 < 2**13 and 5*(single-2) >= (5*saving+13)*2**depth


def large_prime(depth, period, p_bits, shifts, length, saving):
    # R/H, 2^d/sqrt(p), 3^d*(1/p+1/T) each bounded without constructing R.
    exponent = (saving+3)*2**depth+2
    assert shifts >= exponent and length-period >= exponent
    assert p_bits//2-depth >= exponent
    assert min(p_bits, shifts)-(3**depth).bit_length()-1 >= exponent


def pack(total, cap, largest, groups):
    # Every completed group except the last has more than cap-largest bits.
    assert total <= groups*(cap-largest)


def grouped(length, step, shifts, bits, level, rank, floor, saving, relative):
    assert M-2-2*level-64_000 > length
    assert length >= step+shifts
    assert length-150*MILLION-30 > saving  # direct Pólya range
    mass = density(bits, floor)
    assert mass < Q(389, 100)
    assert mass**64/factorial(64) < inverse_two(165)
    # Equation for a nonprincipal Walsh term, plus principal truncation and rounding.
    series = sum(mass**j/factorial(j) for j in range(65))
    assert series < 50
    assert bits < 2**31 and length > 2000
    tail = 3*mass**64/factorial(64)+inverse_two(950)
    error = series*(inverse_two(saving)+inverse_two(900))+tail
    assert error*2**rank/floor < inverse_two(relative)
    return final_cap(floor, level, relative, rank, "factorized")


def factorized():
    # Each row after row zero has two positive linear coordinates.
    for count, shift, group_size, bound in ((8, M//2, 1, 83_048_230),
                                             (24, M//4, 3, 125*MILLION)):
        rows = list(orbit_rows(count))[1:]
        sizes = [shift+(a+b).bit_length() for a, b in rows for a, b in ((a, b), (3*b, a))]
        assert max(sum(sizes[i:i+group_size]) for i in range(0, len(sizes), group_size)) <= bound
        print("window, shift, combined bits", count, shift, sum(sizes))

    length, shifts, step = 160*MILLION, 28*MILLION, 130*MILLION
    bits = 14*83_048_230
    assert bits <= 7*M+400 and 83_048_230 < step
    large_prime(13, 83_048_230, 16*MILLION, shifts, length, 276)
    assert 2*SIEVE+26+8*MILLION < 300*MILLION
    pack(bits-8*MILLION, step, 16*MILLION, 11)
    local_check(11, 26, 1, 14)
    peel_bound(11, 8*MILLION, 24*MILLION, Q(1, 14), shifts, length, 276)
    cap = grouped(length, step, shifts, bits, 3*MILLION, 8, Q(3, 100), 276, 150)
    assert 15*cap < Q(1, 1000)

    length, shifts, step = 165_032_401, 19*MILLION, 146*MILLION
    bits = 1911*MILLION
    assert 46*(M//4+24) < bits
    large_prime(15, 125*MILLION, 8*MILLION, shifts, length, 107)
    pack(bits-8*MILLION, step, 8*MILLION, 14)
    local_check(14, 1000, 12, 25)
    peel_bound(14, 8*MILLION, 16*MILLION, Q(12, 25), shifts, length, 107)
    for depth, threshold, maximum, power in (
            (12, 26, 1750*MILLION, 30), (13, 29, bits, 20)):
        # All remaining factors above 2^1000 together fit at the start of one group.
        minimum = 300*MILLION if threshold == 26 else 1750*MILLION
        assert minimum-8*MILLION-2*2**threshold-threshold > 18*MILLION
        pack(maximum-18*MILLION, step, 1000, depth)
        local_check(depth, threshold, 1, power)
        peel_bound(depth, 18*MILLION, 18*MILLION+1000, Q(1, power), shifts, length, 107)
    cap = grouped(length, step, shifts, bits, 500_000, 23, Q(34, 1000), 107, 73)
    assert 15*cap < Q(4, 1000)


def spectrum(counts):
    values = [counts[i] for i in range(256)]
    for j in range(8):
        for i in range(256):
            if i & (1 << j) == 0:
                other = i+(1 << j)
                values[i], values[other] = values[i]+values[other], values[i]-values[other]
    return values


def walsh_controls():
    totals = Counter()
    for m in (6, 8, 10, 12):
        t = 1 << (m//2)
        signs = [(a*t+b)*(3*b*t+a) for a, b in orbit_rows(8)]
        for arguments in (signs, [1, -3, 5, 7, 15, 21, 35, 12]):
            odd = [abs(x)//(x & -x) for x in arguments]
            orientation = [int((x < 0) ^ (u % 4 == 3)) for x, u in zip(arguments, odd)]
            primes = primes_through(isqrt(max(odd)))
            supports = [factor(u, primes) for u in odd]
            w = prod({p for row in supports for p, _ in row})
            chars = [prod(p for p, e in row if e % 2) for row in supports]
            for period in (False, True) if w < 256 else (False,):
                size = w if period else 2**(m-2)
                values = [((2**(m-1)+1+2*j) << m)-1 for j in range(size)]
                valid = [n for n in values if gcd(n, w) == 1]
                hist = Counter(sum((jacobi(a, n) < 0) << i for i, a in enumerate(arguments))
                               for n in valid)
                actual = spectrum(hist)
                for mask in range(256):
                    d, sign = 1, 1
                    for i, conductor in enumerate(chars):
                        if (mask >> i) & 1:
                            d = d*conductor//gcd(d, conductor)**2
                            sign *= (-1)**orientation[i]
                    expected = sign*sum(jacobi(n, d) for n in valid)
                    assert actual[mask] == expected
                    if period:
                        assert expected == (sign*len(valid) if d == 1 else 0)
                    totals["principal" if d == 1 else "nonprincipal"] += 1
                totals["zero-free"] += len(valid)
    print("Walsh cross-check", dict(totals))


def correlations(full_period=False):
    counts = Counter()
    for f, groups in ((5*7, [5]), (5*7*11, [5, 7]), (3*5*7*11, [15, 7])):
        cases = ((250, f//prod(groups)),) if full_period else ((151, 3), (250, 7))
        for length, trials in cases:
            for start in range(8):
                def average(depth):
                    residual = f//prod(groups[:depth])
                    total = 0
                    for choices in product(range(1, trials+1), repeat=depth):
                        shifts = [0]
                        for q, h in zip(groups, choices):
                            shifts += [x+q*h for x in shifts]
                        terms = [prod(jacobi(start+2*(j+s), residual) for s in shifts)
                                 for j in range(length-max(shifts))]
                        total += abs(sum(terms))
                        if depth == len(groups):
                            complete = sum(prod(jacobi(start+2*(j+s), residual) for s in shifts)
                                           for j in range(residual))
                            assert abs(sum(terms))*residual <= length*abs(complete)+residual**2
                            if len({s % residual for s in shifts}) == len(shifts):
                                assert complete**2 <= (len(shifts)-1)**2*residual
                                counts["distinct"] += 1
                            else:
                                counts["collision"] += 1
                    return Q(total, length*trials**depth)

                prev = average(0)
                for depth in range(1, len(groups)+1):
                    assert length >= trials*groups[depth-1]
                    current = average(depth)
                    assert prev**2 <= Q(2, trials)+4*current
                    prev = current
                    counts["Cauchy"] += 1
    print("literal correlations", dict(counts))


if __name__ == "__main__":
    check_constants()
    direct()
    factorized()
    walsh_controls()
    correlations()

