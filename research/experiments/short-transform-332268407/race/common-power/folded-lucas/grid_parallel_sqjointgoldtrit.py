"""Read the paired-grid coefficient mod 5 and a companion mod 3 by binary forms."""
from math import gcd, isqrt, lcm
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_parallel_sqjointgoldcube import screened_indices
from grid_parallel_sqjointgoldeta import coefficient, valuation
from grid_parallel_sqjointgoldhold import OFFSET, POWER


def window(a):
    power = 3**a
    offset = power.bit_length()-7
    length = 1 << (offset-3)
    first = 1+4*power*((3 << offset)+1)
    last = first+8*power*(length-1)
    assert 4*last < power**2
    return power, length, first, last


def companion(factors):
    """Sum χ_{−3}(d) d² over the divisors."""
    total = 1
    for p, e in factors:
        ratio = (1 if p % 3 == 1 else -1)*p*p
        total *= (ratio**(e+1)-1)//(ratio-1)
    return total


def centered_root(value, a, power):
    assert value % 3 == 1
    root = 1
    for _ in range((a-1).bit_length()):
        root = (root-(root*root-value)*pow(2*root, -1, power)) % power
    assert (root*root-value) % power == 0
    return min(root, power-root)


def binary_counts(a):
    """All eligible y in one pass for each form, with a single lifted x per y."""
    power, length, first, last = window(a)
    forms = ((2, 5, 1, 2), (1, 15, 2, 4), (1, 3, 2, 4))
    counts = np.zeros((len(forms), length), dtype=np.int64)
    primitive = np.zeros_like(counts)
    visits = [0]*len(forms)
    for row, (lead, weight, start, step) in enumerate(forms):
        for y in range(start, isqrt(last//weight)+1, step):
            if lead == 2 and y % 3 == 0:
                continue
            visits[row] += 1
            x = centered_root((1-weight*y*y)//lead, a, power)
            m = lead*x*x+weight*y*y
            i, remainder = divmod(m-first, 8*power)
            if remainder or i < 0 or i >= length or m % 5 == 0:
                continue
            if row < 2:
                assert (m % 5 in (2, 3)) == (row == 0)
            counts[row, i] += 1
            primitive[row, i] += gcd(x, y) == 1
    return counts, primitive, visits


def controls():
    cases = primes = eta_only = both = unique = 0
    trit = intersect = 0
    print("Exponent, positions, lifts mod 5, lifts mod 3, eligible, prime, mod 5, unique, CPU ms")
    for a in range(7, 14):
        power, length, first, last = window(a)
        start = process_time()
        counts, primitive, visits = binary_counts(a)
        elapsed = 1000*(process_time()-start)
        results = np.zeros(4, dtype=int)
        for i in range(length):
            m = first+8*power*i
            if m % 5 == 0:
                continue
            factors = [(int(p), e) for p, e in fmpz(m).factor()]
            original, second, third = map(int, counts[:, i])
            assert (coefficient(factors)-2*original) % 5 == 0
            assert (companion(factors)-2*second) % 5 == 0
            assert (companion(factors)-2*third) % 3 == 0
            full = original+second
            prime = bool(fmpz(m).is_prime())
            assert (primitive[:2, i].sum() % 2 == 1) == (primitive[2, i] % 2 == 1) == prime
            assert not prime or full == 1
            trit += third % 3 == 1
            intersect += third % 3 == 1 and full % 5 == 1
            eta_only += (original-int(m % 5 in (2, 3))) % 5 == 0
            results += [1, prime, full % 5 == 1, full == 1]
        cases += results[0]
        primes += results[1]
        both += results[2]
        unique += results[3]
        print(a, length, sum(visits[:2]), visits[2], *results, round(elapsed, 2))
    print("Eligible, primes, original mod 5, both mod 5, unique", cases, primes, eta_only, both, unique)
    print("Companion mod 3 and intersection", trit, intersect)


def first_prime(start, step, skip_three=False):
    for k in range(10000):
        if skip_three and (k+1) % 3 == 0:
            continue
        candidate = fmpz(start+k*step)
        if candidate.is_probable_prime() and candidate.is_prime():
            return int(candidate)
    raise AssertionError("No prime in the control range")


def obstruction():
    """Construct actual scaled labels invisible to all discriminants through 40."""
    trits, a = 50, 200
    small = lcm(*range(1, 41))
    stride = 2*small//3**valuation(small, 3)*3**(trits+1)
    q = first_prime(stride-1, stride, skip_three=True)
    assert q > 2**22 and (q+1) % small == 0
    for d in range(1, 41):
        if (-d) % 4 in (0, 1):
            assert pow(-d, (q-1)//2, q) == q-1
    power, length, first, last = window(a)
    lower = first//(q*q)
    print("Common inert prime", q)
    for residue in (21, 37):
        root = pow(q, -2, power)
        root += (residue-root)*pow(power, -1, 40) % 40 * power
        start = lower+(root-lower) % (40*power)
        p = first_prime(start, 40*power)
        m = p*q*q
        index, rem = divmod(m-first, 8*power)
        assert rem == 0 and 0 <= index < length and first <= m <= last
        assert p != q and p > 2**22
        assert m % 40 == residue and m % power == 1
        factors = [(p, 1), (q, 2)]
        eta = coefficient(factors)
        assert eta % 2 and valuation(eta, 3) == trits
        assert (eta+companion(factors)) % 5 == 2
        assert (eta-(m*m-1)//24) % small == 0
        print("m mod 40, digits, p, index", residue, len(str(m)), p, index)


def assignments():
    indices = screened_indices()
    labels = (1+4*pow(3, POWER, 5)*(3*pow(2, OFFSET, 5)+1+2*indices)) % 5
    counts = np.bincount(labels, minlength=5)
    assert counts[0] == 0 and sum(counts) == 463436
    print("Fixed counts by m mod 5", *counts)
    ratio = 4/(3*arb(5).sqrt())+1/arb(15).sqrt()
    print("Leading lift ratios to the Gaussian sweep", ratio, 1/arb(3).sqrt())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec, ctx.threads = 128, 1
    start = process_time()
    controls()
    obstruction()
    assignments()
    print("CPU seconds", round(process_time()-start, 3))
