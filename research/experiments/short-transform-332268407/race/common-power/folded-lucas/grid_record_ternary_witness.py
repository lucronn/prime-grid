"""Assign one cubic Lucas witness to every index of the ternary strip."""

from functools import cache
from math import isqrt, prod
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_record_ternary_center import COUNT, E, FIRST, LAST, R, sieve_data
from grid_shift_proof import root

NORMS = (37, 67, 103, 127, 139, 97, 229, 397, 541, 409, 487, 211, 433, 757)


def noncube(n, p):
    return pow(n % p, (p-1)//3, p) not in (0, 1)


def select(n):
    for p in NORMS:
        if noncube(n, p):
            return p
    raise ValueError("No witness in the strip cover")


@cache
def primary(p):
    """Return a,b for a+bω primary and the numerator of its ratio trace."""
    for b in range(3, isqrt(4*p//3)+1, 3):
        t = isqrt(4*p-3*b*b)
        if t*t+3*b*b == 4*p:
            if t % 3 != 1:
                t = -t
            a = (t+b)//2
            assert a % 3 == 2 and a*a-a*b+b*b == p
            return a, b, t*t-2*p
    raise ValueError("Expected a split prime")


def cover():
    """Check the entire interval by periodic residue tables for the saved center."""
    x, modulus = sieve_data()
    misses = {}
    for p in NORMS:
        assert modulus % p == 0 and p % 3 == 1 and fmpz(p).is_prime()
        primary(p)
        scale = pow(2, E, p)
        offset = x % p
        step = 2*pow(3, R, p)
        cubes = {pow(a, 3, p) for a in range(p)}
        residues = [(scale-(offset+step*j)**2) % p for j in range(p)]
        misses[p] = np.array([a in cubes for a in residues])
        assert np.array_equal(misses[p], [not noncube(a, p) for a in residues])

    period = prod(NORMS[:3])
    mask = np.ones(period, bool)
    tail = (FIRST+np.arange(COUNT % period)) % period
    counts = []
    for p in NORMS[:3]:
        mask &= np.tile(misses[p], period//p)
        counts.append(int(COUNT//period*mask.sum()+mask[tail].sum()))
    blocks = np.arange(FIRST//period, LAST//period+1, dtype=np.int32)
    residues = np.flatnonzero(mask).astype(np.int32)
    indices = (period*blocks[:, None]+residues).ravel()
    indices = indices[(indices >= FIRST) & (indices <= LAST)]
    assert len(indices) == counts[-1]
    for p in NORMS[3:]:
        indices = indices[misses[p][indices % p]]
        counts.append(len(indices))
    assert counts[-1] == 0
    print("Remaining after each auxiliary prime", counts)


def rotations(n, p):
    """Integer numerators and small denominators for the four possible shifts."""
    num = primary(p)[2]
    delta = num*num-4*p*p
    records = {}
    previous, current = 2, num
    prev_u, u = 0, 1
    for d in range(1, 5):
        divisor = 2*p**(d+1)
        matrix = (p*current, p*p*u, delta*u)
        assert max(map(abs, matrix)) < 1 << 53 and divisor < 1 << 49
        records[d] = (*matrix, divisor, pow(-n % divisor, -1, divisor))
        previous, current = current, num*current-p*p*previous
        prev_u, u = u, num*u-p*p*prev_u
    return records


def shift(a, b, n, rotation):
    diagonal, upper, lower, divisor, inverse = rotation

    def divide(v):
        # Add a multiple of n so the division is exact over the integers.
        c = (v % divisor)*inverse % divisor
        return ((v+c*n)//divisor) % n

    return divide(diagonal*a+upper*b), divide(lower*a+diagonal*b)


def witness(n, r, p):
    """Trace at (n-1)/6 using two full squares and two products per base-five step."""
    q = 3**r
    assert r >= 2 and n % 2 and n % q == 1 and 1 < n and 4*n < q**3
    assert p in NORMS and noncube(n, p)
    digits = fmpz((n-1)//(2*q)).str(5)
    steps = rotations(n, p)
    a, b = shift(2, 0, n, steps[int(digits[0])])
    for digit in digits[1:]:
        square = a*a % n
        fourth = square*square % n
        a = a*(fourth-5*square+5) % n
        b = b*(fourth-3*square+1) % n
        if digit != "0":
            a, b = shift(a, b, n, steps[int(digit)])
    for _ in range(r-1):
        a = a*(a*a % n-3) % n
    return a


def expected(n, p):
    negative = (pow(n % p, (p-1)//2, p) == p-1) ^ (p % 4 == 3 and n % 4 == 3)
    return 1 if negative else n-1


def pair(n, q):
    quotient = (n-1)//q
    total = quotient % q
    sign = 1
    if total % 2:
        total = q-total
        sign = -1
    product = (quotient-sign*total)//q
    if product <= 0 or total > product//2+2:
        return None
    delta = total*total-4*product
    if delta < 0:
        return None
    root = isqrt(delta)
    if root*root != delta:
        return None
    factor = q*((total-root)//2)+sign
    assert 1 < factor < n and n % factor == 0
    return factor


def decide(n, r):
    """Precondition: odd n > 1 in the covered family at precision r."""
    q = 3**r
    if r < 2 or n % 2 == 0 or n % q != 1 or n <= 1 or 4*n >= q**3:
        raise ValueError("Outside the Lucas certificate range")
    p = select(n)
    return pair(n, q) is None and witness(n, r, p) == expected(n, p)


def binary(n, p, r=1):
    num = primary(p)[2]
    trace = num*pow(p, -1, n) % n
    a, b = trace, (num*num-2*p*p)*pow(p*p, -1, n) % n
    for bit in bin((n-1)//(2*3**r))[3:]:
        mixed = (a*b-trace) % n
        if bit == "0":
            a, b = (a*a-2) % n, mixed
        else:
            a, b = mixed, (b*b-2) % n
    for _ in range(r-1):
        a = a*(a*a % n-3) % n
    return a


def character(n, p):
    """Independent cubic symbol in a prime field, using n = 3 mod 4."""
    a, b, _ = primary(p)
    omega = (pow(-3, (n+1)//4, n)-1)*pow(2, -1, n) % n
    assert (omega*omega+omega+1) % n == 0
    ratio = (a+b*omega)*pow(a+b*omega**2, -1, n) % n
    w = -a*pow(b, -1, p) % p
    symbol = pow(n, (p-1)//3, p)
    exponent = 1 if symbol == w else 2
    assert pow(w, exponent, p) == symbol
    assert pow(ratio, (n-1)//3, n) == pow(omega, exponent, n)


def scaled_labels():
    for e in range(11, 54, 2):
        power = 1 << e
        upper = isqrt(power)
        for r in range(2, 18):
            q = 3**r
            if q**3 <= 4*power or q > 2*upper:
                continue
            start = root(e, q)
            if start % 2 == 0:
                start += q
            for j in range(-((upper+start)//(2*q)), (upper-start)//(2*q)+1):
                yield power-(start+2*q*j)**2, r


def controls():
    counts = tests = primes = symbols = retries = 0
    distinct = set()
    for n, r in scaled_labels():
        assert n % 24 == 7
        prime = bool(fmpz(n).is_prime())
        assert decide(n, r) == prime
        counts += 1
        distinct.add(n)
        primes += prime
        retries += prime and pow(2, (n-1)//3, n) == 1
        for p in NORMS:
            if not noncube(n, p):
                continue
            assert binary(n, p) == witness(n, r, p)
            tests += 1
            if prime:
                character(n, p)
                symbols += 1
    assert (counts, len(distinct), primes, retries) == (1203, 810, 132, 46)
    print("Cases, distinct N, prime cases, inconclusive base 2",
          counts, len(distinct), primes, retries)
    assert select(336799) == 37 and witness(336799, 6, 37) == 336798
    assert decide(336799, 6)
    print("Traces and cubic symbols checked", tests, symbols)
    for r, u, v, sign in ((20, 2878, 34536, 1), (17, 790, 22120, -1)):
        q = 3**r
        a, b = q*u+sign, q*v+sign
        assert fmpz(a).is_prime() and fmpz(b).is_prime()
        n = a*b
        p = select(n)
        assert n % 24 == 7 and p == 67
        assert witness(n, r, p) == expected(n, p) == binary(n, p)
        assert pair(n, q) == a and not decide(n, r)
        print("Passing trace, composite caught", sign, a, b)


def timings():
    for e, r in ((1539, 480), (3075, 965)):
        q = 3**r
        t = root(e, q)
        if t % 2 == 0:
            t += q
        n = (1 << e)-t*t
        p = select(n)
        values = set()
        times = [[], []]
        for repeat in range(6):
            for i in (repeat % 2, 1-repeat % 2):
                start = process_time()
                result = binary(n, p, r) if i == 0 else witness(n, r, p)
                times[i].append(process_time()-start)
                values.add(result)
        assert len(values) == 1
        print("Bits and median CPU ms, radix 2 / 5", n.bit_length(),
              *(round(1000*median(t), 3) for t in times))


def budget():
    bits = arb(2).log()*(E-1)-arb(3).log()*R
    assert E*arb(2).log()-2*R*arb(3).log() < arb(2**55-2).log()
    for base, cost in ((2, 2), (5, 4)):
        digits = (bits/arb(base).log()).ceil().unique_fmpz()
        print("Radix, maximum digits, full products", base, digits, cost*(digits-1)+2*(R-1))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    start = process_time()
    ctx.threads = 1
    ctx.prec = 128
    cover()
    controls()
    budget()
    timings()
    print("CPU seconds", round(process_time()-start, 3))
