"""Check the seven-grid family using a known Mersenne prime in N-1."""
from math import isqrt
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

RECORD = 136279841


def possible_pairs(p, sign):
    """Small positive even pairs left by the divisor comparison."""
    assert p >= 17 and p % 24 == 17
    assert (141-(pow(2, p, 7)-1)) % 7 == 5
    pairs = [(t, k) for t in range(2, 33, 2) for k in range(2, 33, 2)
             if t*k <= 64]
    assert len(pairs) == 50
    counts = []
    for q in (3, 7, 17):
        squares = {63*z*z % q for z in range(q)}
        pairs = [(t, k) for t, k in pairs
                 if ((64-t*k)*pow(2, p, q) + (t-sign)*(64*(t-2*sign)+k)) % q
                 in squares]
        counts.append(len(pairs))
        if q == 7:
            assert pairs == ([(4, 4)] if sign == 1 else [(2, 20)])
    assert counts == ([8, 1, 0] if sign == 1 else [18, 1, 0])
    return counts


def scaled():
    """Check all labels, divisors and certificates for the smaller known p=17."""
    p = 17
    prime = (1 << p)-1
    assert fmpz(prime).is_prime()
    top = 1 << (3*p+6)
    bound = isqrt((top-1)//63)
    low = -((bound+1)//(2*prime))
    high = (bound-1)//(2*prime)
    divisor_count = 0
    certified = 0
    for j in range(low, high+1):
        label = 3*(1+2*j*prime)
        n = top-7*label*label
        assert n == 64*prime**3+(192-252*j*j)*prime**2+(192-252*j)*prime+1
        assert (n-1) % (8*prime) == 0
        for r in range(3, p+1):
            mask = (1 << r)-1
            assert (n-1) & mask == (-(1+63*(1-2*j)**2)) & mask
        divisors = [1]
        for q, multiplicity in fmpz(n).factor():
            powers = [int(q)**i for i in range(multiplicity+1)]
            divisors = [d*v for d in divisors for v in powers]
        for d in divisors:
            if 1 < d < n:
                assert d % prime not in (1, prime-1)
                divisor_count += 1
        witness = pow(3, (n-1)//prime, n)
        passes = witness != 1 and pow(witness, prime, n) == 1
        assert passes == bool(fmpz(n).is_prime())
        certified += passes
    print("Scaled labels, proper nonunit divisors, base-three certificates",
          high-low+1, divisor_count, certified)


def screen():
    """Trial divide the sparse inputs with small integer arrays only."""
    end = 1 << 24
    block = 1 << 20
    sieve = np.ones(end, dtype=bool)
    sieve[:2] = False
    for q in range(2, isqrt(end-1)+1):
        if sieve[q]:
            sieve[q*q::q] = False
    factors = {j: [] for j in range(-19, 20)}
    for start in range(0, end, block):
        primes = np.flatnonzero(sieve[start:start+block])+start
        x = np.ones_like(primes)
        for bit in bin(RECORD)[2:]:
            x = (x*x << int(bit)) % primes
        top = (64*(x*x % primes)*x) % primes
        for j, hits in factors.items():
            if hits:
                continue
            label = (1+2*j*(x-1)) % primes
            divisors = primes[top == 63*label*label % primes]
            if len(divisors):
                q = int(divisors[0])
                assert pow(2, 3*RECORD+6, q) == 63*(1+2*j*(pow(2, RECORD, q)-1))**2 % q
                hits.append(q)
    left = [j for j, hits in factors.items() if not hits]
    assert left == [-6, 7] and factors[0] == [953171]
    print("Primes screened, surviving offsets", int(sieve.sum()), left)


def sizes():
    p = RECORD
    e = 3*p+6
    for bits in (e-1, e):
        log = bits*arb(2).log()/arb(10).log()
        assert 123072961 < log < 123072962
    # The full width in one of the two residues is 2^27 sqrt(64/63)(1+1/P).
    width = 2**27*(arb(64)/63).sqrt()
    assert 135278754 < width and width*(1+arb(2)**-100) < 135278755
    print("Exponent, digits in the upper half, simultaneous power", e, 123072962, (p-1)//2-25)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 100
    start = process_time()
    for sign in (1, -1):
        assert possible_pairs(17, sign) == possible_pairs(RECORD, sign)
    sizes()
    scaled()
    screen()
    print("CPU seconds", round(process_time()-start, 3))
