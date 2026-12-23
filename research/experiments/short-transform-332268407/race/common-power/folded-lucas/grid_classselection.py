"""Bound the actual prime fraction for quadratic lines over the nine Heegner fields."""
from math import factorial, gcd, prod

import numpy as np
from flint import arb, ctx, fmpz

from grid_parallel_sqjointgoldsanity import primes_through


SCREEN = 1 << 22
FIELDS = (3, 4, 7, 8, 11, 19, 43, 67, 163)
LENGTH_BITS = 82_010_000
SIEVE_BITS = 41_000_000


def character(d):
    """Kronecker character of fundamental discriminant -d."""
    if d == 4:
        return [0, 1, 0, -1]
    if d == 8:
        return [0, 1, 0, 1, 0, -1, 0, -1]
    squares = {a*a % d for a in range(1, d)}
    assert d % 4 == 3 and len(squares) == (d-1)//2
    return [0]+[1 if a in squares else -1 for a in range(1, d)]


def finite_product(primes, table):
    """Exact small factors, then an integer enclosure of the logarithmic sum."""
    cutoff = 1 << 14
    base = 1 << 40
    split = int(np.searchsorted(primes, cutoff))
    small = primes[:split].tolist()
    first = arb(prod(small))/prod(p-table[p % len(table)] for p in small)
    large = primes[split:]
    signs = np.array(table, dtype=np.int64)[large % len(table)]
    assert len(large)*base < (1 << 63)
    linear = arb(int(np.sum(signs*(base//large))))/base
    error = arb(len(large))/base+arb(1)/(2*cutoff)
    return first*(linear+arb(0, error)).exp()


def check_sieve():
    primes = np.array(primes_through(SCREEN), dtype=np.int64)
    mertens = finite_product(primes, [1])
    assert 27 < mertens < arb("27.17")
    log2 = arb(2).log()
    log_z = SIEVE_BITS*log2
    log_level = (SIEVE_BITS+200*22)*log2
    assert 2*mertens.log() < 7
    assert 7**201 * 2**500 < factorial(201)
    assert 22*len(primes) < LENGTH_BITS-500
    assert 2*log_level+2*(1+log_level).log() < (LENGTH_BITS-600)*log2
    eps = arb(2)**-500
    print("Screened Mertens product", mertens)
    print("Field discriminant, H/L, upper probability in parts per million")
    for d in FIELDS:
        table = character(d)
        assert all(table[a*b % d] == table[a]*table[b] for a in range(d) for b in range(d))
        special = -sum(i*value for i, value in enumerate(table))
        L = arb.pi()*special/(d*arb(d).sqrt())
        assert L > arb("0.24")
        H = finite_product(primes, table)
        ratio = H/L
        assert arb("0.999") < ratio < arb("1.001")
        main = mertens*H/((L*log_z-100)*(1-arb(1)/SCREEN))
        cap = (main/(1-eps)+eps)/(1-eps)
        print(-d, ratio, cap*10**6)
        assert cap < arb("9.6e-7")
        if d == 163:
            prime_scale(mertens*ratio)
    # Include arbitrary exceptional primes in a bounded coefficient and conductor.
    log_y = 31*log2
    initial = arb.const_euler().exp()*(log_y+arb("0.2")/log_y)/mertens
    loss = initial**2*(arb(2)*(2**31)/(31*(2**31-1))).exp()
    assert loss < arb("2.13")
    assert arb("9.6e-7")*loss < arb("2.05e-6")
    print("Extra cost for arbitrary A f under the height cap", loss)


def prime_scale(constant):
    m = 166_096_412
    a = 83_048_196
    # Write the upper endpoint as (3/2) times the lower endpoint.
    log2 = arb(2).log()
    low = (m+2*a)*log2+arb(163).log()
    high = low+2*(arb(3)/2).log()+arb(2)**-100
    assert 100_000_000*arb(10).log() < low < high < 100_000_001*arb(10).log()
    assert m % 2 == 0 and 2*a+10 < m and a-4 > LENGTH_BITS
    local = constant*(arb(0, arb(1)/(SCREEN-1))).exp()
    model = local/arb.union(low, high)
    attempts = -log2/(1-model).log()
    assert arb("1.17e-7") < model < arb("1.19e-7")
    print("Model prime probability, median independent tests", model, attempts)
    print("Minimum independent tests at the unconditional cap",
          -log2/(1-arb("9.6e-7")).log())


def controls():
    """Measure whether the advantage of Euler's discriminant persists after screening."""
    screen = 4096
    wheel = prod(primes_through(screen))
    print("Family, positions, prime, screened, prime % before and after")
    for d in FIELDS:
        if d % 8 != 3:
            continue
        values = [i*i+i+(d+1)//4 for i in range(1 << 20, (1 << 20)+(1 << 15))]
        alive = [n for n in values if gcd(n, wheel) == 1]
        prime = sum(fmpz(n).is_prime() for n in alive)
        print("Euler", -d, len(values), prime, len(alive),
              round(100*prime/len(values), 3), round(100*prime/len(alive), 3))
    for d in (1, 7, 19, 43, 67, 163):
        m = 48
        t = range((1 << 18)+3, 3 << 17, 6)
        assert t[0] % 6 == 1
        values = [1+(d*i*i << m) for i in t]
        alive = [n for n in values if gcd(n, wheel) == 1]
        prime = 0
        for n in alive:
            assert n % 12 == 5 and n < 1 << (2*m)
            passed = pow(3, (n-1)//2, n) == n-1
            assert passed == bool(fmpz(n).is_prime())
            prime += passed
        print("Proth", d, len(values), prime, len(alive),
              round(100*prime/len(values), 3), round(100*prime/len(alive), 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec, ctx.threads = 144, 1
    check_sieve()
    controls()
