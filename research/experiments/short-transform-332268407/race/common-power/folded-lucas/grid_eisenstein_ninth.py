"""Check ninth-root obstructions on the Eisenstein grid at the 75M multiplier."""
from hashlib import sha256
from math import isqrt
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import mpz

from grid_eisenstein_angles import parameters
from grid_eisenstein_monomial import B, four
from grid_eisenstein_validate import K_DIGEST, SOURCE, WITNESS_DIGEST, split_primes
from grid_eisenstein_wheel import CUTOFF, M, product

MONOMIAL = 18_123_800
FRACTIONAL = 190_000
COEFFICIENT = 3*FRACTIONAL+3
LOW = 55_000_000
HIGH = 600_000
WITNESSES = (
    (4_145, 48_103, 29_641, 58_693, 150_000_001, 10_504_953),
    (10_721, 5_527, 2_659, 19_423, 150_000_943, 126_117_295),
)


def multiplier():
    primes = split_primes()
    f = product(primes[(primes > 2*B) & (primes <= CUTOFF)].tolist())
    a_lcm = parameters()[0]
    k = f*mpz(a_lcm)**2
    assert sha256(k.to_bytes((k.bit_length()+7)//8, "little")).hexdigest() == K_DIGEST
    return k


def bounds(k):
    # Every upper bound here is on the base-two log of an absolute value.
    with ctx.workprec(160):
        log2 = arb(2).log()
        u = M*arb(3).log()/log2
        h = arb(int(k)).log()/log2
        assert 111_724_559 < u < 111_724_560 and 54_371_860 < h < 54_371_861
        root = u+h-16
        assert 2*root > 100_000_000*arb(10).log()/log2
        print("log2(U), log2(K), lower log2(sqrt(N))", u, h, root)
        print("Lower bound on log2 height of a ninth root", (root-1)/3)
    lo_u, lo_k = 111_724_559, 54_371_860
    hi_u, hi_k = lo_u+1, lo_k+1
    minimum = lo_u+lo_k-16
    assert 1+3*55_365_467 < minimum
    # For t=m absorb one factor of 3 into the numerator.
    mono = 1+3*(MONOMIAL+2)+max(hi_u+32, 2*(hi_k+17))
    direct = 1+3*(FRACTIONAL+1+max(LOW, hi_k+17+HIGH))
    assert hi_u % 4 == 0
    c = COEFFICIENT
    middle = c+2+max(hi_k+17+3*hi_u//4, 16+5*hi_u//4)
    upper = c+2+max(2*(hi_k+17+hi_u//4), 32+hi_u)
    print("Monomial, direct, middle and upper bounds", mono, direct, middle, upper)
    assert max(mono, direct, middle, upper) < minimum
    assert hi_u//4 < LOW and HIGH > c
    # Middle range. Either c0 vanishes modulo a large power of 3
    # or the c1 term is over four times the size of each other term.
    assert lo_u > 5*c and LOW > c+18
    assert 5*(lo_k-c-16-2) > hi_u
    # After c1=0, either c2 vanishes or the c3 term dominates.
    assert lo_u > 5*c+2*(hi_k+17+2)


def prime_by_trial(n):
    return n > 1 and all(n % i for i in range(2, isqrt(n)+1))


def witnesses(k):
    records = np.memmap(SOURCE, mode="r", dtype="<u4").reshape(-1, 3)
    assert sha256(records).hexdigest() == WITNESS_DIGEST
    a, b, q = records.T
    words = (a.astype(np.uint64) << 32) | b
    all_words = np.unique(words)
    assert len(all_words) == 780_641
    assert np.isin(q % 9, [1, 4, 7]).all()
    counts = [int(np.count_nonzero(q % 9 == r)) for r in (1, 4, 7)]
    blocked = len(np.unique(words[q % 9 != 1]))
    assert counts == [265_214, 264_847, 265_408] and blocked == 523_709
    print("Records at 1,4,7 mod 9 and distinct obstructed positions", counts, blocked)
    for a, b, r, s, p, residue in WITNESSES:
        assert all(prime_by_trial(t) and t % 3 == 1 for t in (r, s, p))
        assert r < s <= B and 150_000_000 < p and p % 9 in (4, 7)
        d = r*s
        assert (a, b, d) in four(r, s) and a*a+3*b*b == 4*d
        assert ((a << 32) | b) not in all_words
        z = int(k % p)*pow(3, M, p) % p
        assert z == residue and (d + a*a*z*(z+1)) % p == 0
        omega = -(a*(2*z+1)+b)*pow(2*b, -1, p) % p
        assert (omega*omega+omega+1) % p == 0
        assert pow(omega, (p-1)//3, p) != 1
        print("New exclusion (a,b,d), prime divisor, Z mod p, omega mod p",
              (a, b, d), p, z, omega)


def controls():
    """Compare both shifted equations to the direct cubic on known prime labels."""
    m = 176
    k = 185_910_725**2*4_819
    z = 3**m*k
    checks = 0
    for a, b, d in four(7, 13)[:2]:
        p = 1+z*(z+1)*a*a//d
        assert fmpz(p).is_prime()
        if (a+b) % 4:
            b = -b
        w = -(a*(2*z+1)+b)*pow(2*b, -1, p) % p
        gamma = (a+b)//2+b*w
        assert (w*w+w+1) % p == (a*z+gamma) % p == 0
        ninth = pow(2, (p-1)//9, p)
        assert pow(ninth, 3, p) == w and pow(ninth, 9, p) == 1
        for target in (w, w*w % p):
            for A, B0, C, D in ((1, 0, 0, 1), (0, 1, 1, 0),
                                (1, 1, 1, 2), (target, 1, 1, 1)):
                c0 = (B0**3-target*D**3) % p
                c1 = 3*(A*B0**2-target*C*D**2) % p
                c2 = 3*(A*A*B0-target*C*C*D) % p
                c3 = (A**3-target*C**3) % p
                for t in range(m+1):
                    x = 3**t
                    raw = ((A*x+B0)**3-target*(C*x+D)**3) % p
                    j = max(0, m-2*t)
                    middle = (a*k*3**j*(c0+c1*x)
                              - gamma*3**(j+2*t-m)*(c2+c3*x))
                    assert (middle-a*k*3**j*raw) % p == 0
                    tail = a*k*3**(m-t)
                    upper = tail*tail*c0-tail*gamma*c1+gamma**2*(c2+c3*x)
                    assert (upper*x*x-gamma**2*raw) % p == 0
                    checks += 1
    print("Reduced shifted-equation pairs verified", checks)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions to check ninth-root bounds")
    ctx.threads = 1
    start = process_time()
    controls()
    k = multiplier()
    bounds(k)
    witnesses(k)
    print("CPU seconds", process_time()-start)


if __name__ == "__main__":
    main()
