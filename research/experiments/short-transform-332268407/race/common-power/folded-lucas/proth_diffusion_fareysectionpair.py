"""Obstructions to linear shortcuts in the repeated fourth section of two products."""

from math import gcd, prod
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_fareypool import FIRST, U
from proth_diffusion_fareysample import new_roots, thin_primes
from proth_diffusion_fareyshell import inert, odds
from proth_diffusion_fareyshift import OTHER
from proth_diffusion_fareyunitprobe import progressions

CHAINS = {
    2: (5, 11, 23, 41, 89, 277),
    3: (7, 43, 337, 431, 863),
    13: (8191, 2731),
    17: (131071, 43691),
    241: (2411, 1393559),
}
CLASSES = ((13, 6, 1), (17, 4, 1), (241, 12, 11))

# These labels survived the 21-bit snapshot. Their factors are in the next band.
PAIRS = (
    (60576, 2101061), (56315, 2105483), (3193, 2106749), (63066, 2107627),
    (60293, 2108941), (49192, 2109101), (58260, 2111251), (15431, 2114803),
    (6976, 2115133), (23955, 2115431), (33390, 2116981), (46837, 2123617),
    (40380, 2127787), (63471, 2130383), (60248, 2131271), (13879, 2132899),
    (11678, 2137727), (10707, 2137999), (19444, 2139817), (48357, 2140987),
    (45099, 2144629), (6940, 2145389), (15351, 2147161), (40960, 2147279),
    (42575, 2150831), (10777, 2158291), (58441, 2160133), (27843, 2160211),
    (44370, 2161373),
)


def crt(x, v, y, w):
    return x+v*((y-x)*pow(v, -1, w) % w), v*w


def obstruction(p):
    return fmpz(p).is_prime() and (p % 24 != 17 or pow(p, 14, 29) == 28)


def common_residue():
    a, modulus = 1, 3*29*233
    for start, primes in CHAINS.items():
        step = start
        for p in primes:
            assert obstruction(p)
            assert pow(4, step, p) == 1 and pow(4, step, p*p) != 1
            a, modulus = crt(a, modulus, 0, p)
            step *= p
        print("Starting step and ending step", start, step)
        assert step > U
    for p, order, residue in CLASSES:
        assert obstruction(p)
        assert pow(4, order, p) == 1 and pow(4, order, p*p) != 1
        r = p*(residue*pow(p, -1, order) % order)
        value = (1-pow(4, -r, p*p))*pow(233, -1, p*p) % (p*p)
        root = next(x for x in range(p*p) if x*x % (p*p) == value)
        print("Prime, offset and square root modulo prime squared", p, r, root)
        a, modulus = crt(a, modulus, root, p*p)
    for d in range(12):
        assert d % 2 == 0 or d % 3 == 0 or any(d % b == c for _, b, c in CLASSES)
    return a, modulus


def obstruction_at(d):
    for step, primes in CHAINS.items():
        if d % step == 0:
            for p in primes:
                if d % (p*step):
                    return p
                step *= p
    return next(p for p, period, residue in CLASSES if d % period == residue)


def finite():
    a0, modulus = common_residue()
    bits = modulus.bit_length()
    r = U-1
    last = (2*r+28-17-2*bits)//4
    assert 2**28 < 29*FIRST**2 and 17+2*bits+4*last <= 2*r+28
    print("Odd modulus bits, last exponent, rank", bits, last, last+1)
    # Directly build 33 complete columns. Test additional offsets at every chain step.
    offsets = {1, 5, 7, 11, last}
    for start, primes in CHAINS.items():
        step = start
        for p in primes:
            if step <= last:
                offsets.add(step)
            step *= p
    checks = 0
    for i in range(33):
        rhs = 1+232*4**i
        root = 1
        for b in range(3, 2*i+6):
            if (233*root*root-rhs) % (2 << b):
                root += 1 << (b-1)
        a, _ = crt(a0, modulus, root, 1 << (2*i+6))
        z, rem = divmod(233*a*a-1, 232*4**i)
        assert not rem and z % 24 == 1 and a % 233 == 1
        for j in range(33):
            if j != i:
                p = obstruction_at(j-i)
                assert gcd(1+232*z*4**j, p*p) == p
                checks += 1
    for shift in offsets:
        for d in (shift, -shift):
            p = obstruction_at(d)
            m = 1+pow(4, d, p*p)*(233*a0*a0-1)
            assert gcd(m, p*p) == p
            checks += 1
    print("Off-diagonal checks", checks)


def prior():
    """Rebuild just the prefix containing the 29 selected labels."""
    cap = 1 << 16
    live = bytearray([1])*cap

    def strike(p):
        for i in new_roots(p):
            if i < cap:
                live[i::p] = bytes(len(range(i, cap, p)))

    for j, prime in enumerate(odds(1 << 21)):
        p = 2*j+1
        if prime and p != 29 and not inert(p):
            strike(p)
    for p, _, _ in thin_primes():
        strike(p)
    for _, p, _ in progressions():
        strike(p)
    for p in range(402_656_245, 402_569_466, -6):
        if fmpz(p).is_prime() and not inert(p):
            strike(p)
    assert min(OTHER.values()) >= cap
    assert live.count(1) == 15_443
    return live


def actual():
    live = prior()
    basis = {}
    for i, p in PAIRS:
        s = FIRST+6*i
        assert live[i] and 2**21 < p < 2**22 and obstruction(p)
        assert gcd(1+29*s*s*pow(2, 2*U+1, p*p), p*p) == p
        word = 1
        for j in range(28):
            m = 1+232*4**j*s*s
            factors = fmpz(m).factor()
            assert all(q.is_prime() for q, _ in factors)
            assert prod(q**e for q, e in factors) == m
            bit = prod(int(e)+1 for _, e in factors)//2 % 2
            word = 2*word+bit
        while word:
            pivot = word.bit_length()
            if pivot not in basis:
                basis[pivot] = word
                break
            word ^= basis[pivot]
    assert len(basis) == len(PAIRS) == 29
    print("Checked earlier values, affine rank, target zeros", 28*len(PAIRS), len(basis), len(PAIRS))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    finite()
    split = process_time()
    actual()
    print("Finite construction and actual labels CPU", split-start, process_time()-split)
