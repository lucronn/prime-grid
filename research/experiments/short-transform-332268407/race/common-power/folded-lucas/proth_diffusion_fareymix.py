from hashlib import sha256
from math import isqrt, lcm, prod
from time import process_time
from flint import arb, ctx, fmpz

from proth_diffusion_fareypool import FIRST, LIMIT, SIZE, U
from proth_diffusion_squarerange import prime_table


POWER = 7367
DEN = 256
MAX_BITS = 2*U+64
SAMPLES = 100
LAYER_COUNT = 60
UNRESOLVED = 19_616_945


def offset(i):
    """First odd number 2*j+1 at least 2^(i/256), expressed by its j."""
    value = 1 << i
    for _ in range(8):
        value = isqrt(value)
    return (value+1)//2


def split_table():
    """Segmented odd sieve on the positive classes of the character modulo 232."""
    base = (3, 5, 7, 11, 13)
    pattern = bytearray(int(fmpz(-58).jacobi(2*j+1) == 1) for j in range(116))
    pattern *= prod(base)
    step = len(pattern)
    for p in base:
        pattern[p//2::p] = bytes(step//p)
    primes = [p for p in range(17, isqrt(1 << 29)+1, 2) if fmpz(p).is_prime()]
    edges = [offset(i) for i in range(17*DEN, 29*DEN+1)]
    idx = 0
    counts = [0]*(len(edges)-1)
    for low in range(0, 1 << 28, step):
        sieve = pattern.copy()
        for p in primes:
            if p*p > 2*(low+step):
                break
            first = (p//2-low) % p
            sieve[first::p] = bytes((step-1-first)//p+1)
        while idx < len(counts) and edges[idx] < low+step:
            start = max(0, edges[idx]-low)
            stop = min(step, edges[idx+1]-low)
            counts[idx] += sieve.count(1, start, stop)
            if stop == step:
                break
            idx += 1
    # Independently count the lowest octave using Euler's criterion and direct primality.
    direct = [0]*DEN
    for p in range(LIMIT+1, 2*LIMIT, 2):
        if fmpz(p).is_prime() and pow(-58, (p-1)//2, p) == 1:
            direct[(p**DEN).bit_length()-1-17*DEN] += 1
    assert direct == counts[:DEN]
    digest = sha256(b"".join(n.to_bytes(4, "little") for n in counts)).hexdigest()
    print("Octaves and SHA-256", [sum(counts[i:i+DEN]) for i in range(0, len(counts), DEN)], digest)
    return counts


def divisor_exponent(counts):
    assert 29*(FIRST+6*(SIZE-1))**2 < 2**63
    assert 3**POWER < 2**(POWER+17*DEN)
    loss = sum(max(0, POWER-i)*count for i, count in enumerate(counts, start=17*DEN))
    numerator = MAX_BITS*DEN+loss
    upper = (numerator+POWER-1)//POWER
    print("Penalty, exponent numerator, divisor exponent ceiling", loss, numerator, upper)
    return upper


def layers():
    witness = []
    for t in range(LAYER_COUNT):
        w = next(j for j in range(49, 142, 2) if fmpz(1+58*(j << t)**2).is_prime())
        m = w << t
        p = 1+58*m*m
        assert LIMIT < p < 1 << 139
        witness.append(m)
    table = prime_table(LIMIT)
    factors = []
    for p in range(3, LIMIT+1, 2):
        if table[p] == p:
            power = p
            while power*p <= LIMIT:
                power *= p
            factors.append(power)
    period = prod(factors)
    print("Largest odd part, prime bits, lcm bits", max(m >> t for t, m in enumerate(witness)),
          max((1+58*m*m).bit_length() for m in witness), period.bit_length())
    return witness, period


def check_rotation(t, m, u, k, period):
    """Exercise the congruences at smaller exponents and check the triangular weight."""
    p = 1+58*m*m
    S = fmpz(FIRST) << u
    high = fmpz(1) << (k//2)
    start = S//2
    z0 = (S-start)*pow(high, -1, period) % period
    r = start+high*z0
    r += ((m-r)*pow(high*period, -1, p) % p)*high*period
    assert start <= r < 3*S//4
    z, rem = divmod(r-m, p)
    assert rem == 0
    a, b = 2*m*z, (r-2*z-S)//2
    norm = (1+58*a)**2+58*(S+2*b)**2
    assert norm == 1+58*r*r < 1+58*S*S
    assert (norm-1-58*S*S) % (period << k) == 0
    assert (abs(b) & -abs(b)) == 1 << t
    assert 0 < a < S//4 and -S//2 < b < 0
    assert 5*(S//4-a)*(S//2+b) > 2*(S//4)*(S//2)


def controls(witness, period):
    short = lcm(*range(1, 32, 2))
    assert period % short == 0
    checked = 0
    for t, m in enumerate(witness):
        for u in (384, 416):
            for k in (u, u+1, u+2, u+3):
                check_rotation(t, m, u, k, short)
                checked += 1
    for t in (0, 59):
        check_rotation(t, witness[t], 380_000, 380_000+t, fmpz(period))
    print("Dyadic rotations with odd lcm through 31 and through 131072", checked, 2)


def estimates(bound, ell):
    """Power-of-two exponents for a simultaneous union bound across the pool."""
    assert UNRESOLVED <= 2**25
    assert 5*2**2 < 26
    assert FIRST >= 13*4*59
    expected = 8*SIZE*arb.pi()/arb(58).sqrt()*(1+83_048_218*arb(2).log())
    assert expected < 2**54
    print("Model upper extra count", expected.str(14))
    for name, expense in (("fixed", bound-1+25), ("model", 54)):
        for option, loss in (("unrestricted", -2), ("one layer", 131), ("odd lcm", 131+ell)):
            min_gap = expense+SAMPLES+loss+64
            print(name, option, "gap for 2^-64 and largest k", min_gap, 2*(U-min_gap)+1)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    exponent = divisor_exponent(split_table())
    witness, period = layers()
    controls(witness, period)
    estimates(exponent, period.bit_length())
    print("CPU seconds", round(process_time()-start, 4))
