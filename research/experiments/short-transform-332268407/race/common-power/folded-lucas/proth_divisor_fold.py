"""One short projected gcd suffices, but reducing its inputs first fails at full scale."""

from hashlib import sha256
from math import gcd, lcm, prod
from random import Random
from time import perf_counter

from flint import ctx, fmpz, fmpz_poly

from proth_divisor_count import M, PRIMES, divisors
from proth_divisor_gcd import RUN

SHIFT = 792
RADIX = 1 << SHIFT
CAP = 4


def residue_primes():
    """Find small prime moduli on which the giant shift equals a short inverse."""
    factors = [1]
    for q, e in fmpz(M+SHIFT).factor():
        factors = [d*int(q)**i for d in factors for i in range(e+1)]
    assert len(factors) == 504
    primes = set()
    for d in factors:
        for i in range(1, 21):
            p = 2*i*d+1
            if pow(2, d, p) == 1 and fmpz(p).is_prime():
                primes.add(p)
    assert len(primes) == 200 and max(primes) < 1 << 32
    assert all(pow(2, M+SHIFT, p) == 1 for p in primes)
    assert prod(primes).bit_length() == 3407
    return sorted(primes)


def crt(primes, residues):
    modulus = value = 1
    for p, residue in zip(primes, residues, strict=True):
        value += modulus*((residue-value)*pow(modulus, -1, p) % p)
        modulus *= p
    assert all(value % p == r for p, r in zip(primes, residues, strict=True))
    return value


def decode(primes, residues):
    modulus = prod(primes)
    value = crt(primes, residues)*RADIX**CAP % modulus
    if value >> (CAP*SHIFT) != 1:
        return None
    entries = [value >> (j*SHIFT) & (RADIX-1) for j in range(CAP+1)]
    roots = fmpz_poly(entries).roots()
    labels = sorted(-int(x) for x, copies in roots for _ in range(copies))
    if len(labels) != CAP or labels[0] < 0:
        return None
    nonzero = [v for v in labels if v]
    if len(set(nonzero)) != len(nonzero) or any(prod(PRIMES) % v for v in nonzero):
        return None
    return nonzero


def target_arguments(primes, x, y, z):
    """Evaluate the two succinct integer arguments through their true exponents."""
    first, second = [], []
    w = prod(PRIMES)
    for p in primes:
        half = w*pow(2, M-1, p-1) % (p-1)
        power = 0 if p == 3 else pow(3, half, p)
        first.append((power+1)*pow(2, -1, p) % p)
        exponent = 1 + (2*half) % (p-1)
        bases = [start+j for start in (x, y) for j in range(RUN)]
        total = sum((pow(a, exponent, p)-a)*pow(z, i, p) for i, a in enumerate(bases))
        second.append(total % p)
    return crt(primes, first), crt(primes, second)


def target_swap(primes):
    modulus = prod(primes)
    assert pow(2, M, modulus)*RADIX % modulus == 1
    assert (RADIX+prod(PRIMES))**CAP < min(modulus, 2*RADIX**CAP)
    for x, expected in ((2, 1), (3, 3)):
        a, l = target_arguments(primes, x, 0, 0)
        assert gcd(a, modulus) == 1
        g = gcd(a, l)
        assert g == expected
        assert decode(primes, [g % p for p in primes]) == ([] if x == 2 else None)
        print("x, two raw residues (low 64 bits), reduced gcd", x,
              f"{a % 2**64:016x}", f"{l % 2**64:016x}", g)

    # A second check uses one exponent modulo the lcm of the unit group orders.
    period = lcm(*(p-1 for p in primes))
    half = (prod(PRIMES)*pow(2, M-1, period)-1) % period + 1
    direct = (pow(3, half, modulus)+1)*pow(2, -1, modulus) % modulus
    assert direct == a
    for x, y, z in ((2, 0, 0), (3, 0, 0), (11, 107, 59)):
        raw = target_arguments(primes, x, y, z)
        result = 0
        for start in (y, x):
            for i in reversed(range(RUN)):
                base = start+i
                result = (result*z+pow(base, 2*half+1, modulus)-base) % modulus
        assert raw == (direct, result)
    print("projection bits and hash", modulus.bit_length(),
          sha256(modulus.to_bytes((modulus.bit_length()+7)//8, "big")).hexdigest())


def controls(primes):
    rng = Random(82383)
    cases = 0
    for size in range(CAP+1):
        for _ in range(12):
            labels = sorted(prod(q for j, q in enumerate(PRIMES) if mask >> j & 1)
                            for mask in rng.sample(range(1, 1 << len(PRIMES)), size))
            data = [prod(1+h*pow(2, M, p) for h in labels) % p for p in primes]
            assert decode(primes, data) == labels
            cases += 1
    print("full-spacing planted sets", cases)
    # For smaller exponents evaluate the pooled gcd before reducing it.
    # A single modulus 2^(m+SHIFT)-1 gives the same inverse shift.
    for m in (3300, 3308):
        factors = (7, 19)
        ns = {h: fmpz(1+(h << m)) for h in divisors(factors)}
        P = prod(ns.values())
        g = P.gcd(1+pow(fmpz(3), prod(factors) << (m-1), P))
        ring = (1 << (m+SHIFT))-1
        selected = decode([ring], [int(g) % ring])
        truth = sorted(h for h, n in ns.items() if pow(fmpz(3), n//2, n) == n-1)
        assert selected == truth
        assert all(n.is_probable_prime() == (h in truth) for h, n in ns.items())
        print("exact pooled gcd, shift and recovered factors", m, selected)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    ctx.threads = 1
    start = perf_counter()
    primes = residue_primes()
    target_swap(primes)
    print("modulus search and argument checks, seconds", perf_counter()-start)
    controls(primes)
