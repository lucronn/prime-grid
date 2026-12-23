"""Local factor ambiguity for the fixed-base common Proth power."""

from functools import cache
from hashlib import sha256
from math import gcd, lcm, prod
from time import process_time

from flint import ctx, fmpz

from proth_cm58wraplcm import FIRST, M, odd_exponent

BITS = 548_000
MOD = fmpz(1) << BITS
NUM = 705695137160481819666176536567358462342704954
DEN = 11792618603594185325120208563361647326656659957
BOUNDS = [
    (71_341, 264_771, "2ace2b73ab69b1fb045086ba6b208cc338de52ab68cb77fc1e1a73ed1e60ab39"),
    (169_657, 547_541, "5cad8ad5dda4b37b44f9a51346d03c7f11240f3651c9bcd6b69357c3a6e3727a"),
]


def atanh_series(a, b):
    """Binary splitting with consecutive term ratio 16(2j+1)/(25(2j+3))."""
    if b == a+1:
        q = fmpz(25*(2*a+3))
        return fmpz(16*(2*a+1)), q, q
    mid = (a+b)//2
    p, q, s = atanh_series(a, mid)
    u, v, t = atanh_series(mid, b)
    return p*u, q*v, s*v+p*t


@cache
def power(n):
    return fmpz(-80)**n


def direct_log(a, b):
    """An independent evaluation of sum (-80)^(j-a)/(j+1), a <= j < b."""
    if b == a+1:
        return fmpz(1), fmpz(a+1)
    mid = (a+b)//2
    x, y = direct_log(a, mid)
    v, w = direct_log(mid, b)
    return x*w+v*y*power(mid-a), y*w


def certificate():
    assert M == 332_192_807 and BITS < M-1
    _, q, t = atanh_series(0, (BITS+3)//4)
    inverse = 5*q*pow(t, -1, MOD) % MOD
    n = (BITS+20)//4
    assert 4*n-(n+1).bit_length()+1 >= BITS
    x, y = direct_log(0, n)
    twos = n-n.bit_count()  # valuation of y = n!
    assert (y >> twos) % 2 and x % (fmpz(1) << twos) == 0
    assert (5*(x >> twos)*inverse-(y >> twos)) % MOD == 0
    error = DEN*inverse-NUM*MOD
    assert gcd(NUM, DEN) == 1 and DEN % 2
    assert 2**150 < DEN < 2**154 and abs(error).bit_length() <= 547_846
    assert (abs(error) << 150)+(fmpz(DEN) << 547_845) < MOD
    print("Denominator and error bits", DEN.bit_length(), abs(error).bit_length())
    print("Inverse SHA-256", sha256(int(inverse).to_bytes(BITS//8, "little")).hexdigest())
    return inverse


def targets(inverse):
    for bound, length, expected in BOUNDS:
        odd = odd_exponent(bound)
        digest = sha256(int(odd).to_bytes((length+7)//8, "little")).hexdigest()
        assert odd.bit_length() == length and digest == expected
        # sigma(D) <= D(1+ln D) < D(1+length).
        assert (odd*(1+length) << 284) < fmpz(1) << 547_845
        for t in (1, length//2, length-2, BITS):
            other = odd+(fmpz(1) << t)
            if t <= length-2 and other.bit_length() != length:
                other = odd-(fmpz(1) << t)
            assert odd.gcd(other) == 1 and abs(other-odd) == fmpz(1) << t
            assert t > length-2 or other.bit_length() == length
        coefficient = odd*pow(inverse, -1, MOD) % MOD
        assert min(coefficient, MOD-coefficient) > 1 << 150
        print("Cutoff, exponent bits, low 64 normalized bits", bound, length,
              hex(int(coefficient % 2**64)))


def reduced(inverse):
    checks = 0
    for m in (5, 7, 9, 11, 13):
        base = 3**(1 << (m-1))
        for d in (3, 5, 7, 15, 21):
            f = (base**d+1)//2
            for t in (1, 3, 5):
                other = (base**(d+2**t)+1)//2
                assert gcd(f, other) == (base+1)//2
                assert gcd(f//((base+1)//2), other//((base+1)//2)) == 1
                assert (f-other) % 2**(m+t+1) == 2**(m+t)
                checks += 1
    for m in (31, 63, 127, 311, 679, 1024):
        for d in (1, 3, 15, 29*3073**2):
            residue = pow(3, d << (m-1), 1 << (2*m))
            assert (((residue-1) >> (m+1))*inverse-d) % 2**(m-1) == 0
            checks += 1
    print("Exact-power and modular controls", checks)


def selected_example():
    m = 127
    ks = [29*(FIRST+6*i)**2 for i in range(12)]
    d = lcm(*ks)
    labels = [1+(k << m) for k in ks]
    a = prod(labels)
    primes = [i for i, n in enumerate(labels) if fmpz(n).is_prime()]
    assert primes == [8, 11]
    t = d.bit_length()-2
    other = d+2**t if (d+2**t).bit_length() == d.bit_length() else d-2**t
    assert d.bit_length() == other.bit_length() and gcd(d, other) == 1
    for exponent in (d, other, 1):
        residue = pow(fmpz(3), exponent << (m-1), fmpz(a))
        value = gcd(a, int(residue)+1)
        hits = [i for i, n in enumerate(labels) if value % n == 0]
        assert value == prod(labels[i] for i in hits)
        print("Odd exponent bits, selected hits", exponent.bit_length(), hits)
        assert hits == (primes if exponent == d else [])
    modulus = 1 << (m+t+2)
    values = [(pow(3, e << (m-1), modulus)+1)//2 for e in (d, other)]
    assert (values[0]-values[1]) % (modulus//2) == 1 << (m+t)
    print("Common prefix bits", m+t)

    for mask in range(1 << len(primes)):
        wanted = prod(labels[i] for j, i in enumerate(primes) if mask & (1 << j))
        omitted = prod(labels[i] for i in primes)//wanted
        step = wanted << (t+2)
        x = 3+step*((-2*pow(step, -1, omitted)) % omitted)
        residue = pow(fmpz(x), d << (m-1), fmpz(a))
        assert gcd(a, int(residue)+1) == wanted
        prefix = (pow(x, d << (m-1), modulus)+1)//2
        assert (prefix-values[0]) % (1 << (m+t)) == 0
    print("Fixed-exponent base variants", 1 << len(primes))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    multiplier = certificate()
    targets(multiplier)
    reduced(multiplier)
    selected_example()
    print("CPU seconds", process_time()-start)
