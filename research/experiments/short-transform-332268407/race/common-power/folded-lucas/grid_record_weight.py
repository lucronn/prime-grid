"""Check the signed powers, full-size prime choices and CRT budgets."""
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz

from grid_record_linear import RECORD, S


def scaled():
    tests = primes = squarefree = 0
    for p in (5, 7, 13, 17, 19, 31):
        modulus = (1 << p)-1
        assert fmpz(modulus).is_prime()
        weight = 2*p
        assert gcd(weight, modulus-1) == 2*p
        for b in range(2, min((modulus-1)//16, 1200)+1, 2):
            n = 1+modulus**2*b
            factors = [(int(q), int(e)) for q, e in fmpz(n).factor()]
            prime = bool(fmpz(n).is_prime())
            tests += 1
            primes += prime
            signs = [(1, 1)]
            for q, e in factors:
                signs = [(d*q**i, sign*(-1)**i) for d, sign in signs for i in range(e+1)]
            value = sum(sign*pow(d, weight, modulus) for d, sign in signs)
            assert (value % modulus == 0) == prime
            if b % 3 != 1 or b > isqrt(modulus)//4:
                continue
            # A reduction of a maximal-order odd character at two has kernel ±1.
            # Test that the local geometric factors have the claimed zero pattern.
            assert all(q % modulus not in (1, modulus-1) for q, _ in factors if not prime)
            vanishes = any(pow(q, e+1, modulus) in (1, modulus-1) for q, e in factors)
            assert vanishes == prime
            if all(e == 1 for _, e in factors):
                ordinary = sum((1 if d % 3 == 1 else -1)*pow(d, weight, modulus)
                               for d, _ in signs)
                assert (ordinary % modulus == 0) == prime
                squarefree += 1
    print("Scaled labels, primes, additional squarefree sign tests", tests, primes, squarefree)


def residue(q):
    """The QR condition is evaluated by reciprocity, using q = 1 mod 4."""
    r = (pow(2, RECORD, q)-1) % q
    return r, pow(r, (q-1)//2, q) == 1


def linear_examples():
    assert residue(5)[1]
    for d, j in ((1, 5), (3, 150), (5, 1809525)):
        assert pow(2, RECORD-1, d) == 1 % d
        qpower = 5**(2*d)
        p = pow(2, RECORD, qpower)-1
        value = (1+pow(2, S, qpower)*(3*j+2)*p*p) % qpower
        assert value == qpower//5
        print("Original j, forced exact exponent of 5", j, 2*d-1)


def screened(z, bits, largest, d_bound, expected):
    # Pick one distinct prime above the screen for each odd d, including values
    # that do not occur as an image order. No test depends on knowing that order.
    q = z+1+(4-z) % 12
    chosen = []
    while len(chosen) < (largest+1)//2:
        if fmpz(q).is_prime() and residue(q)[1]:
            chosen.append(q)
        q += 12
    assert chosen[0] == expected and chosen[-1] < 1 << bits
    weights = range(1, largest+1, 2)
    assert sum(weights) == len(chosen)**2 <= d_bound
    primorial = fmpz.primorial_ui(z)
    width = primorial.bit_length()
    assert width+2*bits*d_bound < S
    print("Screen, prime count, first and last auxiliary primes, upper bits",
          z, len(chosen), chosen[0], chosen[-1], width+2*bits*sum(weights))

    # Construct an actual full-size B for d=1,3,5 without expanding the candidate.
    w = primorial//3
    offset = w*int(w % 3)
    base = fmpz(1) << S
    first = base+(offset-base) % primorial
    anchor, stride = first, primorial
    for d, q in zip((1, 3, 5), chosen[:3], strict=True):
        mod = q**(2*d)
        p = pow(2, RECORD, mod)-1
        target = (mod//q-1)*pow(p, -2, mod) % mod
        anchor += stride*((target-int(anchor % mod))*pow(int(stride % mod), -1, mod) % mod)
        stride *= mod
    assert base <= anchor < 2*base and anchor % 6 == 4 and anchor % w == 0
    for d, q in zip((1, 3, 5), chosen[:3], strict=True):
        mod = q**(2*d)
        reduced = pow(2, 2*RECORD, mod)-2*pow(2, RECORD, mod)+1
        assert (1+int(anchor % mod)*reduced) % mod == mod//q


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    scaled()
    linear_examples()
    screened(1 << 20, 21, 2347, 1380000, 1048589)
    screened(41000000, 26, 191, 9400, 41000021)
    print("CPU seconds", round(process_time()-start, 3))
