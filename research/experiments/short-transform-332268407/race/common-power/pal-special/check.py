"""Check the Mersenne-backed family. Run with --record once, then no arguments."""
import hashlib
import json
import math
import sys
from decimal import Decimal, localcontext
from pathlib import Path

from flint import fmpz


R = 57_885_161
P = 6 * R + 1
BLOCK = 1 << 27
BOUND = 1 << 20


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def coefficients(s):
    # (N-1)/(2^r-1) as a signed base-2^r polynomial, high degree first.
    return (2, 2, 2 - s*s, 3*s*s - 12*s + 2, -3*s*s + 22*s - 34, (s-5)**2 + 1)


def check_witness(n, r, s, a):
    m = (1 << r) - 1
    if math.gcd(a, n) != 1:
        return False
    first, *rest = coefficients(s)
    t = pow(a, first, n)
    for coefficient in rest:
        t = pow(t, 1 << r, n) * pow(a, coefficient, n) % n
    check(t == pow(a, (n-1)//m, n), "signed powering failed")
    check((pow(t, 1 << r, n) == t) == (pow(a, n-1, n) == 1), "last run failed")
    return math.gcd(t * (t-1), n) == 1 and pow(t, 1 << r, n) == t


def controls():
    data = []
    for r in (13, 17, 19, 31, 61):
        m = (1 << r) - 1
        check(fmpz(m).is_prime(), "missing prime anchor")
        f = m*m
        p = 6*r + 1
        count = ((m-1)//13 - 10)//8 + 1
        nprimes = 0
        samples = sorted(set(range(min(count, 256))) | set(range(max(0, count-256), count)))
        for j in samples:
            s = 8*j + 10
            x = 1 + 6*m + s*f
            n = (1 << p) - x*x
            check(s*13 < m and x%8 == 5 and n > 1 << (p-1), "index out of range")
            c = (12*s - 40)*m + 2*s + 6
            res = 2*m**4 + 12*m**3 + (30-s*s)*f - c
            check(n-1 == f*res and res%m != 0, "wrong valuation")
            check(0 < c < f-6*m-17 and c%2 == 0, "wrong obstruction")
            check(res < f*(2*f + 12*m + 30), "wrong upper bound")
            prime = bool(fmpz(n).is_prime())
            certified = any(check_witness(n, r, s, a) for a in (2, 3, 5))
            check(prime == certified, "proof disagrees with FLINT")
            nprimes += prime
        data.append(dict(r=r, checked=len(samples), primes=nprimes))
    return data


def trial_primes(limit):
    bits = bytearray(b"\x01") * (limit+1)
    for q in range(2, math.isqrt(limit)+1):
        if bits[q]:
            bits[q*q::q] = bytes(1 + (limit-q*q)//q)
    return [q for q in range(3,limit+1,2) if bits[q]]


def sieve():
    # Mark j with N divisible by at least one prime through BOUND.
    primes = trial_primes(BOUND)
    progressions = []
    split = 0
    product = 1.0
    for q in primes:
        if q%8 not in (1, 7):
            continue
        z = pow(2, R, q)
        m = z - 1
        root = int(fmpz(2).sqrtmod(q)) * z**3 % q
        inv = pow(8*m*m, -1, q)
        split += 1
        product *= 1 - 2/q
        target = pow(2, P, q)
        for sign in (1, -1):
            start = ((sign*root - 1 - 6*m - 10*m*m) * inv) % q
            x = 1 + 6*m + (8*start + 10)*m*m
            check(x*x % q == target, "sieve root failed")
            progressions.append((start, q))

    # Check small portions of both ends and isolated interior positions by
    # gcd against a primorial, with no square roots or progression arithmetic.
    modulus = fmpz.primorial_ui(BOUND)
    f = pow(fmpz(2), R, modulus) - 1
    target = pow(fmpz(2), P, modulus)
    u = (target - (1 + 6*f + 10*f*f)**2) % modulus
    v = (-16*f*f*(1 + 6*f + 10*f*f)) % modulus
    w = (-64*f**4) % modulus
    sample = list(range(4)) + list(range(BLOCK-4, BLOCK)) + [BLOCK//3, BLOCK//2, 2*BLOCK//3]
    digest = hashlib.sha256()
    surviving = 0
    chunk = 1 << 24
    for offset in range(0, BLOCK, chunk):
        marked = bytearray(chunk)
        for start, q in progressions:
            local = (start - offset) % q
            marked[local::q] = b"\x01" * (1 + (chunk-1-local)//q)
        for j in sample:
            if offset <= j < offset + chunk:
                n_mod = (u + j*(v + w*j)) % modulus
                check(marked[j-offset] == (n_mod.gcd(modulus) != 1), "primorial check failed")
        digest.update(marked)
        surviving += marked.count(0)
    return dict(block=BLOCK, bound=BOUND, odd_primes=len(primes), split=split,
                surviving=surviving, expected_survivors=round(BLOCK*product),
                independent_checks=len(sample), sha256=digest.hexdigest())


def dimensions():
    check(fmpz(P).is_prime(), "exponent changed")
    check(13*(8*(BLOCK-1)+10) < (1 << 40)-1 and R > 40, "index range failed")
    with localcontext() as ctx:
        ctx.prec = 40
        digits = [int(Decimal(2).log10()*k) + 1 for k in (P-1,P)]
    check(digits[0] == digits[1], "inconsistent size")
    return dict(r=R, p=P, h=(P-3)//2, digits=digits[0])


if __name__ == "__main__":
    check(sys.argv[1:] in ([], ["--record"]), "use --record or no arguments")
    result = dict(dimensions=dimensions(), controls=controls(), sieve=sieve())
    path = Path(__file__).with_name("result.json")
    if sys.argv[1:]:
        with path.open("x") as f:
            json.dump(result, f, indent=2)
            f.write("\n")
    check(json.loads(path.read_bytes()) == result, "record changed")
    print(result)
