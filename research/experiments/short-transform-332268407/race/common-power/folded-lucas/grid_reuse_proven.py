"""An order certificate near the fourth root for a grid seeded by M20996011."""
from hashlib import sha256
from math import ceil, expm1, gcd, isqrt, log, log1p, prod
from time import process_time

from flint import arb, ctx, fmpz, fmpz_mod_poly_ctx

from grid_strip_holdout import small_primes


S = 20_996_011
C = 32
T = 83_048_189 - S
H = T - C
START = (1 << 29) + (1 - (1 << 29)) % 6
COUNT = len(range(START, 1 << 30, 6))
TRIAL = 16_381
BITS = H + 3*T + 4*S + 3*29


def prime_screen():
    """Mark v = 1 mod 6 where 1 + A v^3 has a small prime divisor."""
    primes = list(small_primes(TRIAL))
    bands = []
    for p in primes[2:]:
        coefficient = pow(2, H + 3*T, p) * pow(pow(2, S, p)-1, 4, p) % p
        poly = fmpz_mod_poly_ctx(p)
        roots = (1 + coefficient*poly.gen()**3).roots()
        offsets = [(int(root)-START)*pow(6, -1, p) % p for root, _ in roots]
        degree = gcd(3, p-1)
        has_roots = pow(-coefficient, (p-1)//degree, p) == 1
        assert len(set(offsets)) == len(offsets) == (degree if has_roots else 0)
        if p <= 401:
            assert sorted(offsets) == [j for j in range(p)
                                       if (1 + coefficient*(START+6*j)**3) % p == 0]
        for offset in offsets:
            v = START + 6*offset
            assert (1 + pow(2, H, p)*(pow(2, S, p)-1)
                    * pow(pow(2, T, p)*(pow(2, S, p)-1)*v, 3, p)) % p == 0
            bands.append((p, offset))
    digest = sha256()
    remaining = 0
    block = 1 << 20
    for start in range(0, COUNT, block):
        length = min(block, COUNT-start)
        flags = bytearray([1])*length
        for p, residue in bands:
            first = (residue-start) % p
            flags[first::p] = bytes(len(range(first, length, p)))
        digest.update(flags)
        remaining += flags.count(1)
    rate = prod(p/(p-1) for p in primes)/(BITS*log(2))
    attempts = ceil(log(0.5)/log1p(-rate))
    assert (COUNT, len(bands), remaining) == (89_478_485, 1832, 15_860_274)
    assert digest.hexdigest() == "1d58fe4477b27e130e66a44c123d1634cefb2edf7f7cfac584e1861d87571346"
    print("Raw, strikes, survivors, digest", COUNT, len(bands), remaining, digest.hexdigest())
    print("Modeled rate, mean, hit chance, median", rate, rate*remaining,
          -expm1(remaining*log1p(-rate)), attempts)
    for squares in (T+S-1, BITS-1):
        print("Squares, reference days, reference T4-years",
              squares, squares*0.006689922/86400, attempts*squares*0.006689922/(86400*365))


def verify(y, n, s, t, v, divisors):
    if gcd(y, n) != 1:
        return False
    first = pow(y, 1 << (t-1), n)
    last = pow(first, 1 << s, n)
    ratio = last*pow(first, -1, n) % n
    if pow(ratio, v, n) != n-1 or gcd(pow(first, 2*v, n)-1, n) != 1:
        return False
    return all(gcd(pow(ratio, v//q, n)+1, n) == 1 for q in divisors)


def produce(z, n, s, h, t, v):
    y = pow(z, v*v, n)
    y = pow(y, 1 << (h+2*t), n)
    for _ in range(3):
        y = pow(y, 1 << s, n)*pow(y, -1, n) % n
    return y


def checks():
    labels = primes = attempts = factor_checks = 0
    for s in (3, 5, 7):
        p = (1 << s)-1
        assert fmpz(p).is_prime()
        c = s
        for h in range(4):
            t = h+c
            for v in range(3, 64, 2):
                if v % p == 0:
                    continue
                assert h+s < (1 << c)-1 and (v << t) >= 2*p
                k = p << h
                f = (p*v) << t
                n = 1+k*f**3
                labels += 1
                limit = (isqrt(n)-1)//f
                factor_checks += limit
                assert all(n % (a*f + 1) for a in range(1, limit+1))
                divisors = tuple(int(q) for q, _ in fmpz(v).factor())
                reference = bool(fmpz(n).is_prime())
                positive = False
                for z in range(2, 200 if reference else 6):
                    if gcd(z, n) > 1:
                        break
                    attempts += 1
                    y = produce(z, n, s, h, t, v)
                    assert y == pow(z, k*f**2, n)
                    direct = pow(y, f, n) == 1 and all(
                        gcd(pow(y, f//q, n)-1, n) == 1 for q in (2, p, *divisors))
                    assert verify(y, n, s, t, v, divisors) == direct
                    if direct:
                        positive = True
                        for q in (2, p, *divisors):
                            assert not verify(pow(y, q, n), n, s, t, v, divisors)
                        break
                assert positive == reference
                primes += positive
    assert (labels, primes, attempts, factor_checks) == (348, 17, 1105, 4_132_257)
    print("Labels, proven primes, seed checks, direct divisor checks",
          labels, primes, attempts, factor_checks)


def terminal_controls():
    controls = 0
    for d in (8, 24, 40, 56):
        for x in range(1, 7):
            for m, k, r in ((x*x, x**3, 0), (d*x*x, x, -x)):
                coefficient = d*m*m-2
                for _ in range(7):
                    k, r = coefficient*k-r, k
                    assert k*k+r*r-coefficient*k*r == m**3
                    assert (k+r) % m == 0
                    f = d*k
                    a = (k+r)//m
                    b = m*f-a
                    assert 0 < a <= b and (1+a*f)*(1+b*f) == 1+k*f**3
                    reduced, previous = k, r
                    while previous > 0:
                        reduced, previous = previous, coefficient*previous-reduced
                    assert previous in (0, -reduced)
                    controls += 1
    assert controls == 336
    print("Generated exceptional composite controls", controls)


def parameters():
    assert H+S < (1 << C)-1 and 3 <= C <= S
    assert T >= S+1
    assert START > 1 and START % 6 == 1 and 30 < S
    assert BITS == 332_192_811
    # (1-2^-S)^4 > 1/2.  One step below the integer v upper
    # endpoint also leaves enough margin to add the final 1.
    decimal = arb(2).log()/arb(10).log()
    assert (BITS-1)*decimal > 100_000_000
    assert (BITS+3)*decimal < 100_000_002
    producer = H+2*T+3*S
    print("Producer squares, verification spine, 2-adic exponent",
          producer+58, producer+59, T+S-1, H+3*T)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    started = process_time()
    parameters()
    checks()
    terminal_controls()
    prime_screen()
    print("CPU seconds", process_time()-started)
