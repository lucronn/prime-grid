"""Prime descendants of a Gaussian seed, with an exact Euler criterion."""
from collections import Counter
from math import gcd, isqrt, prod, sqrt
from time import process_time

import gmpy2
from flint import arb, ctx, fmpz

from grid_strip_holdout import small_primes


LIMIT = 1 << 24
FIRST = 166_096_347
LAST = 166_096_419


def advance(a, b, h):
    """Expand only a reduced label. The prize labels stay in sparse form."""
    assert a > 0 and a % 6 == 5 and b > 0 and b % 2 == 0 and b % 3
    parent = a*a+b*b
    assert h % 2 and parent < 1 << h
    real, imag = 1+(a << h), b << h
    n = real*real+imag*imag
    assert n == (parent << (2*h))+(a << (h+1))+1
    assert n % 12 == 5 and real % 6 == 5 and imag % 3
    prime = gmpy2.powmod(3, (n-1)//2, n) == n-1
    assert prime == bool(fmpz(n).is_prime())
    return real, imag, n, prime


def digit_count(parent, h):
    # P 2^(2h) < N < (P+1) 2^(2h).
    shift = 2*h*arb(2).log()
    low = (shift+arb(parent).log())/arb(10).log()
    high = (shift+arb(parent+1).log())/arb(10).log()
    digits = int(low.floor().unique_fmpz())+1
    assert high < digits
    return digits


def descendants():
    a, b = 5, 2
    assert fmpz(a*a+b*b).is_prime()
    for h, expected in ((9, 7_607_297), (45, 9_417_377_547_035_555_689_313_636_850_860_033)):
        a, b, parent, prime = advance(a, b, h)
        assert prime and parent == expected
        print("Prime parent a, b, norm", a, b, parent)
    assert (a, b) == (90_107_176_919_498_753, 36_028_797_018_963_968)
    assert digit_count(parent, FIRST-2) == 99_999_999
    # The first 35 odd shifts strictly over 100 million digits fail by 337.
    small = list(small_primes(337))
    excluded = Counter()
    for h in range(FIRST+2, LAST, 2):
        for p in small:
            r = pow(2, h, p)
            if ((1+a*r)**2+(b*r)**2) % p == 0:
                assert (parent*pow(2, 2*h, p)+a*pow(2, h+1, p)+1) % p == 0
                excluded[p] += 1
                break
        else:
            raise AssertionError(f"Missing exclusion for {h}")
    assert sum(excluded.values()) == 35
    print("First excluding primes", sorted(excluded.items()))
    wheel = gmpy2.primorial(1 << 20)
    assert b == 1 << 55
    for h, digits in ((FIRST, 100_000_000), (LAST, 100_000_043)):
        assert h % 2 and 2*a+1 < parent and h >= parent.bit_length()
        assert digit_count(parent, h) == digits
        r = gmpy2.powmod(2, h, wheel)
        assert gmpy2.gcd((parent*r+2*a)*r+1, wheel) == 1
        print("Screened shift, digits, Euler squares, set bits", h, digits,
              2*h+parent.bit_length()-2, parent.bit_count()+a.bit_count())
    count = 0
    for p in small_primes(LIMIT):
        count += 1
        r = pow(2, FIRST, p)
        assert (parent*r*r+2*a*r+1) % p
        t = (r << (LAST-FIRST)) % p
        assert (parent*t*t+2*a*t+1) % p
    assert count == 1_077_871
    print("Independent prime checks per label", count)


def parent_samples():
    wheel = prod(small_primes(257))
    # Entries are (parents screened, both screened, prime children).
    results = {
        17: ((49, 15, 2), (700, 155, 43)),
        19: ((653, 173, 41), (2543, 605, 142)),
        21: ((3841, 940, 199), (9212, 2234, 532)),
        23: ((19037, 4696, 1022), (33475, 8082, 1769)),
    }
    for h, expected in results.items():
        lower = 1 << (h-1)
        upper = (1 << h)-1
        totals = [[0, 0, 0], [0, 0, 0]]
        for a in range(5, isqrt(upper)+1, 6):
            for b in range(2, isqrt(upper-a*a)+1, 2):
                parent = a*a+b*b
                if parent < lower or not b % 3 or gcd(a, b) > 1 or gcd(parent, wheel) > 1:
                    continue
                row = totals[bool(fmpz(parent).is_prime())]
                _, _, child, prime = advance(a, b, h)
                survives = gcd(child, wheel) == 1
                assert survives or not prime
                row[0] += 1
                row[1] += survives
                row[2] += prime
        assert tuple(map(tuple, totals)) == expected
        (_, n0, x0), (_, n1, x1) = totals
        pooled = (x0+x1)/(n0+n1)
        delta = x1/n1-x0/n0
        z = delta/sqrt(pooled*(1-pooled)*(1/n0+1/n1))
        print("h, composite and prime parent groups, rate difference, reference SDs",
              h, totals, delta, z)


def local_check():
    for p in small_primes(97):
        if p == 2:
            continue
        for stages in ((9,), (9, 45, FIRST), (9, 45, LAST)):
            shifts = {0}
            s = total = 0
            factors = [pow(2, h, p) for h in stages]
            for index, h in enumerate(stages, start=1):
                total += h
                s = (s+pow(2, -total, p)) % p
                if index < len(stages):
                    shifts.add(s)
            size, dim = (p, 2) if p % 4 == 1 else (p*p, 1)
            eligible = hits = 0
            for a in range(p):
                for b in range(p):
                    x, y = a, b
                    for t in factors:
                        if (x*x+y*y) % p == 0:
                            break
                        x, y = (1+t*x) % p, t*y % p
                    else:
                        eligible += 1
                        hits += (x*x+y*y) % p != 0
            assert eligible == (size-len(shifts))**dim
            assert hits == (size-len(shifts | {s}))**dim
    log2 = arb(2).log()
    y = 1 << 33
    small = 2*arb(LIMIT)/(LIMIT-1)*(1/(31*log2)+(arb(31)/22).log())
    tail = arb(2)*(2*LAST+47)/(33*y)
    gain = (small+tail+arb(1)/LIMIT).exp()
    assert gain < arb("2.185")
    print("Local upper multiplier for three ancestors", gain.str(10))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.prec = 192
    ctx.threads = 1
    started = process_time()
    descendants()
    parent_samples()
    local_check()
    print("CPU seconds", round(process_time()-started, 3))
