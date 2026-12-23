"""Small-wheel census, local products and proof prices for the Proth line."""

from collections import Counter
from fractions import Fraction as Q
from math import factorial, gcd, prod
from time import process_time

from flint import arb, ctx

from cf_sieve import prime_quotients
from cycle_bit import SQUARE_SECONDS
from structure import primes_through


K_BITS = 83_048_208
B = 1 << 20
W = 1 << 23


def initial_slope(z):
    t0, = (t for t in range(1, 18, 2) if z*t % 9 == 2)
    return t0


def census():
    primes = primes_through(B)
    counts, sums = prime_quotients(20)
    assert len(primes) == counts[B] and sum(primes) == sums[B]
    inv = arb(2)
    split_product = arb(1)
    wheel_log = arb(0)
    l9 = 1
    residues = Counter()
    root2 = arb(2).sqrt()
    ell = (1+root2).log()/root2
    tail = arb.pi()**2/(8*ell)
    for p in primes[1:]:
        residues[p % 8] += 1
        chi = 1 if p % 8 in (1, 7) else -1
        assert pow(2, (p-1)//2, p) == chi % p
        assert pow(2, 2*K_BITS+1, p) != 1
        inv *= arb(p)/(p-1)
        tail *= arb(p+chi)/p
        if chi == 1:
            split_product *= arb(p+1)/(p-1)
            wheel_log += arb(p).log()
            l9 = l9*p % 9
    constant = arb.pi()**2*split_product/(4*ell)
    assert constant.overlaps(inv*tail)
    bits = wheel_log/arb(2).log()
    width = K_BITS-int(bits.ceil().unique_fmpz())-6
    assert width > 82_000_000
    z9 = pow(2, K_BITS, 9)*l9 % 9
    print("Odd prime counts, split", dict(sorted(residues.items())), residues[1]+residues[7])
    print("Log2 L, L and Z modulo nine, t0, log2 R", bits.str(19), l9, z9, initial_slope(z9), width)
    print("Wheel inverse, projective tail, product", inv.str(17), tail.str(17), constant.str(17))
    return constant


def miniature():
    stats = Counter()
    for k, cutoff in ((12, 7), (15, 7), (18, 7), (15, 17), (18, 17), (21, 17)):
        wheel = primes_through(cutoff)[1:]
        split = prod(p for p in wheel if p % 8 in (1, 7))
        z = (1 << k)*split
        x = 1 << (2*k+1)
        a = x-1
        t0 = initial_slope(z)
        length = 1 << (k-split.bit_length()-6)
        for p in primes_through(127)[1:]:
            roots = sum((a*a-2*(z*(t0+18*i))**2) % p == 0 for i in range(p))
            if p <= cutoff or p % 8 not in (1, 7):
                assert roots == 0
            elif a % p == 0:
                assert roots == 1
                stats["merged roots"] += 1
            else:
                assert roots == 2
            stats["local counts"] += 1
        for i in range(length):
            t = t0+18*i
            n = a*a-2*(z*t)**2
            h = x-2-(split*t)**2
            assert h % 2 and 0 < h < x and n == 1+x*h and n % 9 == 2
            assert gcd(n, prod(wheel)) == 1
            assert 32*split*t < 9*(1 << k)
            assert (1 << (4*k+1)) < n < (1 << (4*k+2))
            e = (n-1)//4
            assert e.bit_length() == 4*k and e.bit_count()-1 <= 2*k
            assert (pow(2, e, n) == n-1) == (pow(3, 2*e, n) == n-1)
            stats["positions"] += 1
            stats["imprimitive inputs"] += gcd(a, t) > 1
    assert stats["merged roots"] and stats["imprimitive inputs"]
    print("Miniature checks", dict(stats))


def local_band(constant):
    log2 = arb(2).log()
    reference = constant/((4*K_BITS+2)*log2)
    # The prior order estimate applies at 2^25 even after shrinking the wheel.
    exception = arb(".00003714")
    low = reference*(1-arb(2)/B)
    high = constant*exception.exp()/((4*K_BITS+1)*log2)
    gcd_loss = exception+arb(2)**-100
    conditioned = high/(1-gcd_loss)
    for left, right in ((".87", "1.05"), (".88", "1.04")):
        assert arb(left) < W*low < W*high < W*conditioned < arb(right)
    print("Reference, raw rate limits", reference.str(15), low.str(15), high.str(15))
    print("Raw mean limits, conditioned upper, gcd count cap",
          (W*low).str(15), (W*high).str(15), (W*conditioned).str(15), (W*gcd_loss).str(13))
    # Uniform index, additional split sieve through 2^25, Bonferroni to 11/10.
    mass = (arb(25)/20).log()
    error = 12*arb("2.072")/(arb(B).sqrt()*20*log2)
    upper = mass+error
    truncation = upper**11/factorial(11)+arb(2)**-100
    survive_low = (-upper/(1-arb(2)/B)).exp()-truncation
    survive_high = (error-mass).exp()+truncation
    old_reference = arb("1.34042580e-7")
    assert low/survive_high < old_reference < high/survive_low
    print("Extra sieve survival, implied screened rate limits", survive_low.str(13),
          survive_high.str(13), (low/survive_high).str(13), (high/survive_low).str(13))
    return low, high


def prices(low, high):
    attempts = []
    log2 = arb(2).log()
    for p in (high, low):
        log_miss = (1-p).log()
        n = int((-log2/log_miss).ceil().unique_fmpz())
        assert (n-1)*log_miss > -log2 > n*log_miss
        attempts.append(n)
        print("Median tests, hit by W", n, (1-(W*log_miss).exp()).str(14))
    day = 86_400
    for extra in (Q(), Q(1, 1000), SQUARE_SECONDS):
        path = (4*K_BITS-1)*SQUARE_SECONDS+2*K_BITS*extra
        years = [(75*day+Q(n, 1000)+(n+1)*path)/(365*day) for n in attempts]
        reserve = 290*day-Q(W, 1000)
        fits = int(reserve//path)-1
        assert min(years) > 1
        print("Doubling seconds, path days, direct T4 years, W residual days, attempts",
              float(extra), float(path/day), *map(float, years), float((reserve-2*path)/day), fits)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    miniature()
    prices(*local_band(census()))
    print("CPU seconds", process_time()-start)
