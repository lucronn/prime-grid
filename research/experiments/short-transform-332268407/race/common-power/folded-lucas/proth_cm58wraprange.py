"""Check a range of Fourier trace singularities using a quadratic chirp convolution."""

from collections import Counter
from hashlib import sha256
from itertools import accumulate, product
from math import factorial, gcd, isqrt, prod
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly

from proth_cm58wrapchirp import FIRST, HIGH, M, N as OLD_N, T, lucas_pair, mask as prior_mask


N = 11_187_309
MASK_HASH = "0cef95ebddb4af240ece15e05e0173b3690c0bfad6b6bea0de9b681c13b1ab34"
PAIR_HASH = "f676eaaa2e35b56b21e8b47e49807e862178848b71d517d915c0b41f98bf47c5"


def search(live, report):
    """Enumerate even group orders whose residual factor after T is 2 through 49."""
    powers = []
    for prime, exponent in fmpz(T).factor():
        minimum = 1 if prime == 2 else 0
        powers.append([int(prime)**j for j in range(minimum, exponent+1)])
    even = [prod(parts) for parts in product(*powers)]
    assert HIGH == 947_918_838 and 49*T+1 < 2**64
    hits = []
    total = tested = eligible = raw = 0
    for e in even:
        unused = T // e
        for r in range(max(2, HIGH//e), 50):
            if gcd(r, unused) != 1:
                continue
            for sign in (1, -1):
                p = r*e + sign
                if p <= HIGH:
                    continue
                total += 1
                if not fmpz(p).is_prime():
                    continue
                tested += 1
                if fmpz(-58).jacobi(p) != 1 or fmpz(-62).jacobi(p) != sign:
                    continue
                eligible += 1
                root = int(fmpz(-pow(29*pow(2, M, p), -1, p) % p).sqrtmod(p))
                for s in (root, p-root):
                    i, rem = divmod(s-FIRST, 6)
                    if not rem and 0 <= i < len(live):
                        raw += 1
                        if live[i]:
                            hits.append((i, p))
    hits.sort()
    digest = sha256()
    for i, p in hits:
        digest.update(i.to_bytes(4, 'little') + p.to_bytes(8, 'little'))
    assert digest.hexdigest() == PAIR_HASH
    if report:
        print("Candidates, primes, eligible, raw, hits", total, tested, eligible, raw, len(hits))
        print("Pair hash", digest.hexdigest())
    return hits


def power_trace(trace, j, n):
    """v^j+v^-j in a quadratic algebra with v+v^-1=trace."""
    a, b = 2, trace
    for bit in bin(j)[2:]:
        middle = (a*b-trace) % n
        if bit == "0":
            a, b = (a*a-2) % n, middle
        else:
            a, b = middle, (b*b-2) % n
    return a


def scaled_coefficients(trace, radius, n):
    """The centered product Q, multiplied by its denominator to avoid inversions."""
    values = [2, trace]
    for _ in range(radius):
        values.append((trace*values[-1]-values[-2]) % n)
    suffix = [1]*(radius+1)
    for j in range(radius, 0, -1):
        suffix[j-1] = suffix[j]*(2-values[j]) % n
    coefficients = [-suffix[0] % n]
    numerator = -1
    for j in range(1, radius+1):
        numerator = numerator*(values[-1]-values[-1-j]) % n
        coefficients.append(numerator*suffix[j] % n)
    # P is anti-reciprocal. Multiply by (1-Y^-1) and center at zero.
    polynomial = [0] + coefficients + [-x for x in reversed(coefficients)] + [0]
    return [(x-y) % n for x, y in zip(polynomial, polynomial[1:])], suffix[0]


def multiply(x, y, trace, n):
    a, b = x
    c, d = y
    return (a*c-b*d) % n, (a*d+b*c+trace*b*d) % n


def conjugate(x, trace, n):
    a, b = x
    return (a+trace*b) % n, (-b) % n


def grid(trace, radius, height, n):
    """Return all scaled Q(z^(bi)) with three integer polynomial products."""
    half = radius+1
    coefficients, scale = scaled_coefficients(trace, radius, n)
    step = (1, 0)
    for _ in range(2*radius+1):
        step = -step[1] % n, (step[0]+trace*step[1]) % n
    phases = [(1, 0)]
    power = (1, 0)
    for _ in range(height+half):
        phases.append(multiply(phases[-1], power, trace, n))
        power = multiply(power, step, trace, n)

    def phase(t):
        return phases[t if t >= 0 else 1-t]

    left = []
    for t in range(half, -half-1, -1):
        c, d = conjugate(phase(t), trace, n)
        coeff = coefficients[t+half]
        left.append((c*coeff % n, d*coeff % n))
    right = [phase(t) for t in range(1-half, height+half+1)]
    a, b = [fmpz_poly(list(column)) for column in zip(*left)]
    c, d = [fmpz_poly(list(column)) for column in zip(*right)]
    ac = a*c
    bd = b*d
    cross = (a+b)*(c+d)-ac-bd
    results = []
    for i in range(1, height+1):
        pos = 2*half+i-1
        value = (int(ac[pos]-bd[pos]) % n, (int(cross[pos])+trace*int(bd[pos])) % n)
        real, imag = multiply(value, conjugate(phase(i), trace, n), trace, n)
        assert imag == 0
        results.append(real)
    return results, scale


def fast_product(trace, radius, height, n):
    values, _ = grid(trace, radius, height, n)
    acc = 1
    for value in values:
        acc = (acc*value) % n
    return acc*acc % n


def direct_product(trace, radius, height, n):
    """Check every unscaled factor. Return the original and scaled products."""
    stride = 2*radius+1
    limit = stride*height+radius
    a, b = 2, trace
    prefix = centers = tail = 1
    for j in range(1, limit+1):
        if j <= radius:
            prefix = prefix*(2-b) % n
        else:
            tail = tail*(b-2) % n
            if j % stride == 0:
                centers = centers*(b-2) % n
        a, b = b, (trace*b-a) % n
    return ((-1)**radius*prefix*tail) % n, pow(prefix, 2*height, n)*tail*centers % n


def check_grid():
    checks = blocked = 0
    for n in (9, 25, 31, 35, 59, 233, 15_125, 237_569):
        for trace in (0, 1, 2, n-2, 5, 11, 19, -60 % n):
            for radius, height in ((1,1), (2,3), (3,2), (4,5), (9,4)):
                rows, scale = grid(trace, radius, height, n)
                expected = []
                for i in range(1, height+1):
                    center = power_trace(trace, (2*radius+1)*i, n)
                    terms = [center-power_trace(trace, j, n) for j in range(1, radius+1)]
                    expected.append(scale*(center-2)*prod(terms) % n)
                assert rows == expected
                raw, scaled = direct_product(trace, radius, height, n)
                assert prod(rows)**2 % n == scaled
                assert gcd(n, scaled) % gcd(n, raw) == 0
                assert pow(raw, 2*height, gcd(n, scaled)) == 0
                blocked += gcd(scale, n) != 1
                checks += 1
    print("Grid checks, nonunit scales", checks, blocked)


def support_constants():
    """Bound the L-value near one, and the partial Euler product at one."""
    character = [int(fmpz(-58).jacobi(j)) if j % 2 else 0 for j in range(232)]
    partial = list(accumulate(character[1:]+character[:1]))
    assert partial[-1] == 0 and max(partial) == 8 and min(partial) == -4
    at_one = sum(arb(character[j % 232])/j for j in range(1, 2321))
    assert at_one-arb(8)/2320 > arb(2)/5
    upper = arb(8)/2320
    sigma = arb(1011)/1000
    for j in range(1, 2320):
        a = partial[(j-1) % 232]
        if j < 3:
            assert a >= 0
            upper += a*sigma/(j*(j+1))
        elif a >= 0:
            upper += arb(a)/(j*(j+1))
        else:
            upper += a*(arb(j)**(-sigma)-arb(j+1)**(-sigma))
    assert upper < arb(43)/100
    limit = 10**6
    sieve = bytearray([1])*(limit+1)
    for p in range(2, isqrt(limit)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes((limit-p*p)//p+1)
    total = 0
    scale = 10**12
    for p in range(2, limit+1):
        if sieve[p]:
            symbol = character[p % 232]
            for j in range(1, 6):
                if p**j <= 2**70:
                    total += scale*(1+symbol**j)//(j*p**j)
    assert total > 231*scale//100
    print("L upper, partial Euler log lower", upper, total/scale)


def gains():
    support_constants()
    assert 25*32768 < 2**20
    limits = (49, 2**40, 2**4096, 2**1_000_000, 2**3_500_000)
    ceilings = (9, 13, 449, 105_457, 369_056)
    for limit, ceiling in zip(limits, ceilings, strict=True):
        y = (3*T*limit*(limit+1)//2).bit_length()
        assert y >= 70
        log_x = y*arb(2).log()
        delta = min(arb(11)/1000, 6/log_x)
        z = delta*log_x
        integral = sum((-1)**(j+1)*z**j/(j*factorial(j)) for j in range(1, 36))
        loss = arb(32769)/32767*(40*z/y+integral)
        split_primes = ((1+1/delta)*arb(43)/100).log()-arb(231)/100+loss
        tail = arb(2001)/(1000*y)
        conversion = arb(HIGH)/(HIGH-2)
        gain = (conversion*split_primes+tail).exp()
        assert gain < ceiling
        print("Limit bits, y, modeled gain upper", limit.bit_length(), y, gain)
    for gates in (2_000_000, 7_000_000):
        assert 136*gates < 2**59
    prior = arb(178825)/(100000*N)
    attempts = -arb(2).log()/(-prior).log1p()
    required = 1-arb(2)**(-arb(1)/12)
    odds = required*(1-prior)/(prior*(1-required))
    assert 4_336_335 < attempts < 4_336_336 and odds > 372_001
    print("Modeled attempts before rounding, required odds multiplier", attempts, odds)


def bench():
    for m in (127, 511):
        n = 1+(29 << m)
        trace = power_trace(-60, T//2, n)
        for radius in (4, 64, 256):
            height = 2*radius+1
            fast, slow = [], []
            for _ in range(3):
                start = process_time()
                result = fast_product(trace, radius, height, n)
                middle = process_time()
                raw, scaled = direct_product(fmpz(trace), radius, height, fmpz(n))
                end = process_time()
                assert result == scaled and gcd(n, result) % gcd(n, raw) == 0
                fast.append(middle-start)
                slow.append(end-middle)
            print("m, limit, grid ms, direct ms, ratio", m, height**2+radius,
                  round(median(fast)*1000, 3), round(median(slow)*1000, 3),
                  round(median(slow)/median(fast), 2))


def reduced():
    small = prod(p for p in range(2, 1025) if fmpz(p).is_prime())
    for m in (55, 111, 223, 447):
        counts = Counter()
        filter_time = proth_time = survivor_time = 0.0
        for i in range(256):
            s = FIRST+6*i
            n = 1+((29*s*s) << m)
            if gcd(n, small) != 1:
                continue
            start = process_time()
            trace = power_trace(-60, T//2, n)
            initial = gcd(n, trace-2)
            factor = initial if initial > 1 else gcd(n, fast_product(trace, 4, 5, n))
            filter_time += process_time()-start
            modulus = fmpz(n)
            start = process_time()
            prime = pow(fmpz(3), (modulus-1)//2, modulus) == modulus-1
            duration = process_time()-start
            proth_time += duration
            if factor == 1:
                survivor_time += duration
            assert prime == (pow(3, (n-1)//2, n) == n-1)
            assert bool(fmpz(n).is_prime()) == prime
            raw, scaled = direct_product(trace, 4, 5, n)
            assert 1 <= factor < n and n % factor == 0
            assert (factor > 1) == (gcd(n, raw) > 1) == (gcd(n, scaled) > 1)
            if prime:
                assert factor == 1
                counts["prime"] += 1
            elif initial > 1:
                counts["initial"] += 1
            elif factor > 1:
                counts["additional"] += 1
            else:
                counts["miss"] += 1
        times = (filter_time, proth_time, filter_time+survivor_time)
        print("Reduced m, counts, filter ms, Proth ms, combined ms", m, counts,
              *[round(1000*t, 3) for t in times])


def short_check():
    index, p, length = 39_649_455, 3_760_495_201, 2_089_164
    s = FIRST + 6*index
    a = abs(lucas_pair(length//4, -60)[0])
    g = a.gcd(1+29*s*s*pow(fmpz(2), M, a))
    sign = fmpz(1+29*s*s*pow(2, M, 31)).jacobi(31)*fmpz(-62).jacobi(g)
    assert a.bit_length() == 3_084_901 and g == p and sign == -1
    print("Exact trace at index, length, value", index, length, sign*g)


def exclude(live, report=False):
    assert live.count(1) == OLD_N
    hits = search(live, report)
    assert len(hits) == OLD_N - N
    counts = Counter()
    for i, p in hits:
        assert live[i] and fmpz(p).is_prime()
        s = FIRST+6*i
        check = (1+29*s*s*pow(2, M, p*p)) % (p*p)
        assert check != 0 and check % p == 0
        trace = power_trace(-60, T//2, p)
        first = next(r for r in range(1, 50) if power_trace(trace, r, p) == 2)
        assert lucas_pair(first*T//4, -60, p)[0] == 0
        counts[first] += 1
        live[i] = 0
    assert live.count(1) == N and sha256(live).hexdigest() == MASK_HASH
    if report:
        modulus = prod(p*p for _, p in hits)
        trace = power_trace(-60, T//2, modulus)
        raw, scaled = direct_product(trace, 4, 5, modulus)
        assert raw == scaled == fast_product(trace, 4, 5, modulus) == 0
        print("Residual orders, verification bits", counts, modulus.bit_length())
        print("Largest p", max(p for _, p in hits))
        print("Live, excluded, SHA-256", N, len(live)-N, MASK_HASH)
    return live


def mask():
    return exclude(prior_mask())


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    check_grid()
    reduced()
    bench()
    gains()
    short_check()
    exclude(prior_mask(), report=True)
    print("CPU seconds", process_time()-start)
