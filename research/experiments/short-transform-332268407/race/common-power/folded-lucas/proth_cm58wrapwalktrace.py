"""Low-bit multiplication-walk traces and a truncated pooled zero test."""

from collections import Counter
from fractions import Fraction
from math import gcd, prod
from random import Random
from statistics import median
from time import process_time

from flint import ctx, fmpz

from proth_cm58wrapgate import MOMENTS, decode, weight


M = 332_192_807
N = 11_186_716
WIDTH = M+63
CAP = WIDTH//29
PRECISION = 189_824_498
LIMB = 128


def valuation(x):
    assert x
    return (x & -x).bit_length()-1


def constants():
    assert CAP < 2**24 and 2*(M//2)-24 > 63
    # Only Omega = 2 and Omega = 4 need the refined size bounds.
    assert (M+87)//2+24 <= PRECISION < M
    assert all(2*b <= max(5, 2**(b-1))+1 for b in range(2, 25))
    assert M % 3 and M > 384 and 2*((2*M+127)//7)+2 == PRECISION
    assert 3*((3*M+198)//16)+3 <= PRECISION
    x = 1 << 160
    assert (x-161)//160-2**151 > 2**152
    assert N*((WIDTH+CAP)//151) < 2**45
    assert MOMENTS*2**LIMB < 2**151
    print("Precision, max Omega, bad-prime bound", PRECISION, CAP, N*((WIDTH+CAP)//151))


def parity_polynomial(b):
    """Sum (-2)^(j-1) binom(X,j) over 1 <= j <= b, modulo 2^b."""
    term = [Fraction(1)]
    total = [Fraction(0)]*(b+1)
    for j in range(1, b+1):
        nxt = [Fraction(0)]*(j+1)
        for k, a in enumerate(term):
            nxt[k] -= (j-1)*a/j
            nxt[k+1] += a/j
        term = nxt
        for k, a in enumerate(term):
            total[k] += (-2)**(j-1)*a
    modulus = 1 << b
    coeffs = [a.numerator*pow(a.denominator, -1, modulus) % modulus for a in total]
    for x in range(128):
        assert sum(c*pow(x, j, modulus) for j, c in enumerate(coeffs)) % modulus == x % 2
    return coeffs


def scan(n):
    """One loop over matrix rows. No factorization provided."""
    counts = Counter(gcd(x, n) for x in range(1, n))
    return [g*m for g, m in counts.items()]


def factored(n, factors, t, mod):
    """Independent expression for C_t = n^t (Tr B^t - 1)."""
    trace = 1
    for p, a in factors:
        term = 1+a*pow((p-1)*pow(p, -1, mod), t, mod)
        trace = trace*term % mod
    return pow(n, t, mod)*(trace-1) % mod


def extraction(factors, coeff, values=None):
    r = min(valuation(p-1) for p, _ in factors)
    count = sum(a for p, a in factors if valuation(p-1) == r)
    b = valuation(count)+1
    modulus = 1 << (b+r*b)
    n = prod(pow(p, a, modulus) for p, a in factors) % modulus
    low = []
    for t in range(1, b+1):
        c = factored(n, factors, t, modulus)
        if values is not None:
            assert c == sum(pow(z, t, modulus) for z in values) % modulus
        assert c % (1 << (r*t)) == 0
        low.append(c >> (r*t))
    assert sum(c*v for c, v in zip(coeff[b][1:], low)) % (1 << b) == count % (1 << b)
    return b


def shared_bits():
    # The independent Paley diffusion control, with an entirely different kernel.
    n = 1+(29*(3073+6*6_123_896)**2 << 125)
    prime = 1+(29*(3073+6*6_138_463)**2 << 125)
    ps = (40961, 557057, 72997506231664763497422044328369315844120577)
    assert prod(ps) == n and all(fmpz(p).is_prime() for p in (*ps, prime))
    assert [valuation(p-1) for p in ps] == [13, 15, 13]
    values = [factored(n, [(p, 1) for p in ps], t, 1 << 28) for t in range(1, 25)]
    assert values == [1 << 27]*2+[0]*22
    print("Matched low bits, composite and prime", 27, n.bit_length(), prime.bit_length())


def size_checks():
    checked = Counter()
    for m in (11, 13, 15, 17, 19):
        for k in range(1, 512, 2):
            n = 1+(k << m)
            ps = [int(p) for p, a in fmpz(n).factor() for _ in range(a)]
            count = len(ps)
            if count not in (2, 4):
                continue
            r = min(valuation(p-1) for p in ps)
            x = 1 << r
            if count*r > m:
                continue
            oddparts = [(p-1)//x for p in ps]
            z, rem = divmod(sum(oddparts), x)
            assert not rem
            rest = oddparts[:-1]
            height = k.bit_length()
            assert (z*prod(rest) << ((count+1)*r)) < count << (m+height)
            if count == 2:
                mod = 1 << min(r, m-2*r)
                assert (z-rest[0]**2) % mod == 0
                assert z != rest[0]**2 or m == 3*r
                if m % 3:
                    assert min(r, m-2*r) < 2*(m+height+1-3*r)
            else:
                h = [1, 0, 0, 0]
                for u in rest:
                    for i in range(1, 4):
                        h[i] += h[i-1]*u
                assert (z-h[2]+x*h[3]) % (x*x) == 0
                assert 16*r < 3*(m+height+2)+4
            checked[count] += 1
    print("Scaled size checks by Omega", dict(checked))


def controls():
    coeff = {b: parity_polynomial(b) for b in range(1, 25)}
    for b in range(1, 25):
        # These compressed prime powers exercise every cancellation precision.
        assert extraction([(3, 1 << (b-1))], coeff) == b
    values = [1+(k << m) for m in range(3, 14)
              for k in range(1, 1 << m, 2)
              if 1+(k << m) <= 25000 and (1+(k << m)) % 24 == 17]
    data = []
    checks = 0
    misses = []
    for n in values:
        rows = scan(n)
        factors = [(int(p), int(a)) for p, a in fmpz(n).factor()]
        extraction(factors, coeff, rows)
        m = valuation(n-1)
        prime = bool(fmpz(n).is_prime())
        assert prime == (pow(3, (n-1)//2, n) == n-1)
        residual = sum(rows)-(n-1)
        assert (residual == 0) == prime
        if len(factors) == 2 and all(a == 1 for p, a in factors):
            assert residual == 2*prod(p-1 for p, a in factors)
        tests = []
        for t in range(1, 25):
            c = sum(pow(z, t, 1 << m) for z in rows) % (1 << m)
            assert c == factored(n, factors, t, 1 << m)
            tests.append(c)
            checks += 1
        if not prime and not any(tests):
            misses.append(n)
        data.append((n, residual, prime))
    print("Inputs, primes, trace comparisons, small-M collisions",
          len(data), sum(p for _, _, p in data), checks, misses)
    return data


def random_prime():
    rng = Random(20261228)
    while True:
        q = rng.randrange(2**151+1, 2**160, 2)
        if fmpz(q).is_prime():
            return q


def readout(pairs, q):
    """P and three logarithmic derivative numerators, through degree 12."""
    poly = [1]+[0]*MOMENTS
    nums = [[0]*(MOMENTS+1) for _ in range(3)]
    for index, residual in pairs:
        w = weight(index)
        assert 0 <= w < 1 << (3*LIMB)
        for k, row in enumerate(nums):
            limb = (w >> (k*LIMB)) % (1 << LIMB)
            for j in range(MOMENTS, 0, -1):
                row[j] = (residual*row[j]+row[j-1]+limb*poly[j-1]) % q
        for j in range(MOMENTS, 0, -1):
            poly[j] = (residual*poly[j]+poly[j-1]) % q
        poly[0] = residual*poly[0] % q
    first = next((k for k, c in enumerate(poly) if c), None)
    if first is None:
        return None
    inverse = pow(poly[first], -1, q)
    total = sum((row[first]*inverse % q) << (k*LIMB) for k, row in enumerate(nums))
    count, roots = decode(total)
    assert count == first
    return roots


def pooled(data):
    q = random_prime()
    marked = [(67_108_863-193*i, residual, prime)
              for i, (_, residual, prime) in enumerate(data)]
    positives = [(i, x) for i, x, p in marked if p]
    negatives = [(i, x) for i, x, p in marked if not p]
    for k in range(14):
        pairs = positives[:k]+negatives
        result = readout(pairs, q)
        assert result == (sorted(i for i, _ in positives[:k]) if k <= 12 else None)
    # A collision includes one extra candidate without losing any true prime.
    assert readout([(7, 0), (8, q), (9, 3)], q) == [7, 8]
    print("Prime modulus, counts checked, injected collision", q, 14, 1)


def timings(data):
    def trace(n):
        return sum(scan(n)) == n-1

    def direct(n):
        return pow(3, (n-1)//2, n) == n-1

    for method, repeats in ((trace, 1), (direct, 50)):
        elapsed = []
        for _ in range(3):
            start = process_time()
            for _ in range(repeats):
                assert all(method(n) == prime for n, _, prime in data)
            elapsed.append((process_time()-start)/repeats)
        print(method.__name__, "median ms", 1000*median(elapsed))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    constants()
    shared_bits()
    size_checks()
    data = controls()
    pooled(data)
    timings(data)
    print("CPU", process_time()-start)
