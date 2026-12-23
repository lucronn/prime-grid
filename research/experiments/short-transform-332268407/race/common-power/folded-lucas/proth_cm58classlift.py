"""Check folded cyclotomic orders and the repeated-factor screen."""

from collections import Counter
from itertools import product
from math import gcd, prod
from time import process_time

from flint import ctx, fmpz


def v2(x):
    assert x
    return (x & -x).bit_length()-1


def factors(n):
    return [(int(p), int(e)) for p, e in fmpz(n).factor()]


def divisors(fs):
    powers = [[p**i for i in range(e+1)] for p, e in fs]
    return [prod(p) for p in product(*powers)]


def r(p):
    return 1 << (v2(p*p-1)-3)


def orders(fs):
    total = sum(r(p) for p, e in fs)
    parity = Counter(r(p) for p, e in fs if p % 12 in (5, 7))
    largest = max((d for d, count in parity.items() if count % 2), default=0)
    local = 4*(total-largest)+2 if largest else 4*total
    raw = sum(r(p)*((1 << v2(e+1))-1) for p, e in fs)
    return total, local, raw


def multiply(a, b):
    value = 0
    while b:
        value ^= a << v2(b)
        b &= b-1
    return value


def divide(a, b):
    result = 0
    while a:
        k = a.bit_length()-b.bit_length()
        assert k >= 0
        result |= 1 << k
        a ^= b << k
    return result


def translate(a):
    """Bitset Pascal transform for f(1+W) over F2."""
    size = 1 << (a.bit_length()-1).bit_length()
    mask = (1 << size)-1
    shift = 1
    while shift < size:
        a ^= (a >> shift) & (mask//((1 << shift)+1))
        shift *= 2
    return a


def first_odd(a):
    return v2(a & (((1 << (2*a.bit_length()))-1)//3 << 1))


def folded_test(limit):
    old, value = 1, 3
    raw = {1: 1}
    primitive = {1: 1}
    stats = Counter()
    for n in range(3, limit+1, 2):
        raw[n] = value
        old, value = value, (value << 1) ^ old
        if n % 3 == 0:
            continue
        fs = factors(n)
        ds = divisors(fs)
        c = raw[n]
        all_terms = 1
        for d in ds:
            if d != n:
                c = divide(c, primitive[d])
            all_terms = multiply(all_terms, raw[d])
        primitive[n] = c
        total, local, complete = orders(fs)
        assert v2(c ^ 1) == (total if len(fs) == 1 else 2*total-1)
        assert first_odd(c) == 2*total-1
        stats["folded"] += 1
        if complete:
            assert first_odd(all_terms) == 2*complete-1
            stats["all divisors"] += 1
        if len(fs) > 1:
            assert first_odd(translate(c))-1 == local
            stats["multifactor"] += 1
        if n % 24 == 17:
            assert (translate(c) >> 1 & 1) == (len(fs) == 1)
            stats["prime sign"] += 1
    print("Independent F2 polynomial checks", dict(stats))


def shifted_integer(n, center):
    """Raw recurrence at W=center+Y, with integral coefficients."""
    a, b = [1], [1+center, 1]
    for _ in range((n-1)//2):
        c = [0]*(len(b)+1)
        for i, t in enumerate(b):
            c[i] += center*t
            c[i+1] = t
        for i, t in enumerate(a):
            c[i] -= t
        a, b = b, c
    return a


def lifts():
    count = 0
    for m in range(4, 9):
        for n in (1, 5, 7, 11):
            for center in (0, 1):
                a = shifted_integer(n, center)
                b = shifted_integer(n+3*2**m, center)
                delta = b.copy()
                for i, t in enumerate(a):
                    delta[i] -= t
                # (center+Y)(a'b-b'a) gives the log derivative difference
                # after clearing the denominator, a unit at both centers.
                euler = [0]*(len(a)+len(b))
                for i, x in enumerate(a):
                    for j, y in enumerate(b):
                        term = (i-j)*x*y
                        euler[i+j] += term
                        if center and i+j:
                            euler[i+j-1] += term
                for bits in range(1, m-2):
                    modulus = 1 << bits
                    raw = next(i for i, x in enumerate(delta) if x % modulus)
                    log = next(i for i, x in enumerate(euler) if x % modulus)
                    assert raw == 1 << (m-bits-1+center)
                    assert log == (1 << (m-bits+center))-(1-center)
                    count += 1
    print("Raw and logarithmic integer lift pairs", count)


def controls():
    stats = Counter()
    leaks = [0]*18
    widths = [0]*9
    bad = []
    for i in range(11_071):
        n = 1+58*((3073+6*i) << 9)**2
        fs = factors(n)
        prime = len(fs) == 1 and fs[0][1] == 1
        stats["prime"] += prime
        ds = divisors(fs)
        _, _, complete = orders(fs)
        # Fold modulo 2^10, identifying opposite residues, with 256 classes.
        histogram = set()
        for d in ds:
            a = min(d % 1024, -d % 1024)
            histogram ^= {a}
        assert (not histogram) == (complete >= 256)
        if prime:
            assert not histogram
        else:
            for j in range(len(widths)):
                widths[j] += complete >= 1 << j
        if len(ds) % 4 == 2 and not prime:
            stats["raw false"] += 1
            mask = layer_mask(n, ds)
            for h in range(3, 21):
                leaks[h-3] += clip(mask, h) == 0
            bit = sum(j for j in range(mask.bit_length()) if mask >> j & 1) % 2
            if not bit:
                bad.append((i, fs))
    print("Reduced labels", dict(stats), "remaining false", bad)
    print("Clipped layers, h=3 through 20", leaks)
    print("Folded histogram false passes, 1 through 256 bins", widths)


def layer_mask(n, ds):
    cap = v2(n*n-1)
    mask = 0
    for d in ds:
        if d == 1 or d*d >= n:
            continue
        level = min(cap, v2(d*d-1))
        assert level == min(cap, v2((n//d)**2-1))
        mask ^= 1 << level
    return mask


def clip(mask, h):
    return mask % (1 << h) | ((mask >> h).bit_count() % 2 << h)


def repeated():
    tested = failed = 0
    for p, a, b, c, e in product((17, 41, 89, 113), range(3), range(4), range(4), range(2)):
        fs = [(p, 4*a+1), (5, 2*b), (7, 2*c), (11, 2*e)]
        n = prod(q**v for q, v in fs)
        r = p**a*5**b*7**c*11**e
        ds = divisors(fs)
        mask = layer_mask(n, ds)
        for h in range(3, v2(n*n-1)+1):
            short = clip(mask, h)
            assert (short == 0) == (r*r % 2**h == 1)
            if short:
                assert v2(short) == v2(r*r-1)
            tested += 1
            failed += not short and r > 1
    print("Prime-shape examples, cutoff checks, composite leaks at tested cutoffs", 384, tested, failed)


def sharp_example():
    u = 112
    for k in range(1, 1000, 2):
        q = 1+(k << 33)
        if fmpz(q).is_prime() and fmpz(-58).jacobi(q) == 1:
            break
    else:
        raise AssertionError("control prime missing")
    root = int(fmpz(-pow(58, -1, q) % q).sqrtmod(q))
    root += q*(-(1+58*root*root)//q * pow(116*root, -1, q) % q)
    start = (root*pow(2, -u, q*q)-1)*pow(6, -1, q*q) % (q*q)
    for j in range(2000):
        s = 1+6*(start+j*q*q)
        n = 1+58*(s << u)**2
        p, rem = divmod(n, q*q)
        assert not rem and 29*s*s < 1 << (2*u+1)
        if fmpz(p).is_prime():
            mask = layer_mask(n, divisors([(q, 2), (p, 1)]))
            assert mask == (1 << 34)+(1 << 35)
            print("Sharp exception u, s, q, p", u, s, q, p)
            return
    raise AssertionError("control cofactor missing")


def progression():
    """Independent Lambert extraction by sieving two residue classes per level."""
    limit = 16_383
    h = 7
    values = [0]*(limit+1)
    for j in range(3, h+1):
        period = 1 << (j if j < h else j-1)
        middle = period//2 if j < h else 0
        for sign in (-1, 1):
            start = (middle+sign) % period
            start += period*((2-start)*pow(period, -1, 3) % 3)
            for d in range(start, limit+1, 3*period):
                for n in range(d, limit+1, d):
                    values[n] ^= 1 << j
    labels = 0
    for n in range(17, limit+1, 24):
        if v2(n*n-1) >= h:
            actual = clip(layer_mask(n, divisors(factors(n))), h)
            assert actual == (values[n] ^ (1 << h))
            labels += 1
    print("Lambert progression checks", labels)


def descent():
    m, s, steps = 332_192_807, 83_073_797, 812
    h = 4*s-m
    assert h == 102_381 and 0 <= h <= s and m % 3
    assert h >= 6+63*(2*steps+1)
    assert (h-126)*steps >= 65+s-h
    assert m+63 < 4*(s-2)
    for h, target in ((34, 36), (66, 98)):
        q = 1 << (h-1)
        assert (5*2**(26+target))**20 < (q-1)**39
    assert 7*2**(26+37) < (2**33-2)**2


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    folded_test(2047)
    lifts()
    controls()
    descent()
    progression()
    repeated()
    sharp_example()
    print("Total internal CPU", round(process_time()-start, 6))
