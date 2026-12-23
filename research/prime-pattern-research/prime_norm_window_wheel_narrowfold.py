"""Parity recovery, exact field ladders and candidate supply for compact squares."""

from bisect import bisect_right
from collections import Counter
from decimal import Decimal as D, localcontext
from math import ceil, gcd, isqrt, lcm, prod
from random import Random
from time import process_time

import prime_norm_window_wheel_nativefold as old


KS = (32, 33, 34, 35, 36)
R = old.R
SIZE = 2**27
MAX_U = 6*SIZE-3
SEED = 5185437398319610217
COUNT = 4096
ORDER = lcm(*KS, 40) << 28
FIELD_FACTORS = (2, 3, 5, 7, 11, 17)


def peak(n, r):
    a, v = divmod(2*r, n)
    g = gcd(n, r)
    if v == 0:
        return (2*n-g) << (a-2)
    return (n+v-g) << (a-1)


def limit(n, r, u):
    return (u+2)*(peak(n, r)+(4*u << (r//n))+2*u*u)


def grid():
    stats = Counter()
    for n in range(2, 35):
        for r in range(2*n, 5*n):
            offsets = [(j*r+n-1)//n for j in range(4*n)]
            digits = [1 << (offsets[j+1]-offsets[j]-1) for j in range(2*n)]
            raw = old.raw(digits, offsets)
            totals = []
            for i in range(n):
                a, b, c, d = raw[i::n]
                full = a+d
                assert b == full+a and c == full+d
                t = (-r*(i+2)) % n
                assert full == (2*n-t-gcd(n, r)) << ((2*r+t)//n-2)
                totals.append(full)
                stats["sites"] += 1
            height = max(totals)
            assert height == totals[0] == peak(n, r)
            a, v = divmod(2*r, n)
            wrong = (n+v-gcd(n, r)) << (a-1)
            assert (wrong < height) == (v == 0)
            stats["rollover"] += wrong < height
            stats["geometries"] += 1
    for k in KS:
        n = k << 17
        a, v = divmod(2*R, n)
        b = R//n
        height = peak(n, R)
        cap = limit(n, R, MAX_U)
        # At output zero take only the upper half at negative endpoints, except j=n.
        witness = MAX_U*(height-(1 << (2*b)))
        assert (witness >= 2**128) == (k == 32)
        assert (witness >= 2**127) == (k <= 33)
        assert a >= 70 and 3*R//n >= 105
        # Bounding each scanned carry by induction also covers the top injection.
        assert 6*cap+2**96+2**b < 2**(b+96)
        assert MAX_U*2**96+2**93+2**(b+1) < 2**(b+93)
        assert MAX_U*2**96+2**93+2**(b+1) < 2**127
        print("k, phase, peak/2^128, witness/2^128", k, v, f"{cap/2**128:.10f}",
              f"{witness/2**128:.10f}")
    print("peak grid", dict(stats))


def primes_to(limit):
    live = bytearray([1])*(limit+1)
    for p in range(2, isqrt(limit)+1):
        if live[p]:
            live[p*p::p] = bytes((limit-p*p)//p+1)
    return [p for p in range(2, limit+1) if live[p]]


TRIAL = primes_to(65536)


def prime32(p):
    if p < 3 or pow(2, p-1, p) != 1:
        return False
    for q in TRIAL:
        if q*q > p:
            break
        if p % q == 0:
            return False
    return True


def catalog(n):
    step = n//2
    return [p for j in range((1 << 32)//step, 0, -1) if prime32(p := j*step-1)]


def exact_root(p, order, divisors):
    for j in range(1, 100):
        z = old.power((j, 1), (p*p-1)//order, p)
        if old.power(z, order//2, p) != (p-1, 0):
            continue
        if any(old.power(z, order//q, p) == old.ONE for q in divisors if q != 2):
            continue
        assert (z[0]*z[0]+z[1]*z[1]) % p == 1
        return z
    raise AssertionError("root search exhausted")


def wide_fields():
    fields = []
    j = (1 << 64)//ORDER
    assert ORDER % (1 << 33) == 0
    while len(fields) < 16:
        p = j*ORDER-1
        j -= 1
        if pow(2, p-1, p) != 1:
            continue
        exact_root(p, ORDER, FIELD_FACTORS)
        assert (2**33-1)**2 > p
        fields.append(p)
    assert fields[-1]*fields[-2] > limit(33 << 17, R, MAX_U)
    print("wide order, first, last, minimal product/2^128", ORDER, fields[0],
          fields[-1], fields[-1]*fields[-2]/2**128)
    return fields


def sqrt_unit(z, p):
    # (1+z)^2 = z(2+z+1/z). The denominator may be imaginary.
    a = (2+2*z[0]) % p
    s = pow(a, (p+1)//4, p)
    inv = pow(s, -1, p)
    scale = (inv, 0) if s*s % p == a else (0, -inv % p)
    root = old.mul((1+z[0], z[1]), scale, p)
    assert old.mul(root, root, p) == z
    return root


def channel(p, n, r, t):
    period = n if (p+1) % n == 0 else n//2
    factors = [q for q in FIELD_FACTORS if period % q == 0]
    zeta = exact_root(p, period, factors)
    if period < n:
        zeta = sqrt_unit(zeta, p)
    target = t*pow(2, -r, p) % p
    negative = pow(target, (p-1)//2, p) != 1
    assert not negative or period == n
    scalar = pow(-target if negative else target, pow(n, -1, (p-1)//2), p)
    h = old.mul((scalar, 0), sqrt_unit(zeta, p) if negative else old.ONE, p)
    offset = ((p+1)//n*(n//2)-1) % n if negative else 0
    assert old.power(h, n, p) == (target, 0)
    assert old.power(zeta, n//2, p) == (p-1, 0)
    assert old.power(h, p, p) == old.mul(h, old.power(zeta, offset, p), p)
    return h, zeta, offset


def evaluate(x, offsets, p, t, stats):
    n = len(x)//2
    h, zeta, shift = channel(p, n, offsets[n], t)
    powers = [old.power(zeta, i, p) for i in range(n)]
    weights = [old.mul((pow(2, offsets[j], p), 0), old.power(h, j, p), p)
               for j in range(n)]
    data = [old.mul(w, (x[j]+t*x[j+n], 0), p) for j, w in enumerate(weights)]
    spec = [old.dot((powers[j*i % n] for j in range(n)), data, p) for i in range(n)]
    packed = [None]*n
    for i, z in enumerate(spec):
        other = (p*i+shift) % n
        if i <= other:
            packed[i] = z
            packed[other] = (z[0], -z[1] % p)
        stats["wrong pairs"] += spec[-i] != (z[0], -z[1] % p)
    assert packed == spec
    sq = [old.mul(z, z, p) for z in spec]
    result = []
    for i, w in enumerate(weights):
        v = old.dot((powers[-i*j % n] for j in range(n)), sq, p)
        a, b = old.mul(v, old.power(w, p*p-2, p), p)
        assert b == 0
        result.append(a*pow(n*t, -1, p) % p)
    stats["channels"] += 1
    return result


def residues(x, offsets, p, u, stats):
    t, s = old.split(p, u)
    a, b = [evaluate(x, offsets, p, w, stats) for w in (t, s)]
    high = [(v-w)*pow(t-s, -1, p) % p for v, w in zip(a, b)]
    return [(v-t*w) % p for v, w in zip(a, high)]+high


def parity(x, offsets, u):
    n = len(x)//2
    diagonals = [0]*(4*n)
    for j, d in enumerate(x):
        if 2*offsets[j] == offsets[2*j]:
            diagonals[2*j] = d & 1
    a, b = zip(*(old.fold(diagonals[i::n], u) for i in range(n)))
    return [v & 1 for v in a+b]


def lift(rows, primes, bits):
    product = prod(primes)
    weights = [product//p*pow(product//p, -1, p) for p in primes]
    values = []
    for vector, bit in zip(zip(*rows), bits):
        a = sum(x*y for x, y in zip(vector, weights)) % product
        values.append(a if a % 2 == bit else a-product)
    return values


def scaled_scan(coeffs, radices, scale):
    carry = 0
    digits = []
    for x, b in zip(coeffs, radices):
        hi, low = divmod(abs(x), b)
        s = -scale if x < 0 else scale
        extra, digit = divmod(s*low+carry+b//2, b)
        carry = s*hi+extra
        digits.append(digit-b//2)
        assert abs(carry) < 2**96
    return digits, carry

def toy_fields(n, r, u):
    choices = {}
    extra = []
    step = n//2
    start = 2**32//step
    for j in range(start, start-2048, -1):
        p = j*step-1
        if not prime32(p):
            continue
        roots = old.split(p, u)
        if not roots:
            continue
        scale = pow(2, -r, p)
        square = pow((2-u)*scale % p, (p-1)//2, p) == 1
        assert all((pow(t*scale % p, (p-1)//2, p) == 1) == square for t in roots)
        if j % 2 and not square:
            continue
        if j % 4 in choices:
            extra.append(p)
        else:
            choices[j % 4] = p
        restricted = u == 3 and (r % 2 == 0 or n % 16 == 0)
        if restricted:
            assert j % 2 == 0
        if len(choices) == 4 or (restricted and len(choices) == 2 and len(extra) >= 2):
            break
    result = (list(choices.values())+extra)[:4]
    assert len(result) == 4
    return result


def pilots():
    rng = Random(SEED+1)
    stats = Counter()
    for n in (8, 16, 24):
        for u in (3, MAX_U):
            r = 38*n+3*n//8
            primes = toy_fields(n, r, u)
            q = prod(primes)
            stats["half fields"] += sum((p+1) % n != 0 for p in primes)
            offsets = [(j*r+n-1)//n for j in range(4*n)]
            radices = [1 << (offsets[j+1]-offsets[j]) for j in range(2*n)]
            modulus = (1 << (2*r))+(u << r)+1
            assert limit(n, r, u) < q
            for top in (-1, 0, 1):
                for randomize in (False, True):
                    x = [rng.randrange(-b//2, b//2) if randomize else -b//2 for b in radices]
                    y = sum(v << e for v, e in zip(x, offsets))+(top << (2*r))
                    x[0] -= top
                    x[n] -= top*u
                    rows = [residues(x, offsets, p, u, stats) for p in primes]
                    bits = parity(x, offsets, u)
                    coeffs = lift(rows, primes, bits)
                    assert coeffs == old.direct(x, offsets, u)
                    assert max(map(abs, coeffs)) <= limit(n, r, u)
                    stats["sites"] += len(coeffs)
                    stats["three fields failed"] += lift(rows[:-1], primes[:-1], bits) != coeffs
                    for scale in (1, 3, 6):
                        a, carry = scaled_scan(coeffs, radices, scale)
                        assert (a, carry) == old.scan([scale*v for v in coeffs], radices)
                        a[0] -= carry
                        a[n] -= carry*u
                        digits, trit = old.scan(a, radices)
                        assert abs(trit) <= 1
                        result = sum(v << e for v, e in zip(digits, offsets))+(trit << (2*r))
                        assert ((result << r)-scale*y*y) % modulus == 0
                        stats["scaled squares"] += 1
            endpoints = [-q+1, -q//2, -1, 0, 1, q//2+1, q-1]
            remainders = [[v % p for v in endpoints] for p in primes]
            assert lift(remainders, primes, [v & 1 for v in endpoints]) == endpoints
            stats["centered failures"] += sum(abs(v) > q//2 for v in endpoints)
            for scale in (1, 3, 6):
                values = (endpoints*4)[:len(radices)]
                bases = radices[:len(values)]
                assert scaled_scan(values, bases, scale) == old.scan([scale*v for v in values], bases)
                stats["oversize native products"] += sum(abs(scale*v) >= 2**127 for v in values)
    assert stats["half fields"] and stats["wrong pairs"] and stats["three fields failed"] and stats["centered failures"]
    print("miniature", dict(stats))


TILE = 2**21
STRIKES = [(p, (-(t+pow(t, -1, p)+3)*pow(6, -1, p)) % p)
           for p in TRIAL if 5 <= p <= 2**14 for t in [pow(2, R, p)]]


def mask(start):
    live = bytearray([1])*TILE
    for p, first in STRIKES:
        j = (first-start) % p
        live[j::p] = bytes(1+(TILE-1-j)//p)
    return live


def sample():
    counts = [mask(i).count(1) for i in range(0, SIZE, TILE)]
    total = sum(counts)
    rng = Random(SEED)
    picks = sorted([0, 0, total-1]+[rng.randrange(total) for _ in range(COUNT)])
    selected = []
    before = 0
    for j, count in enumerate(counts):
        end = bisect_right(picks, before+count-1)
        if end > len(selected):
            data = mask(j*TILE)
            start = rank = 0
            for target in picks[len(selected):end]:
                goal = target-before
                while rank+data.count(1, start, start+4096) <= goal:
                    rank += data.count(1, start, start+4096)
                    start += 4096
                lo, hi = start, start+4096
                while hi-lo > 1:
                    mid = (lo+hi)//2
                    if rank+data.count(1, start, mid) > goal:
                        hi = mid
                    else:
                        lo = mid
                assert data[lo] and data.count(1, start, lo)+rank == goal
                selected.append(j*TILE+lo)
        before += count
    assert len(selected) == len(picks) and selected[0] == selected[1]
    assert all((a < b) == (x < y) for a, b, x, y in
               zip(picks, picks[1:], selected, selected[1:]))
    for i in selected[::128]+selected[-1:]:
        assert all((t*t+(3+6*i)*t+1) % p for p, _ in STRIKES for t in [pow(2, R, p)])
    print("wheel count, first, last, sample sum", total, selected[0], selected[-1],
          sum(selected[2:-1]))
    return total, [3+6*i for i in selected[2:-1]]


def wide_pair(pool, u):
    chosen = []
    for p in pool:
        if old.split(p, u):
            chosen.append(p)
            if len(chosen) == 2:
                return prod(chosen)
    return 0


def ladder(primes, n, u):
    # Record the product of the largest four qualifying primes at each level.
    counts = [0, 0, 0]
    values = [1, 1, 1]
    for p in primes:
        step = (p+1)//(n//2)
        level = 2 if step % 2 else int(step % 4 != 0)
        if counts[level] >= 4 or not old.split(p, u):
            continue
        if level == 2 and pow((2-u) % p, (p-1)//2, p) != 1:
            continue
        for j in range(level, 3):
            if counts[j] < 4:
                counts[j] += 1
                values[j] *= p
        if counts[0] == 4:
            break
    return [v if c == 4 else 0 for v, c in zip(values, counts)]


def passing(pool, total, sample_u):
    wide = [wide_pair(pool, u) for u in sample_u]
    margin = (D(2000).ln()/(2*COUNT)).sqrt()
    print("confidence margin, wide misses", f"{margin:.9f}", wide.count(0))
    thresholds = []
    for k in KS:
        n = k << 17
        primes = catalog(n)
        passes = [0]*4
        signed = [0]*4
        for u, ref in zip(sample_u, wide):
            if not ref:
                continue
            cap = limit(n, R, u)
            products = ladder(primes, n, u)+[ref]
            for j, q in enumerate(products):
                passes[j] += q > cap
                signed[j] += q > 2*cap
        lows = [int(total*max(0, D(count)/COUNT-margin)) for count in passes]
        print("k, catalog, parity, signed, lower counts", k, len(primes), passes, signed, lows)
        thresholds.append(lows)
    return thresholds


def budget(rows):
    rate = D(".577215664901532860606512090082402431").exp()*14/(2*R+1)
    tests = ceil(D(".497998").ln()/(1-rate).ln())
    scores = [1-(1-rate)**j-D(".002002") for j in (tests-1, tests)]
    assert scores[0] < D(".5") <= scores[1]
    print("TF14 tests and floors", tests, *(f"{s:.12f}" for s in scores))
    year = 36525*864
    # One initial setup, scan and position preparation. Transfer both rank and reply.
    setup = 1000+D(SIZE)/1000+D(8*SIZE+8*tests)/320_000_000_000
    scalar = (D("1.060")*tests+D("1.090"))
    fixed = setup+75*86400+scalar
    for k, lows in zip((*KS, 40), rows+[[tests]]):
        if max(lows) < tests:
            print("k, insufficient lower count", k)
            continue
        words = D(k)*32
        work = (tests+1)*(2*R-1)*D(".0066899224")/828
        reference = work*1220+fixed
        elapsed = work*words+fixed
        physical = work*1280+fixed
        print("k, years, saving vs packed, speed, saving vs word, speed, break-even ms",
              k, *(f"{x:.6f}" for x in (elapsed/year, 100*(1-elapsed/reference),
                                          reference/elapsed, 100*(1-elapsed/physical),
                                          physical/elapsed, D("6.6899224")*1220/828)))
    print("10M packed years, 10M word years", f"{reference/year:.5f}", f"{physical/year:.5f}")


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 48
        t0 = process_time()
        grid()
        pilots()
        pool = wide_fields()
        t1 = process_time()
        frame, sample_u = sample()
        t2 = process_time()
        budget(passing(pool, frame, sample_u))
        print("CPU controls, wheel, field check", *(f"{x:.4f}" for x in
                                                  (t1-t0, t2-t1, process_time()-t2)))
