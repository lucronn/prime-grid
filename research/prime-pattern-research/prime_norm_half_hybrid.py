"""Split-wheel lift sizes, sign reuse and bounds on all short differences."""

from array import array
from bisect import bisect_left
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import prod

from prime_norm_half_occupied import packed_primes
from structure import primes_through


K = 166_096_420
P = 110_730_954
LIMIT = 6_750_000
PREC = 96
SCALE = 2**PREC


def local_counts():
    stats = Counter()
    for prime in primes_through(45):
        if prime % 3 != 1:
            continue
        for n in (1, 2, 3, prime-1):
            conic = [(x, 3*y % prime) for x, y in product(range(prime), repeat=2)
                     if (4*x*x+3*y*y-n) % prime == 0]
            assert len(conic) == prime-1
            totals = Counter()
            for a, b in product(range(prime), repeat=2):
                counts = Counter((a*x+b*y) % prime for x, y in conic)
                totals.update(counts)
                if a == b == 0:
                    assert counts[0] == prime-1
                    stats["imprimitive"] += 1
                else:
                    assert max(counts.values()) <= 2
                    stats["ordinary"] += 1
                stats["above mean"] += len(counts)
            assert len(totals) == prime
            assert set(totals.values()) == {prime*(prime-1)}
            stats["means"] += prime
            for delta in (0, 1, prime-1):
                normalized = set()
                for x, y in conic:
                    row = (x, y, -delta)
                    inv = pow(next(t for t in row if t), -1, prime)
                    normalized.add(tuple(t*inv % prime for t in row))
                assert len(normalized) == (prime-1)//(2 if delta == 0 else 1)
                stats["sign checks"] += 1
    print("local", dict(stats))


def store_bits(lo, hi, factor):
    lo *= factor
    hi *= factor
    shift = max(0, hi.bit_length()-PREC)
    return lo >> shift, -(-hi >> shift), shift


def directed(primes, limit=None):
    """Directed size, totient fraction and mean reduction fraction on a prefix."""
    left = right = 1
    frac_lo = frac_hi = mean_lo = mean_hi = SCALE
    offset = count = 0
    step = 512
    for i in range(0, len(primes), step):
        part = primes[i:i+step]
        factor = prod(part)
        lo, hi, shift = store_bits(left, right, factor)
        if limit is not None and offset+shift+hi.bit_length() > limit:
            for prime in part:
                lo, hi, shift = store_bits(left, right, prime)
                if offset+shift+hi.bit_length() > limit:
                    break
                left, right = lo, hi
                offset += shift
                count += 1
            break
        left, right = lo, hi
        offset += shift
        count += len(part)
        num = prod(p-1 for p in part)
        frac_lo = frac_lo*num//factor
        frac_hi = -(-frac_hi*num//factor)
        mean = prod(2*p-1 for p in part)
        denom = factor << len(part)
        mean_lo = mean_lo*mean//denom
        mean_hi = -(-mean_hi*mean//denom)
    assert left.bit_length() == right.bit_length()
    bits = offset+right.bit_length()
    if limit is not None:
        assert bits <= limit < offset+(left*primes[count]).bit_length()
        return count, bits
    unit = 2**(right.bit_length()-1)
    return (bits, Q(left, unit), Q(right, unit), Q(frac_lo, SCALE), Q(frac_hi, SCALE),
            Q(mean_lo, SCALE), Q(mean_hi, SCALE))


def project(primes):
    # Omit one large prime.  Use a rational bracket around 2^(-1/3).
    aim = Q("0.793700526")
    assert Q(".793700525")**3 < Q(1, 2) < aim**3
    bits, lo, hi, *_ = directed(primes)
    for shift in (23, 24, 25):
        target = int(lo*2**shift/aim)
        if 2**23 < target < 2**25:
            break
    else:
        raise AssertionError("no calibration interval")
    index = bisect_left(primes, target)
    removed = primes.pop(index)
    assert removed > 2**23
    f, low, high, rho_l, rho_h, mean_l, mean_h = directed(primes)
    p = P+shift+1-bits
    assert f <= 26_000_000 and p in (P-f, P-f+1)
    scale = Q(2)**(p+f-1-P)
    tau_l, tau_h = low*scale, high*scale
    assert tau_l <= hi*2**shift/removed and tau_h >= lo*2**shift/removed
    assert Q(".7936") < tau_l <= tau_h < Q(".7938")
    assert 128*tau_l**3 > 16 and rho_l > Q(1, 4)
    print("selector", len(primes), "omitted", removed, "F bits", f, "p", p)
    report("tau", tau_l, tau_h)
    report("rho", rho_l, rho_h)
    report("classes", rho_l*tau_l, rho_h*tau_h)
    report("average reductions", rho_l*tau_l*mean_l, rho_h*tau_h*mean_h)
    report("clip bound", 3*rho_l*(tau_l+1/(4*tau_h**2)),
           3*rho_h*(tau_h+1/(4*tau_l**2)))
    report("affine mean", rho_l/(64*tau_h**2), rho_h/(64*tau_l**2))
    count, extra = directed(primes, LIMIT)
    print("second copy", count, "bits", extra, "last", primes[count-1], "next", primes[count])
    _, _, _, _, _, prefix_l, prefix_h = directed(primes[:count])
    report("average reductions times 2^count", rho_l*tau_l*mean_l/prefix_h,
           rho_h*tau_h*mean_h/prefix_l)
    for cost in (0, extra):
        ell = 48_574_163+458+cost
        d = K-ell
        cut = f+4096
        assert d-4-p > cut+2 and 3*d-2*K-24 >= 60
        assert 2*p > K and 2*(P+1)+2-(d-4) < K+400-450
        assert (K-3-P)-cut-f > 2_000_000
        assert 26+14-(cut-f)//2 < -2000
        squares = 3*K+ell-4
        linear = 4*K+2*ell-5
        remaining = 290*86400-10800-Q(2**23, 1000)-2*squares*Q(".0066899224")
        print("extra bits", cost, "w margin", d-4-p-cut, "distance", 3*d-2*K-24,
              "squares", squares, "linear", linear, "calendar",
              int(remaining-80-Q(2*linear, 1000)), int(remaining-16))


def report(name, lower, upper):
    assert 0 <= upper-lower < Q(1, 10**12)
    print(name, "x 10^9", int(lower*10**9), 1+int(upper*10**9))


if __name__ == "__main__":
    local_counts()
    split = array("I", (p for p in packed_primes(2**25) if p % 3 == 1))
    project(split)
