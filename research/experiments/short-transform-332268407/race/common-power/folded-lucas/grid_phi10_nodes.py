"""Split nodal order certificates and bounds for the two Phi_10 populations."""

from hashlib import sha256
from math import gcd, isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly
import numpy as np

from grid_phi10_shift import HI, LO, SHIFT, MASK as SHIFTED
from grid_phi10_supply import M, MASK as QUARTETS, axes, candidate

CONDUCTOR = 10*M
HEIGHT = 332_400_000
BUDGET = 5*HEIGHT+5
FIRST = 104_857_601
UPPER = FIRST+1+isqrt(4*FIRST)
CUT = 760_000


def order_example():
    """Construct both roots from a single common singular parameter."""
    t = fmpz_poly([0, 1])
    five = t**2-11*t-1
    seven = t**3-8*t**2+5*t+1
    n = int(five.resultant(seven))
    assert seven % five == 39*t+4
    parameter = -4*pow(39, -1, n) % n
    assert gcd(int(five(parameter)), int(seven(parameter))) == n
    orders = []
    for order, c, b, expected in ((5, t, t, t**5*five),
                                   (7, t*(t-1), t*t*(t-1), t**7*(t-1)**7*seven)):
        # Complete the square, giving Y^2 = 4x^3 + Ux^2 + Vx + W.
        u = (1-c)**2-4*b
        v = -2*(1-c)*b
        w = b*b
        disc = u*u*v*v-16*v**3-4*u**3*w-432*w*w+72*u*v*w
        assert disc == 16*expected
        b, u, v, w = (int(poly(parameter)) % n for poly in (b, u, v, w))
        double = (36*w-u*v)*pow(2*(u*u-12*v), -1, n) % n
        assert (4*double**3+u*double**2+v*double+w) % n == 0
        assert (12*double**2+2*u*double+v) % n == 0
        # Tiny example only. No primality assumption in the search for a slope.
        slope = next(a for a in range(1, n) if (a*a-12*double-u) % n == 0)
        assert gcd(2*b*double*slope, n) == 1
        root = (b-slope*double)*pow(b+slope*double, -1, n) % n
        assert pow(root, order, n) == 1 and gcd(root-1, n) == 1
        orders.append(order)
        print("Order, node, slope, root", order, double, slope, root)
    assert n == 211 and prod(orders)**2 > n
    print("Common parameter and certified prime", parameter, n)
    assert fmpz(n).is_prime()


def primes_through(limit):
    flags = np.ones(limit+1, dtype=bool)
    flags[:2] = False
    for p in range(2, isqrt(limit)+1):
        if flags[p]:
            flags[p*p::p] = False
    return np.flatnonzero(flags)


def split_primes(limit):
    """Sieve all p = 1 + i*conductor in the requested range."""
    assert isqrt(limit) < CONDUCTOR
    live = np.ones((limit-1)//CONDUCTOR+1, dtype=bool)
    live[0] = False
    for q in primes_through(isqrt(limit)):
        q = int(q)
        if CONDUCTOR % q:
            live[pow(-CONDUCTOR, -1, q)::q] = False
    return 1+CONDUCTOR*np.flatnonzero(live)


def large_primes(first):
    """Sweep intervals of possible divisors before testing primality."""
    positions = [np.array([CUT, UPPER+1])]
    changes = [np.zeros(2, dtype=np.int64)]
    total = 0
    for p in map(int, first):
        radius = isqrt(4*p)
        assert 2*radius < CUT
        weight = p.bit_length()-1
        total += weight
        # A multiple d*ell is in the Hasse interval. For each ell >= CUT
        # there is at most one such d for this p.
        d = np.arange(1, (p+1+radius)//CUT+1)
        lo = np.maximum(CUT, (p+1-radius+d-1)//d)
        hi = np.minimum(UPPER, (p+1+radius)//d)
        valid = lo <= hi
        left, right = lo[valid], hi[valid]+1
        positions.extend((left, right))
        changes.extend((np.full_like(left, weight), np.full_like(right, -weight)))
    edges = np.concatenate(positions)
    order = np.argsort(edges)
    edges = edges[order]
    missing = total-np.cumsum(np.concatenate(changes)[order])[:-1]
    selected = (np.diff(edges) > 0) & (edges[:-1]*missing <= BUDGET)
    intervals = zip(edges[:-1][selected], edges[1:][selected], missing[selected])
    kept = []
    for start, stop, weight in intervals:
        if weight:
            stop = min(stop, BUDGET//weight+1)
        kept.extend(q for q in range(start, stop) if fmpz(q).is_prime())
    assert len(kept) == 130 and sum(kept) == 503_446_590
    check = sha256(np.array(kept, dtype="<u4").tobytes()).hexdigest()
    assert check == "abf978a3af14044b4f860c368161f64545f1d9d895ace26981fbc7a0cd2ef44a"
    return np.array(kept)


def refine(possible, split):
    """Charge one log-weight per missed interval, directly by remainders."""
    # If p > max(ell)^2/16 the interval contains at least ell consecutive integers.
    stop = split.searchsorted(int(possible[-1])**2//16, side="right")
    missed = np.zeros_like(possible)
    for p in map(int, split[:stop]):
        radius = isqrt(4*p)
        absent = (p+1+radius) % possible > 2*radius
        missed += (p.bit_length()-1)*absent
    return possible[possible*missed <= BUDGET]


def product(values):
    """Multiply bounded prime powers in balanced groups."""
    items = list(map(int, values))
    while len(items) > 1:
        pairs = [a*b for a, b in zip(items[::2], items[1::2])]
        if len(items) % 2:
            pairs.append(items[-1])
        items = pairs
    return items[0] if items else 1


def direct_checks(cap):
    """Compare the two gcd bounds on the first and last recorded survivors."""
    for path, count, x_limit in ((SHIFTED, 8_398_166, 295), (QUARTETS, 4_573_468, 188)):
        flags = np.unpackbits(np.frombuffer(path.read_bytes(), np.uint8), bitorder="little")
        assert flags.sum() == count
        for rank in (int(flags.argmax()), len(flags)-1-int(flags[::-1].argmax())):
            base = (LO+rank) << SHIFT if path == SHIFTED else candidate(axes(), rank)["B"]
            x = pow(fmpz(base), M, cap)
            x_bits = x.gcd(cap).bit_length()
            n_bits = (x*(x-1)*(x*x+1)).gcd(cap).bit_length()
            assert x_bits <= x_limit and x_bits <= n_bits <= 17_446
            print("Base, gcd bits for X and N-1", base, x_bits, n_bits)


def extensions():
    """Bound the 2-primary order over point extensions of arbitrary degree."""
    p = FIRST
    radius = isqrt(4*p)
    maximum = 0
    for trace in range(-radius, radius+1):
        t3 = trace**3-3*p*trace
        t6 = t3*t3-2*p**3
        t12 = t6*t6-2*p**6
        size = p**12+1-t12
        assert (p**6-1)**2 <= size <= (p**6+1)**2
        maximum = max(maximum, (size & -size).bit_length()-1)
    assert maximum == 48 and (p-1) % (1 << 23) == 1 << 22
    assert BUDGET//26 < 1 << 26
    print("Hasse traces, maximum 2-valuation at degree 12", 2*radius+1, maximum)
    print("Minimum log2 of point-extension degree for full 2-part", SHIFT*M-48, 4*M-48)


def limit_orders():
    # One split prime bounds all prime factors of the combined order.
    # For a possible prime in the extra factor p^2-1, its prime divisors
    # already lie below UPPER.
    assert BUDGET//(FIRST.bit_length()-1) < FIRST
    extra = 2*(FIRST**2-1)
    first = split_primes(12_000_000_000)[:128]
    assert len(first) == 128 and first[0] == FIRST and first[-1] == 11_964_252_161
    large = large_primes(first)
    split = split_primes(int(large[-1])**2//16)
    assert len(split) == 57_686 and np.array_equal(first, split[:128])
    small = primes_through(CUT-1)
    valid = np.concatenate((refine(small, split), refine(large, split)))
    assert len(valid) == 50_437 and (valid >= CUT).sum() == 17
    print("Split primes, surviving prime orders, large ones", len(split), len(valid), valid[valid >= CUT])

    powers = valid.copy()
    while True:
        grow = powers*valid <= UPPER
        if not grow.any():
            break
        powers[grow] *= valid[grow]
    cap = fmpz(extra*product(powers))
    bits = cap.bit_length()
    assert bits == 905_858
    print("Combined order cap in bits", bits)
    values = axes()
    assert max(HI << SHIFT, prod(values[-4:])) < 2**80
    for base, expected in ((LO << SHIFT, 83_048_204), (prod(values[:4]), 83_049_056)):
        assert (M*arb(base).log()/arb(2).log()).floor().unique_fmpz()+1 == expected
    assert prod(primes_through(29)[1:].tolist()) > HI
    # For a power of an odd prime ell dividing N-1 with ell not dividing B,
    # B has power-of-two order. Either the whole power divides B^(2^k)-1
    # or ell is 1 mod 2^(k+1). Charge at most 9 primes dividing B.
    costs = []
    for k in range(1, 14):
        tail = powers[valid % (2 << k) == 1]
        bound = extra * int(UPPER)**9 * product(tail)
        costs.append((80*(1 << k)+bound.bit_length(), k, len(tail)))
    assert min(costs) == (17_446, 7, 387)
    print("N-1 upper bound in bits, exponent cut, tail count", min(costs))
    x_bounds = [(extra*UPPER**r).bit_length() for r in (9, 5)]
    assert x_bounds == [295, 188]
    print("Bounds for X in bits, shifted and four-input", *x_bounds)
    direct_checks(cap)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions")
    ctx.threads = 1
    ctx.prec = 128
    started = process_time()
    order_example()
    limit_orders()
    extensions()
    print("CPU seconds", process_time()-started)
