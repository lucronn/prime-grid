"""Independent fourth-power twist census and 85-bit harmonic sign sample."""

from array import array
from collections import Counter, defaultdict
from hashlib import sha256
from heapq import merge
from math import isqrt, prod
from random import Random
from struct import pack

from flint import arb, ctx, fmpz
from gmpy2 import is_power, is_prime, jacobi, powmod


N = 1 << 21
STEP = 8*N
COUNT = 2500
SEED = 20261223912
DRAWS = 1 << 20
LOW, HIGH = ((256*d)**4 for d in (3256033567, 3536515888))


def axis(first, last):
    """Factor the odd, three-free entries by trial division, before ranking."""
    factors = {}
    for value in range(first | 1, last+1, 2):
        if value % 3 == 0:
            continue
        rem = value
        pieces = []
        for d in range(5, isqrt(value)+1, 2):
            if d*d > rem:
                break
            while rem % d == 0:
                rem //= d
                pieces.append(d)
        if rem > 1:
            pieces.append(rem)
        if len(pieces) > 1:
            factors[value] = pieces
    selected = sorted(factors, key=lambda v: (max(factors[v]), v))[:COUNT]
    seeds = {p for v in selected for p in factors[v]}
    assert len(selected) == COUNT and all(fmpz(p).is_prime() for p in seeds)
    assert all(prod(factors[v]) == v for v in selected)
    print("Axis, largest prime, final selection", first, last, max(seeds), selected[-1])
    return sorted(selected), seeds


def digits(c):
    with ctx.workprec(192):
        limits = [int((N*arb(x).log()/arb(10).log()).floor().unique_fmpz())+1
                  for x in (c, c+1)]
    assert limits[0] == limits[1] >= 100_000_000
    return limits[0]


def geometry():
    xs, left = axis(805000, 838956)
    ys, right = axis(732181, 763064)
    assert xs[0] > ys[-1]
    fields = [q for q in range(1_103_626_241, 810_024_960, -(N//4))
              if fmpz(q).is_prime()]
    assert len(fields) == 64 and all((q-1) % (2*N) for q in fields[6:11])
    # Q >= 5450 C² precisely up to this integer eighth root.
    product = prod(fields[:11])
    cap = isqrt(isqrt(isqrt(product//(16*5450))))
    assert 5450*(4*cap**4)**2 <= product < 5450*(4*(cap+1)**4)**2
    low, high = 4*(xs[0]*ys[0])**4, 4*(xs[-1]*ys[-1])**4
    assert LOW <= low <= high <= HIGH and min(fields) > max(left | right)
    print("Seed primes, z cap, uncut digit extremes",
          len(left | right), cap, digits(low), digits(high))
    return xs, ys, cap


def screen(xs, ys):
    """Join y^(4N) to −(4x⁴)^(−N), also testing the three omitted classes."""
    active, counts = Counter(), Counter()
    marks = [bytearray(len(ys)) for _ in xs]
    for q in range(1+2*N, 1 << 32, 2*N):
        if any(q % d == 0 for d in range(3, isqrt(q)+1, 2)):
            continue
        assert q > max(xs[-1], ys[-1])
        t, rem = divmod(q-1, STEP)
        active[rem//(2*N)] += 1
        wanted = 1-2*(t & 1)
        quartic = int(powmod(2, (q-1)//4, q))
        table = defaultdict(list)
        for j, y in enumerate(ys):
            table[int(powmod(y, 4*N, q))].append(j)
        for i, x in enumerate(xs):
            target = -int(powmod(4*x**4, -N, q)) % q
            matches = table.get(target, ())
            assert not rem or not matches
            # A direct diagonal control for every prime, including skipped ones.
            probe = (i+q) % len(ys)
            direct = powmod(4*(x*ys[probe])**4, N, q) == q-1
            assert direct == (probe in matches)
            counts["diagonal hits"] += direct
            for j in matches:
                z = x*ys[j]
                assert powmod(4*z**4, N, q) == q-1
                symbol = int(jacobi(z, q))
                assert symbol*quartic % q == wanted % q
                counts["omitted-twist misses"] += symbol != wanted
                counts["strikes"] += 1
                marks[i][j] = 1
    assert active.total() == 96 and active[0] == 24
    assert 0 < counts["omitted-twist misses"] < counts["strikes"]
    print("Primes by progression class, full-grid controls", sorted(active.items()), dict(counts))
    return marks


def row(x, ys, marks):
    for y, bad in zip(ys, marks, strict=True):
        yield x*y, bad


def census(xs, ys, cap, marks):
    """Merge ordered rows and reject inconsistent duplicate strike decisions."""
    hashes = {key: sha256() for key in ("distinct", "guard", "eligible", "live")}
    counts = Counter()
    live = array("Q")
    previous = None
    last_bad = None
    largest = None
    streams = [row(x, ys, flags) for x, flags in zip(xs, marks, strict=True)]
    for z, bad in merge(*streams):
        if z == previous:
            assert bad == last_bad
            continue
        previous, last_bad = z, bad
        data = pack("<Q", z)
        hashes["distinct"].update(data)
        counts["distinct"] += 1
        if z > cap:
            continue
        hashes["guard"].update(data)
        counts["guard"] += 1
        if is_power(z):
            continue
        largest = z
        hashes["eligible"].update(data)
        counts["eligible"] += 1
        if not bad:
            live.append(z)
            hashes["live"].update(data)
    counts["live"] = len(live)
    assert counts["distinct"] == 5_916_207
    for key, digest in hashes.items():
        print(key, counts[key], digest.hexdigest())
    print("Last eligible z and digits, live endpoints and digits",
          largest, digits(4*largest**4), live[0], live[-1],
          digits(4*live[0]**4), digits(4*live[-1]**4))
    return live


def mean_floor(hits, population):
    """Find the first passing integer by interval bisection and enclose the mean."""
    def penalty(u):
        return u-hits-hits*(arb(u)/hits).log()

    assert 0 < hits < DRAWS
    with ctx.workprec(192):
        lo, hi = hits, 2*hits
        assert penalty(hi) >= 27
        while hi-lo > 1:
            mid = (lo+hi)//2
            if penalty(mid) < 27:
                lo = mid
            else:
                hi = mid
        assert penalty(hi-1) < 27 <= penalty(hi)
        loss = arb(53*hi*256)/(DRAWS*255)
        mean = population*(-loss).exp()
        floor = int(mean.floor().unique_fmpz())
        print("Hits, U, 85-bit conditional mean bound, floor", hits, hi, mean.str(19), floor)
        return hi, floor


def sample(live):
    """Choose a uniform rank in the sorted live z array after each prime pass."""
    rng = Random(SEED)
    digest = sha256()
    retained = probable = hits = missed = false = 0
    assert STEP << 8 == 1 << 32 and STEP << 61 == 1 << 85
    for _ in range(DRAWS):
        band = rng.randrange(8, 61)
        start = 1 << band
        t = start + rng.getrandbits(band)
        if rng.randrange(t) >= start:
            continue
        retained += 1
        q = 1+STEP*t
        if not is_prime(q):
            continue
        probable += 1
        z = live[rng.randrange(len(live))]
        power = int(powmod(4*z**4, N*t, q))
        symbol = int(jacobi(z, q))
        quartic = int(powmod(2, (q-1)//4, q))
        assert power in (1, q-1) and power == symbol*quartic % q
        wanted = 1-2*(t & 1)
        compatible = power == wanted % q
        hits += compatible
        missed += compatible and symbol != wanted
        false += not compatible and symbol == wanted
        digest.update(pack("<QQ?", t, z, compatible))
    assert missed and false
    print("Seed, draws, retained, probable, omitted-twist misses and false hits",
          SEED, DRAWS, retained, probable, missed, false)
    print("Sample SHA-256 (t, z, compatible)", digest.hexdigest())
    return mean_floor(hits, len(live))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable census checks")
    xs, ys, cap = geometry()
    live = census(xs, ys, cap, screen(xs, ys))
    sample(live)
