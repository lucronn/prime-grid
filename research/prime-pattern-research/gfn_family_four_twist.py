"""Build C = 4(xy)^4 and measure shallow stock with its own sign law."""
from collections import Counter, defaultdict
from decimal import localcontext
from fractions import Fraction as F
from hashlib import sha256
from math import ceil, gcd, isqrt, prod
from random import Random

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import iroot, is_prime, jacobi, powmod

from gfn_aligned_supply import HIGH, LOW, N
from gfn_discovery_parity_grid import PRIMES, RATIO
from structure import primes_through, progression_primes


SIZE = 2500
AXES = ((805000, 838956), (732181, 763064))
Q = prod(PRIMES[:11])
MINIMUM = isqrt(isqrt((LOW-1)//4))+1
MAXIMUM = isqrt(isqrt(min(HIGH, isqrt(Q//RATIO))//4))
LIMIT = 1 << 32
STEP = 8*N
START = LIMIT//STEP
BANDS = 53
DRAWS = 1 << 20
SEED = 20261223911
CAPACITY = 1_670_000
INDEX = 16**2


def axis(lo, hi, *, size=SIZE, max_twos=0):
    """Factor an interval by striking only the multiples of each small prime."""
    residual = list(range(lo, hi+1))
    factors = [[] for _ in residual]
    for p in primes_through(isqrt(hi)):
        for j in range((-lo) % p, len(residual), p):
            while residual[j] % p == 0:
                factors[j].append(p)
                residual[j] //= p
    options = []
    for j, (remaining, row) in enumerate(zip(residual, factors, strict=True)):
        if remaining != 1:
            row.append(remaining)
        n = lo+j
        assert prod(row) == n and row == sorted(row)
        if n % 3 and n % (2 << max_twos) and len(row) > 1:
            options.append((row[-1], n, tuple(row)))
    assert len(options) >= size
    return dict(sorted((n, row) for _, n, row in sorted(options)[:size]))


def describe(name, values):
    assert values.dtype == np.dtype("<u8") and values.flags.c_contiguous
    print(name, len(values), int(values[0]), int(values[-1]), sha256(values).hexdigest())


def compact(values, valid):
    """Pack sorted distinct elements in place in bounded batches."""
    index = 0
    for start in range(0, len(values), 1 << 17):
        stop = min(len(values), start+(1 << 17))
        selected = values[start:stop][valid[start:stop]]
        values[index:index+len(selected)] = selected
        index += len(selected)
    return values[:index]


def candidates(x, y, *, max_twos=0):
    products = np.multiply.outer(np.array(list(x), dtype="<u8"),
                                 np.array(list(y), dtype="<u8")).ravel()
    products.sort()
    unique = np.ones(len(products), dtype=bool)
    unique[1:] = products[1:] != products[:-1]
    values = compact(products, unique)
    describe("Distinct", values)
    if not max_twos:
        assert len(values) == 5_916_207
    lo = values.searchsorted(np.uint64(MINIMUM))
    hi = values.searchsorted(np.uint64(MAXIMUM), side="right")
    print("Geometry exclusions", lo, len(values)-hi)
    values = values[lo:hi]
    assert 5**16 <= MAXIMUM < 5**17
    bad = np.zeros(len(values), dtype=bool)
    # Each odd part exceeds one and has no prime factor below five.
    assert MINIMUM > 1 << max_twos
    for shift in range(max_twos+1):
        for e in primes_through(16):
            lower = int(iroot((MINIMUM-1) >> shift, e)[0])+1
            upper = int(iroot(MAXIMUM >> shift, e)[0])
            powers = np.array([u**e << shift for u in range(lower | 1, upper+1, 2)],
                              dtype="<u8")
            pos = values.searchsorted(powers)
            pos = pos[(pos < len(values)) & (values[pos.clip(max=len(values)-1)] == powers)]
            bad[pos] = True
    print("Perfect powers excluded", int(bad.sum()))
    eligible = compact(values, ~bad)
    describe("Eligible", eligible)
    return eligible


def digits(z):
    c = 4*z**4
    assert LOW <= c <= HIGH and Q >= RATIO*c*c and c % 12 == 4
    a = N*arb(c).log()/arb(10).log()
    b = N*arb(c+1).log()/arb(10).log()
    count = int(a.floor().unique_fmpz())+1
    assert a >= count-1 and b < count and count >= 100_000_000
    return count


def screen(x, y, products):
    assert N == 1 << 21 and START == 256
    primes = progression_primes(2*N, LIMIT-1)
    assert primes == [q for q in range(1+2*N, LIMIT, 2*N) if fmpz(q).is_prime()]
    allowed = [q for q in primes if (q-1) % STEP == 0]
    assert min(primes) > max(*x, *y)
    dead = np.zeros(len(products), dtype=bool)
    stats = Counter()
    for q in primes:
        # Recompute the full two-axis condition, even at the discarded positions.
        back = defaultdict(list)
        for b in y:
            back[-pow(b, -4*N, q) % q].append(b)
        keys = [(pow(4*a**4, N, q), a) for a in x]
        hits = [a*b for k, a in keys for b in back.get(k, ())]
        if q not in allowed:
            assert not hits
            continue
        t = (q-1)//STEP
        twist = pow(2, 2*N*t, q)
        assert twist in (1, q-1)
        sign = (-1)**t * (1 if twist == 1 else -1)
        for z in hits[::256]:
            assert pow(4*z**4, N, q) == q-1 and jacobi(z, q) == sign
            stats["direct"] += 1
        pos = products.searchsorted(np.array(hits, dtype="<u8"))
        pos = pos[(pos < len(products)) & (products[pos.clip(max=len(products)-1)] == hits)]
        indices = np.unique(pos)
        stats["distinct strikes with repeats"] += len(indices)
        if twist != 1:
            stats["lost without twist"] += len(indices)
        dead[indices] = True
    assert stats["lost without twist"]
    print("Progression primes, allowed, omitted", len(primes), len(allowed), len(primes)-len(allowed))
    print("Checks", dict(stats), "distinct removed", int(dead.sum()))
    live = compact(products, ~dead)
    describe("Live", live)
    print("Live digit endpoints", digits(int(live[0])), digits(int(live[-1])))
    return live


def band_count(start):
    bands = BANDS+START.bit_length()-start.bit_length()
    assert bands > 0 and start << bands == 1 << (85-24)
    return bands


def sample(live, seed=SEED, *, start=START, compatible_ranks=None):
    rng = Random(seed)
    digest = sha256()
    probable = hits = controls = 0
    bands = band_count(start)
    for _ in range(DRAWS):
        low = start << rng.randrange(bands)
        t = rng.randrange(low, 2*low)
        if rng.randrange(t) >= low:
            continue
        q = 1+STEP*t
        if not is_prime(q):
            continue
        probable += 1
        rank = rng.randrange(len(live))
        z = int(live[rank])
        sign = int(jacobi(z, q))
        twist = int(powmod(2, 2*N*t, q))
        compatible = (sign*twist - (-1)**t) % q == 0
        if compatible and compatible_ranks is not None:
            compatible_ranks.append(rank)
        hits += compatible
        controls += compatible != (sign == (-1)**t)
        if probable <= 128 or probable % 128 == 0:
            assert fmpz(q).is_prime()
            assert compatible == (pow(4*z**4, N*t, q) == (-1)**t % q)
        digest.update(t.to_bytes(8, "little")+z.to_bytes(8, "little")+bytes([compatible]))
    print("Probable, compatible, changed sign", probable, hits, controls, digest.hexdigest())
    assert controls > 0
    return hits


def variance(*, max_twos=0, start=START):
    """Sum a per-cell bound on excess pairwise covariance at all higher gates."""
    stop = max(32768, start)
    positions = [t for t in range(start, stop) if is_prime(1+STEP*t)]
    scale = 10**18
    excess = F()
    for e in range(2, INDEX+1):
        phi = sum(gcd(j, e) == 1 for j in range(1, e))
        largest = int(iroot(MAXIMUM, e)[0])
        spread = largest+1-int(iroot(MINIMUM, e)[0])
        # A multiplier is coprime to 6 and any two in one e-free class
        # differ by at most spread, even if the common kernel is 1.
        count = largest//6*2 + int(largest % 6 >= 1) + int(largest % 6 == 5)
        interval = 2*(spread//6)+min(2, 1+spread%6//2)
        # Odd parts with the same e-free kernel can occur in at most
        # max_twos+1 dyadic strips. Each interval is no wider than the
        # shift-zero one. Since MAXIMUM/MINIMUM < 2, no odd part repeats.
        assert MAXIMUM < 2*MINIMUM
        limit = min(phi, 16)*min(count, (max_twos+1)*interval)-1
        assert limit >= 0
        mass = sum(-(-scale//(t*t)) for t in positions if t % e == 0)
        bound = F(mass, scale)+F(1, e*(stop-e))
        excess += phi*limit*bound
        if e in (2, 3, 4, 16, INDEX):
            print("e, alternatives, excess contribution", e, limit, float(phi*limit*bound))
    print("Excess, total variance per cell", float(excess), float(excess+F(1, 4)))
    return excess+F(1, 4)


def stock(hits, live, rate, *, start=START):
    from gfn_family_square_stock import count_bound
    upper = count_bound(hits)
    bands = band_count(start)
    lower = live*(-arb(upper*bands*start)/(DRAWS*(start-1))).exp()
    floor = int(lower.floor().unique_fmpz())
    assert floor > CAPACITY
    short = rate*live/(4*(floor-CAPACITY))
    print("Hits, upper, mean floor, shortage", hits, upper, floor, float(short), ceil(short))
    assert short <= 500
    return ceil(short)


def main():
    x, y = [axis(*bounds) for bounds in AXES]
    seeds = {p for row in (*x.values(), *y.values()) for p in row}
    print("Geometry", MINIMUM, MAXIMUM, "seeds", len(seeds), max(seeds))
    assert len(seeds) == 214 and max(seeds) < MINIMUM
    live = screen(x, y, candidates(x, y))
    hits = sample(live)
    rate = variance()
    stock(hits, len(live), rate)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    with ctx.workprec(192), localcontext() as context:
        context.prec = 60
        main()
