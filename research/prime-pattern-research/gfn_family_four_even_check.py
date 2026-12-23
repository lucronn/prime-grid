"""Independent even-axis geometry, 32-bit census and 85-bit sign sample."""

from array import array
from collections import Counter
from hashlib import sha256
from heapq import merge
from math import isqrt, prod
from random import Random
from struct import pack

from flint import arb, ctx, fmpz
from gmpy2 import iroot, is_power, is_prime, jacobi, powmod

from gfn_family_four_twist_check import (
    DRAWS, HIGH, LOW, N, STEP, digits, mean_floor, row, screen,
)


COUNT = 2675
SEED = 20261223922
BLOCK = 4096
QUANTUM = 1 << 14
SPAN = 1 << 20


def axis(first, last):
    """Trial-divide after removing the powers of two, then rank composites."""
    choices = []
    for n in range(first, last+1):
        if n % 3 == 0 or n % 16 == 0:
            continue
        odd = n
        factors = []
        while not odd % 2:
            factors.append(2)
            odd //= 2
        for p in range(5, isqrt(odd)+1, 2):
            if p*p > odd:
                break
            while odd % p == 0:
                factors.append(p)
                odd //= p
        if odd > 1:
            factors.append(odd)
        if len(factors) >= 2:
            assert prod(factors) == n and max(factors) == factors[-1]
            choices.append((factors[-1], n, factors))

    selected = sorted(choices)[:COUNT]
    seeds = {p for _, _, factors in selected for p in factors}
    values = sorted(n for _, n, _ in selected)
    assert len(set(values)) == COUNT and all(fmpz(p).is_prime() for p in seeds)
    print("Axis, seed count, last by rank, endpoints", first, last, len(seeds),
          selected[-1][:2], values[0], values[-1])
    return values, seeds


def geometry():
    xs, left = axis(805000, 838956)
    ys, right = axis(732181, 763064)
    fields = [q for q in range(1_103_626_241, 810_024_960, -(N//4))
              if fmpz(q).is_prime()]
    assert len(fields) == 64 and min(fields) > max(left | right)
    product = prod(fields[:11])
    lo = isqrt(isqrt((LOW-1)//4))+1
    hi = min(isqrt(isqrt(HIGH//4)), isqrt(isqrt(isqrt(product//(16*5450)))))
    assert 4*(lo-1)**4 < LOW <= 4*lo**4
    assert 4*hi**4 <= HIGH and 5450*(4*hi**4)**2 <= product < 5450*(4*(hi+1)**4)**2
    assert xs[0] > ys[-1] and lo <= xs[0]*ys[0] and 4*(xs[-1]*ys[-1])**4 <= HIGH
    assert 5**16 < hi < 5**17 and hi < 2*lo
    print("Total seeds, maximum, z range", len(left | right), max(left | right), lo, hi)
    return xs, ys, lo, hi


def check_power(odd, rejected):
    # The base of a nontrivial power here must be at least 5, so a prime
    # divisor of its exponent is at most 13.
    assert odd % 2 and odd % 3
    exact = odd == 1 or any(iroot(odd, p)[1] for p in (2, 3, 5, 7, 11, 13))
    assert exact == rejected


def census(xs, ys, lo, hi, marks):
    """Merge sorted product streams. Keep contiguous endpoint blocks per valuation."""
    digests = {key: sha256() for key in ("distinct", "guard", "eligible", "live")}
    counts = Counter()
    live = array("Q")
    eligible_by_twos = [0]*7
    live_by_twos = [0]*7
    groups = [[] for _ in range(7)]
    previous = previous_bad = None
    streams = [row(x, ys, flags) for x, flags in zip(xs, marks, strict=True)]
    for z, bad in merge(*streams):
        if previous == z:
            assert bad == previous_bad
            continue
        previous, previous_bad = z, bad
        data = pack("<Q", z)
        digests["distinct"].update(data)
        counts["distinct"] += 1
        if not lo <= z <= hi:
            continue
        digests["guard"].update(data)
        counts["guard"] += 1
        a = (z & -z).bit_length()-1
        odd = z >> a
        rejected = odd == 1 or is_power(odd)
        if rejected or counts["guard"] % 4096 == 0:
            check_power(odd, rejected)
        if rejected:
            counts["nonprimitive"] += 1
            counts["only odd part a power"] += not is_power(z)
            continue
        digests["eligible"].update(data)
        eligible_by_twos[a] += 1
        if bad:
            continue
        live.append(z)
        digests["live"].update(data)
        if live_by_twos[a] % BLOCK == 0:
            groups[a].append([z, z, 0])
        block = groups[a][-1]
        block[1] = z
        block[2] += 1
        live_by_twos[a] += 1

    counts["eligible"] = sum(eligible_by_twos)
    counts["live"] = len(live)
    assert counts["guard"] == counts["eligible"] + counts["nonprimitive"]
    assert counts["only odd part a power"] > 0 and sum(live_by_twos) == len(live)
    for key, digest in digests.items():
        print(key, counts[key], digest.hexdigest())
    print("Nonprimitive odd part, missed with whole-z check, distinct removed",
          counts["nonprimitive"], counts["only odd part a power"], counts["eligible"]-len(live))
    print("Eligible by valuation of z", eligible_by_twos)
    print("Live by valuation of z", live_by_twos)
    print("Live endpoints and digits", live[0], live[-1],
          digits(4*live[0]**4), digits(4*live[-1]**4))
    return live, groups


def price_digest(live, groups):
    def height(z):
        return int((N*(2+4*arb(z).log()/arb(2).log())).floor().unique_fmpz())

    hist = Counter()
    with ctx.workprec(192):
        low, high = height(live[0])-374, height(live[-1])-38
        for a, blocks in enumerate(groups):
            d = 2+4*a
            for first, last, count in blocks:
                lower, upper = height(first)-374, height(last)-38
                b = lower//SPAN
                bound = min(high, ((upper+QUANTUM-1)//QUANTUM)*QUANTUM)
                assert low <= lower < upper <= bound and b in (316, 317)
                hist[b, bound, d] += count
    assert hist.total() == len(live)
    data = b"".join(pack("<IIII", *key, count) for key, count in sorted(hist.items()))
    print("Blocks, classes, low, high, histogram SHA-256",
          sum(map(len, groups)), len(hist), low, high, sha256(data).hexdigest())


def sample(live):
    """Choose a sorted rank after every probable prime, testing the odd part's sign."""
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
        odd = z//(z & -z)
        symbol = int(jacobi(odd, q))
        assert symbol == jacobi(z, q)
        twist = int(powmod(2, (q-1)//4, q))
        direct = int(powmod(4*z**4, N*t, q))
        assert direct in (1, q-1) and direct == symbol*twist % q
        wanted = 1-2*(t & 1)
        compatible = direct == wanted % q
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
        raise RuntimeError("Enable census checks")
    xs, ys, low, high = geometry()
    live, blocks = census(xs, ys, low, high, screen(xs, ys))
    price_digest(live, blocks)
    sample(live)
