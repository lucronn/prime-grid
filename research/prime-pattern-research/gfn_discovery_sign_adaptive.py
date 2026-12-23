"""Sign-aware price ceilings for the fixed campaign and arbitrary all-miss slates."""

from collections import Counter
from hashlib import sha256
from math import prod
from random import Random

import gmpy2 as mp
import numpy as np
from flint import arb, ctx, fmpz

from gfn_discovery_rational_information import product_margin
from gfn_progression_marks import negatives, packed
from gfn_shift_four import axis
from structure import primes_through


PRIME_PANELS = 4096
DIGEST = "b9b4888cbc6628635b28bffb4c4ba1f7d994a715ba1b59f4227abdf69b2aff70"
SIZE = 2400
PRIVATE = 3_343_618
EXTRA = 3_600_000-PRIVATE
MINIMUM = (1_545_474, 1_561_099)
PRICES = ("112524.691365", "113642.000729")
UNIT = 1_000_000
PRIMARY = ((64, 210000), (128, 820000), (256, 992000))
REFINED = ((64, 753362), (128, 963880), (256, 995558), (512, 999274))


def positions():
    """Replay with a positive binary exponent, then extract the first square root of -1."""
    mask = mp.mpz(prod(primes_through(8192)[1:]))
    rng = Random(2026122101137)
    jobs = []
    levels = Counter()
    while len(jobs) < PRIME_PANELS:
        k = rng.randrange(1 << 48, 13 << 56)
        q = (k << 24)+1
        if mp.gcd(q, mask) != 1:
            continue
        value = int(mp.powmod(2, k, q))
        level = root = 0
        for j in range(1, 24):
            following = value*value % q
            if following == q-1:
                root = q-value
                level = j
            value = following
        if value != 1:
            continue
        assert fmpz(q).is_prime() and root**2 % q == q-1
        jobs.append((k, (root << 87) % q))
        levels[level] += 1
    assert sha256(np.array([k for k, _ in jobs], dtype="<u8")).hexdigest() == DIGEST
    print("Last negative rung by ordinary powering", sorted(levels.items()))
    return jobs


def sign_floor(jobs):
    ks = np.array([k for k, _ in jobs], dtype="<u8")
    symbols = {2: 0}

    def words(entries, base):
        result = []
        for factors in entries:
            word = base
            for p in factors:
                if p not in symbols:
                    symbols[p] = negatives(p, ks)
                word ^= symbols[p]
            result.append(mp.mpz(word))
        return result

    xs, xf = axis(237377, 247389)
    ys, yf = axis(219468, 228725)
    left = words(xf, packed(ks & 1))
    right = words(yf, 0)
    distances = np.array([[mp.hamdist(a, b) for b in right] for a in left], dtype="<u2")
    i, j = map(int, np.unravel_index(distances.argmax(), distances.shape))
    worst = len(jobs)-int(distances[i, j])

    def match(x, y, k):
        return mp.jacobi(x*y, 1+(k << 24)) == 1-2*(k % 2)

    assert sum(match(xs[i], ys[j], k) for k, _ in jobs) == worst
    for r, (k, _) in enumerate(jobs):
        a, b = r % SIZE, (43*r+1) % SIZE
        assert mp.bit_test(left[a] ^ right[b], r) != match(xs[a], ys[b], k)
    error = (arb(10**9).log()/(2*len(jobs))).sqrt()
    lower = arb(worst)/len(jobs)-error
    print("Minimum, x, y, distances SHA256, one-sided lower", worst, xs[i], ys[j],
          sha256(distances).hexdigest(), lower.str(14))
    return int((lower*UNIT).floor().unique_fmpz())


def rectangle(k, compressed):
    """All multiple-owner products plus unique products in a private rectangle."""
    total = arb(PRIVATE)
    n = SIZE
    density = total/n**2
    gram = arb(440156).sqrt()/2
    spread = (arb(4_717_009_530)/n-(total/n)**2).sqrt()
    h = total/n-n/2
    if compressed and k > n:
        # Both sides have at least k-n entries. Choose a tangent valid at either end.
        ratio = (arb(k-n)/(2*n-k)).sqrt() if k < 2*n else arb(10)
        slope = min(ratio, spread/(gram-h))
        gram += slope*slope*(gram-h)-2*slope*spread
    z = arb(k)/2
    bound = density*z**2+2*spread*z*(z/n*(1-z/n)).sqrt()+gram*z*(1-z/n)
    return min(3_129_803, EXTRA+int(bound.upper().floor().unique_fmpz()))


def all_counts(compressed):
    """One upper tail per cardinality for all covers of that size combined."""
    tilt = arb(".085").exp()
    price = arb(4801*10**12).log()
    ways = 1
    caps = []
    for k in range(4801):
        if k:
            ways = ways*(4801-k)//k
        t = rectangle(k, compressed)
        upper = (arb(ways).log()+price-product_margin(max(430000, t), 0, tilt))/arb(".085")
        caps.append(min(t, int(upper.floor().unique_fmpz())))
    assert ways == 1
    return caps


def rates(caps, cutoff, free, paid):
    # A low-degree vertex receives 'free' edges even when it is uncharged.
    assert 0 <= free < cutoff
    for n, price in zip(MINIMUM, PRICES):
        bound, k = min((k*(cutoff-free)+max(0, n-cap-free*(4800-k)), k)
                       for k, cap in enumerate(caps))
        cost = arb(paid)/UNIT*(bound-arb(".000004"))/(cutoff-free)
        years = arb("1955.374023634318")*(1-cost/4800)
        fraction = years/arb(price)
        print("n, minimizing dense keys, final cap, minimum cost, years, %, speedup", n,
              k, caps[k], cost.str(14), years.str(14), (100*fraction).str(14),
              (1/(1-fraction)).str(14))


def controls():
    # The first two edges have alternate presentations. Charge only the other four.
    representations = ([(0, 0), (1, 1)], [(0, 1), (2, 2)], [(0, 2)], [(1, 2)],
                       [(1, 0)], [(2, 0)])
    cases = 0
    for subset in range(64):
        used = [edge for i, edge in enumerate(representations) if subset >> i & 1]
        degrees = Counter()
        for edge in used:
            if len(edge) == 1:
                x, y = edge[0]
                degrees[x] += 1
                degrees[3+y] += 1
        for threshold in range(1, 4):
            dense = {key for key, value in degrees.items() if value >= threshold}
            inside = sum(len(edge) > 1 or (edge[0][0] in dense and 3+edge[0][1] in dense)
                         for edge in used)
            for free in range(threshold):
                charge = sum(max(0, min(value, threshold)-free) for value in degrees.values())
                assert len(used) <= inside+free*(6-len(dense))+charge-len(dense)*(threshold-free)
                cases += 1
    # For L=8 each of two layers needs a different one of the two diagonal pairs.
    masks = []
    for k in (1, 6):
        q = 1+16*k
        assert fmpz(q).is_prime()
        mask = set()
        for i, (x, y) in enumerate(((2, 5), (3, 11))):
            if mp.jacobi(x*y, q) == (-1)**k:
                mask.update((i, i+3))
        masks.append(mask)
    assert masks == [{0, 3}, {1, 4}]
    print("Private-cover inequalities", cases)


def minorant(lower, cutoff, free, paid, floors):
    # Rounded outward from the two independent partner-count curves.
    for degree in range(1, SIZE+1):
        probability = lower
        for partners, value in floors:
            if degree >= partners:
                probability = max(probability, value)
        assert probability*(cutoff-free) >= paid*max(0, min(degree, cutoff)-free)


def combined(caps, free):
    # Work in units of 10^-8. The second price pays both ends of each private edge.
    slope = 317
    width = 320-free
    scale = 100*UNIT
    alpha = 100*995558-slope*(511-free)
    floor = 0
    for degree in range(1684):
        if degree == 1 and free == 0:
            floor = 400000
        for threshold, value in REFINED:
            if degree == threshold:
                floor = value
        charge = alpha*max(0, min(degree, 320)-free) + slope*width*(degree-free)
        assert charge <= 100*floor*width
    for n, price in zip(MINIMUM, PRICES):
        # One tick is four millionths of a row, covering the exceptional tail.
        ticks = 250000
        rows = n*ticks-1
        cover, k = min((k*width*ticks+max(0, rows-(cap+free*(4800-k))*ticks), k)
                       for k, cap in enumerate(caps))
        incidence = 2*(rows-ticks*EXTRA)-4800*free*ticks
        cost = arb(alpha*cover+slope*width*incidence)/(scale*width*ticks)
        years = arb("1955.374023634318")*(1-cost/4800)
        fraction = years/arb(price)
        print("n, b, k, cap, minimum cost, years, %, speedup", n, free, k, caps[k],
              cost.str(16), years.str(16), (100*fraction).str(16), (1/(1-fraction)).str(16))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    with ctx.workprec(160):
        controls()
        lower = sign_floor(positions())
        print("Empirical floor gate", lower >= 400000)
        assert lower >= 400000
        minorant(400000, 320, 0, 992000, PRIMARY)
        minorant(0, 320, 80, 992000, PRIMARY)
        minorant(400000, 513, 0, 999270, REFINED)
        minorant(0, 513, 63, 999270, REFINED)
        for compressed in (False, True):
            print("Compressed", compressed)
            counts = all_counts(compressed)
            rates(counts, 320, 0, 992000)
            rates(counts, 320, 80, 992000)
            if compressed:
                print("Refined fixed-key rates")
                rates(counts, 513, 0, 999270)
                rates(counts, 513, 63, 999270)
                combined(counts, 0)
                combined(counts, 63)
