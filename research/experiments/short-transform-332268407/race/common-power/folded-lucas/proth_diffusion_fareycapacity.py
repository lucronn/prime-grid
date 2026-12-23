"""How much can perfect guidance on fixed signatures gain in twelve attempts?"""

from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import comb, prod
from time import process_time

from flint import arb

from proth_diffusion_fareycompass import (
    CHANNELS, FIRST, K, LIMIT, SPACE, TRAIN, channels, convolve, ctx, eligible, fmpz,
    forms, np, prime_table, signature,
)
from proth_diffusion_fareypool import SIZE, U
from proth_diffusion_fareysample import new_roots
from proth_diffusion_fareyshift import OTHER, direct, previous, strike


N = 16_670_138
BELT_HASH = "5d23d50a61738e278a0eed60b27fd069deb569d83e723734742f8660238bc042"
MASK_HASH = "1b6c0e23431076bb404cea9d343d53cb180788bf61b379383c378006594e50c5"
PREFIX_PRIMES = (2_796_203, 15_790_321, 3_033_169, 6_700_417,
                 25_781_083, 18_837_001, 22_253_377, 308_761_441)


def snapshot():
    mask = previous()
    strike(mask, direct(LIMIT, 8*LIMIT, U, FIRST))
    for i in OTHER.values():
        mask[i] = 0
    strike(mask, {p: new_roots(p) for p in (1_635_031, 1_997_321)})
    assert sha256(mask).hexdigest() == BELT_HASH
    raw = 0
    for p in PREFIX_PRIMES:
        assert fmpz(p).is_prime()
        for start in new_roots(p):
            for i in range(start, SIZE, p):
                assert (1+29*(FIRST+6*i)**2*pow(2, 2*U+1, p)) % p == 0
                mask[i] = 0
                raw += 1
    assert raw == 142 and mask.count(1) == N and sha256(mask).hexdigest() == MASK_HASH
    return mask


def frequency(mask, tables):
    live = np.frombuffer(mask, dtype=np.uint8)
    bins = np.zeros(SPACE, dtype=np.int64)
    chunk = 1 << 21
    for offset in range(0, SIZE, chunk):
        block = offset+np.flatnonzero(live[offset:offset+chunk]).astype(np.int32)
        words = signature(U, block, tables)
        bins += np.bincount(words, minlength=SPACE)
    assert bins.sum() == N
    return bins


def training_density(tables):
    small = prime_table(LIMIT)
    rows = [row for row in forms(LIMIT) if small[row[0]] == row[0]]
    primorial = fmpz.primorial_ui(LIMIT)
    groups = [signature(u, eligible(u, 0, rows, primorial), tables) for u in TRAIN]
    return convolve(np.bincount(np.concatenate(groups), minlength=SPACE))


def miss(n, h, tests):
    k = min(n, tests)
    return Fraction(comb(n-h, k), comb(n, k))


def as_ball(x):
    return arb(x.numerator)/x.denominator


def optimal(hist, p, attempts, cap):
    """Integrate the maximum conditional hit chance. Truncate large winner counts."""
    laws = []
    thresholds = set()
    error = arb(0)
    for n in range(1, len(hist)):
        count = int(hist[n])
        if not count:
            continue
        probs = {}
        for h in range(1, min(n, cap)+1):
            chance = 1-miss(n, h, attempts)
            probability = comb(n, h)*p**h*(1-p)**(n-h)
            probs[chance] = probs.get(chance, arb(0))+probability
            thresholds.add(chance)
        laws.append((count, probs))
        error += count*comb(n, cap+1)*p**(cap+1)
    expectation = arb(0)
    last = Fraction(0)
    for t in sorted(thresholds):
        cdf = arb(1)
        for count, probs in laws:
            tail = sum((mass for hit, mass in probs.items() if hit >= t), arb(0))
            cdf *= (1-tail)**count
        expectation += as_ball(t-last)*(1-cdf)
        last = t
    return expectation, expectation+error


def controls():
    """Check concentrating the budget by exhaustive allocation, then integrate."""
    total = 0
    for sizes in ((1, 3, 4), (3, 3, 3), (4, 5), (6, 2, 2)):
        for k in (1, 2, 3, 4):
            plans = [v for v in product(*(range(n+1) for n in sizes)) if sum(v) == k]
            result = Fraction(0)
            for hits in product(*(range(n+1) for n in sizes)):
                best = min(prod(miss(n, h, x) for n, h, x in zip(sizes, hits, v))
                           for v in plans)
                assert best == min(miss(n, h, k) for n, h in zip(sizes, hits))
                weight = prod(comb(n, h)*2**(n-h) for n, h in zip(sizes, hits))
                result += (1-best)*Fraction(weight, 3**sum(sizes))
                total += 1
            exact, _ = optimal(np.bincount(sizes), arb(1)/3, k, max(sizes))
            assert exact.overlaps(as_ball(result))
    print("Allocation and integral checks", total)


def advice(p):
    need = ((arb("0.5").log()/(-p).log1p())/K).ceil()
    for b in (18, 19, 20):
        covered = min(N, K*(1 << b))
        print("Advice bits and best probability", b, (1-(1-p)**covered).str(13))
    print("Required number of size-12 lists", need)


def information(p):
    """Dual lower bound and a constructive upper bound in bits of mutual information."""
    rows = []
    for h in range(1, 33):
        mass = comb(N, h)*p**h*(1-p)**(N-h)
        chance = as_ball(1-miss(N, h, K))
        rows.append((mass, chance))
    lo, hi = 1., 1e9
    for _ in range(64):
        c = (lo+hi)/2
        success = sum(float(m)*c*float(a)/(1+(c-1)*float(a)) for m, a in rows)
        if success < .5:
            lo = c
        else:
            hi = c
    tilt = arb(hi+0.0001)
    success = sum(m*tilt*a/(1+(tilt-1)*a) for m, a in rows)
    assert success > arb("0.5")
    normalizer = sum(m*((tilt-1)*a).log1p() for m, a in rows)
    tail = comb(N, 33)*p**33
    lower = ((arb("0.5")-tail)*tilt.log()-normalizer)/arb(2).log()
    upper = (success*tilt.log()-normalizer)/arb(2).log()
    assert upper-lower < arb("0.00000001")
    print("Tilt, success on first 32 counts", tilt.str(13), success.str(15))
    print("Information interval in bits", lower.str(14), upper.str(14))


def stepped_heat(values, exponent, upwards):
    """Integer enclosure of convolution with (K / K(0)) ** exponent."""
    a, b = 19**exponent, 6**exponent
    matrix = np.array([[a, b, 1, b], [b, a, b, 1], [1, b, a, b], [b, 1, b, a]],
                      dtype=np.int64)
    adjust = a-1 if upwards else 0
    for _ in range(CHANNELS):
        assert int(values.max())*(a+2*b+1)+adjust < 2**63
        values = ((values.reshape(-1, 4)@matrix+adjust)//a).T.ravel()
    return values


def neighbor_check(density):
    margin = 2**63
    for j in range(CHANNELS):
        block = density.reshape(-1, 4, 4**j)
        for b in range(4):
            left = block[:, b]
            right = block[:, (b+1) % 4]
            gap = 2*np.minimum(left, right)-np.maximum(left, right)
            margin = min(margin, int(gap.min()))
    assert margin > 0 and 2*12**2 < 19**2
    print("Smallest adjacent 2*min-max", margin)


def bounded_temperature(bins, lower, upper):
    """Uniform ceiling for adaptive nonnegative sources and any power from 0 to 2."""
    scale = 1 << 16
    clip = 10
    weights = np.minimum(clip*scale, (bins*scale*256**2)//upper**2)
    nearby = stepped_heat(weights, 2, False)-weights
    a = 19**2
    total = Fraction(a+2*6**2+1, a)**CHANNELS
    deduction = -int((-clip*scale*(total-1))//1)
    extra = np.maximum(0, 2*nearby-deduction)
    assert 100*int(extra.max())*int(lower.max())**2 < 2**63
    # Round down the relative normalizer in hundredths, ignoring empty target cells.
    units = 100*bins+100*extra*lower**2//(scale*256**2)
    capped = np.maximum(K*100, units)
    # A label's hit probability is at most min(1,K / normalizer).
    per_label = (K*100*10**9+capped-1)//capped
    assert N*10**9 < 2**63
    ceiling = arb("1.78825")*int(np.sum(bins*per_label))/(N*10**9)
    print("Tempering through power two, upper probability", ceiling.str(13))
    assert ceiling < arb("0.5")


def strong_temperature(bins, lower, upper, p):
    """Constructive floor for a single oracle-chosen impulse with fourth-power scores."""
    scale = 1 << 16
    assert int(bins.max())*scale*256**4+int(lower.max())**4 < 2**63
    weights = (bins*scale*256**4+lower**4-1)//lower**4
    outside = stepped_heat(weights, 4, True)-weights
    unit = scale*256**4
    assert 10*int(outside.max())*int(upper.max())**4+unit < 2**63
    tenths = (10*outside*upper**4+unit-1)//unit
    assert tenths.min() >= 0 and tenths.max() < 1000
    sizes = np.arange(1, bins.max()+1, dtype=np.int64)[:, None]
    spill = np.arange(tenths.max()+1, dtype=np.int64)
    # At each draw replace every miss outside the specified class.
    value = np.zeros((int(bins.max())+1, len(spill)), dtype=np.int64)
    for _ in range(K):
        value[1:] = (10**10+10*(sizes-1)*value[:-1]+spill*value[1:])//(10*sizes+spill)
    score = value[bins, tenths]//10**6
    # Probability that some class worth at least j/1000 contains a winner.
    coverage = np.zeros(1001, dtype=np.int64)
    np.add.at(coverage, score, bins)
    amounts = np.cumsum(coverage[:0:-1])
    floor = sum(1-(1-p)**int(x) for x in amounts)/1000
    print("Max outside tenths, power four lower probability", tenths.max(), floor.str(13))
    assert floor > arb("0.5")


def soft(bins, tables):
    """Allow completely arbitrary nonnegative source terms in the heat equation."""
    minimum = int(convolve(bins).min())
    peak = 19**CHANNELS
    density = training_density(tables)
    neighbor_check(density)
    lower = density >> 36
    upper = lower+1
    assert lower.min() > 0 and upper.max() < 1024
    bounded_temperature(bins, lower, upper)
    strong_temperature(bins, lower, upper, arb("1.78825")/N)
    low, high = int(density.min()), int(density.max())
    print("Min diffused population, max term, training denominator extrema",
          minimum, peak, low, high)
    for name, correction in (("Unweighted", arb(1)), ("Posterior", arb(high)/low)):
        bound = sum(correction*peak/(minimum-i*peak) for i in range(K))
        print(name, "twelve-draw upper bound", (arb("1.78825")*bound).str(12))


def main():
    ctx.threads = 1
    ctx.prec = 192
    start = process_time()
    tables = channels()
    mask = snapshot()
    ready = process_time()
    bins = frequency(mask, tables)
    del mask
    counted = process_time()
    print("Mask and grouping CPU", ready-start, counted-ready)
    print("Bin digest", sha256(bins.astype("<u4").tobytes()).hexdigest())
    controls()
    p = arb("1.78825")/N
    advice(p)
    information(p)
    for bits in (18, 19, 20):
        merged = bins.reshape(-1, 1 << bits).sum(axis=0)
        hist = np.bincount(merged)
        low, high = optimal(hist, p, K, 3)
        union = int(np.minimum(merged, K).sum())
        print("Bits, empty, maximum, covered", bits, hist[0], len(hist)-1, union)
        print("Optimal hit interval, union ceiling", low.str(13), high.str(13),
              (1-(1-p)**union).str(13))
    soft(bins, tables)
    print("Internal CPU", process_time()-start)


if __name__ == "__main__":
    main()
