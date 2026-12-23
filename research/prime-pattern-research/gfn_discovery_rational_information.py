"""Information needed to select a cover after observing the higher screen."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, prod

from flint import arb, ctx

from gfn_discovery_rational_supply import masks
from structure import primes_through


K = 2**22
NEIGHBORS = 34_912
PAIR_BITS = 1932
WHEEL = primes_through(41)[1:]


def mean_limit(t):
    assert 430_000 <= t <= 3_129_803
    early = 1-arb(".412062186205")*(1-2*arb(".015386471596"))
    assert early < arb(".60061819")
    late = arb(".09674630136322")+arb(".00760143881745")+arb(".00878699945115")
    p = (-late/2).exp()
    return arb(".60061819")*t*p+24045*(1-p)


def bennett_bits(t, n):
    mean = mean_limit(t)
    if mean >= n:
        return arb(0)
    c = arb(t)/K
    v = arb(".505")*(t-mean**2/t)
    theta = (1+c*(n-mean)/v).log()/c
    phi = ((theta*c).exp()-1-theta*c)/c**2
    assert theta > arb("1.01")*phi*mean/t
    return (theta*(n-mean)-phi*v)/arb(2).log()


def wheel_sum(j):
    assert len(WHEEL) == 12 and j in (2, 3)
    density = prod(1-arb(1)/p for p in WHEEL)
    return density/((j-1)*K**(j-1))+arb(2**len(WHEEL))/K**j


def product_margin(t, n, tilt):
    """Return theta*n minus the fixed-list log moment, in nats."""
    alpha = 1-1/tilt
    independent = n*tilt.log()-t*(1+(tilt-1)*mean_limit(t)/t).log()
    pairs = alpha**2*t*NEIGHBORS*wheel_sum(2)/2
    triples = (alpha*t)**3*wheel_sum(3)/6
    assert alpha*t < K
    return independent-(pairs+triples)/(1-alpha*t/K)


def product_bits(t, n):
    mean = mean_limit(t)
    if mean >= n:
        return arb(0)
    tilt = n*(t-mean)/((t-n)*mean)
    return product_margin(t, n, tilt)/arb(2).log()


def boundary(score, n, budget):
    # The last failing t also covers every smaller list by padding.
    lo, hi = 2_220_000, 3_129_803
    assert score(lo, n) > budget >= score(hi, n)
    while hi-lo > 1:
        t = (hi+lo)//2
        if score(t, n) > budget:
            lo = t
        else:
            hi = t
    assert score(lo, n) > budget >= score(hi, n)
    print(score.__name__, "budget, first open, adjacent lower bits", budget, hi,
          score(lo, n).str(14), score(hi, n).str(14))


def two_map_limit():
    t = 2_220_000
    lo, hi = 1_260_000, 1_400_000
    while hi-lo > 1:
        n = (lo+hi)//2
        if product_bits(t, n) > PAIR_BITS:
            hi = n
        else:
            lo = n
    assert product_bits(t, lo) <= PAIR_BITS < product_bits(t, hi)
    print("Two-map mean below", hi, "bits at neighbors",
          product_bits(t, lo).str(13), product_bits(t, hi).str(13))
    late = arb(".101087296434")+arb(".008053088075")+arb(".00932001100056")
    rate = arb("1.781072417990198")*79*(late+arb("1e-12")).exp()/(333192839-999742)
    error = arb(256)/(2**55-1)
    for rho in (arb(1), arb(".99")):
        hit = 1-(1-rate*rho)**hi+error
        assert hit < arb(".47")
        print("Gross two-map chance below", hit.str(15))


def key_capacity(keys, gram):
    """Curved degree term on a padded rectangle with exactly this many vertices."""
    z = arb(keys)/2
    density = arb(3_875_219)/2400**2
    spread = 2*arb("106.421")*z*((z/2400)*(1-z/2400)).sqrt()
    capacity = density*z**2+spread+gram*z*(1-z/2400)
    return min(3_129_803, int(capacity.floor().unique_fmpz()))


def unequal_axes(keys, n, gram):
    t = key_capacity(keys, gram)
    mean = mean_limit(t)
    tilt = n*(t-mean)/((t-n)*mean)
    residual = comb(4800, keys)
    sum_weights = arb(0)
    start = (keys+1)//2
    for x in range(start, start+72):
        y = keys-x
        ways = comb(2400, x)*comb(2400, y)*(1 if x == y else 2)
        residual -= ways
        left = arb(x*(2400-x)).sqrt()
        right = arb(y*(2400-y)).sqrt()
        capacity = arb(3_875_219)*x*y/2400**2
        capacity += arb("106.421")*(y*left+x*right)/2400
        capacity += gram*left*right/2400
        bound = min(t, int(capacity.floor().unique_fmpz()))
        sum_weights += ways*(-product_margin(bound, n, tilt)).exp()
    assert residual > 0
    sum_weights += residual*(-product_margin(t, n, tilt)).exp()
    return -sum_weights.log()/arb(2).log()


def screen_price(n, price, adaptive, compressed):
    gram = arb(937_710).sqrt()/3
    if compressed:
        h = arb(3_875_219)/2400-1600
        deviation = arb("106.421")
        assert 0 < deviation/(gram-h) < (arb(1300)/1100).sqrt()
        gram -= deviation**2/(gram-h)
        assert gram > 0

    def gap(keys):
        bits = product_bits(key_capacity(keys, gram), n)
        if adaptive:
            bits -= arb(comb(4800, keys)).log()/arb(2).log()
        return bits

    lo, hi = 3700, 4400
    assert gap(lo) > 0 >= gap(hi)
    while hi-lo > 1:
        k = (lo+hi)//2
        if gap(k) > 0:
            lo = k
        else:
            hi = k
    assert gap(lo) > 0 >= gap(hi)
    saved = arb("1955.374023634318")*(4800-hi)/4800
    fraction = saved/arb(price)
    print("Compressed, adaptive, keys, capacities, excess bits before and at opening",
          compressed, adaptive, hi, key_capacity(lo, gram), key_capacity(hi, gram),
          gap(lo).str(12), gap(hi).str(12))
    print("Linear saving, percent, speedup", saved.str(12), (100*fraction).str(12),
          (1/(1-fraction)).str(12))
    if adaptive:
        margin = unequal_axes(hi, n, gram)
        print("Unequal axes, keys, margin in bits", hi, margin.str(14))
        if margin > 0:
            hi += 1
            other = unequal_axes(hi, n, gram)
            assert other < 0
            corrected = arb("1955.374023634318")*(4800-hi)/4800
            share = corrected/arb(price)
            print("Next keys, margin, years, percent, speedup", hi, other.str(14),
                  corrected.str(14), (100*share).str(14), (1/(1-share)).str(14))


def controls():
    """Enumerate a two-column correlated example and an adaptive two-row cover."""
    first, second = masks(3, 0), masks(5, 2)
    checked = violations = 0
    for rows, excess, future in ((first, 2, Fraction(4, 5)), (second, 0, Fraction(1))):
        k = 3 if rows is first else 5
        for t in range(1, 5):
            for indices in combinations(range(4), t):
                for b in (Fraction(1, 8), Fraction(1, 2), Fraction(1)):
                    alpha = b/(1+b)
                    eta = b*future/(1+b*future)
                    top = sum(prod(1 if row[i] else 1-eta for i in indices)
                              for row in rows)/len(rows)
                    bottom = (1-eta/k)**t
                    pair = alpha**2*t*excess/(2*k*k)
                    triple = (alpha*t/k)**3/6
                    assert top/bottom-1 <= (pair+triple)/(1-alpha*t/k)
                    violations += top > bottom
                    checked += 1
    assert violations

    # Choose the first pair with the most survivors. Its information is its entropy.
    pairs = list(combinations(range(4), 2))
    chosen = Counter()
    counts = Counter()
    wins = 0
    histories = len(first)*len(second)
    for a, b in product(first, second):
        scores = {pair: sum(a[i] and b[i] for i in pair) for pair in pairs}
        best = max(scores, key=scores.get)
        chosen[best] += 1
        wins += scores[best]
        for key, value in scores.items():
            counts[key] += 2**value
    assert wins*15 > 16*histories
    information = sum(arb(v)/histories*(arb(histories)/v).log() for v in chosen.values())
    mgf = sum(chosen[key]*counts[key] for key in pairs)
    direct = arb(2).log()*wins/histories-(arb(mgf)/histories**2).log()
    assert 0 < direct < information
    print("Ratios, failures of independent comparison, histories, selected sum, information (nats)",
          checked, violations, histories, wins, information.str(12))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the arithmetic checks")
    with ctx.workprec(160):
        controls()
        two_map_limit()
        for n, price in ((1_545_474, "112524.691365"), (1_561_099, "113642.000729")):
            for score in (bennett_bits, product_bits):
                bits = score(2_220_000, n)
                print("Expected slate floor, score, two-map bits", n, score.__name__, bits.str(16))
                assert bits > PAIR_BITS
                if score is product_bits:
                    assert bits > 90_000
                for budget in (0, PAIR_BITS):
                    boundary(score, n, budget)
            for compressed, adaptive in product((False, True), repeat=2):
                screen_price(n, price, adaptive, compressed)
