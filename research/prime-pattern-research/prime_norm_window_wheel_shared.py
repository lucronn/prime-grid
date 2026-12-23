"""Finite-order common-slope screening, with padded random live subsets."""

from collections import Counter
from decimal import Decimal as D
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import ceil, comb, expm1, gcd, isqrt, log, prod
from random import Random

import prime_norm_window_wheel_buchstab as draw
import prime_norm_window_wheel_caps as caps
import prime_norm_window_wheel_repack as pack

HALF = D(".5")
BASE_LOSS = caps.ERRORS + caps.PAD + draw.EXTRA + D(2)**-100
UPPER_PAIR = draw.PADDING*caps.PU**2
HEAD = 192
ORDERS = (4, 6, 8)
WHEEL = pack.WHEEL


def is_prime(n):
    return n > 1 and all(n % p for p in range(2, isqrt(n)+1))


def poly(coefficients, j):
    return sum(x*j**i for i, x in enumerate(coefficients))


def wraps(coefficients, j, bits, head):
    top = [x >> (bits-head) for x in coefficients]
    val = poly(top, j)
    span = sum(j**i for i in range(len(top)))
    return val >> head, (val+span)//(2**head-1)


def check_seeds():
    counts = Counter()
    primorial = 1
    for g in range(2, 257):
        if is_prime(g-1):
            primorial *= g-1
        d = (pow(2, draw.V_BITS, primorial)-1) % primorial
        assert d < 2**400
        for gap in range(1, g):
            assert gcd(pow(2, draw.V_BITS, gap)-d, gap) == 1
            counts["units"] += 1
    span = sum(255**i for i in range(8))
    assert span < 2**57
    assert 256*(Fraction(4*span, 2**HEAD-1)+Fraction(2, 2**512)) < Fraction(1, 2**123)
    assert (256+8).bit_length()+400+128 < draw.V_BITS
    for modulus, k, g in ((25, 4, 5), (49, 6, 7), (121, 8, 10)):
        for nodes in combinations(range(g), k):
            det = prod(b-a for a, b in combinations(nodes, 2))
            assert gcd(det, modulus) == 1
            targets = [(19*x+3*x**3+7) % modulus for x in nodes]
            for x in range(g):
                value = sum(y*prod((x-j)*pow(i-j, -1, modulus) for j in nodes if i != j)
                            for i, y in zip(nodes, targets))
                assert value % modulus == (19*x+3*x**3+7) % modulus
                counts["interpolated"] += 1
    assert len({(a, (a+3*b) % 9) for a, b in product(range(9), repeat=2)}) < 9**2
    rng = Random(2026122001)
    for bits, g in ((47, 8), (89, 12)):
        base = prod(p for p in range(2, g) if is_prime(p))
        d = (2**bits-1) % base
        modulus = 2**bits-d
        for k in ORDERS:
            for _ in range(24):
                coeff = [rng.randrange(modulus) for _ in range(k)]
                for j in range(g):
                    q, val = divmod(poly(coeff, j), modulus)
                    lo, hi = wraps(coeff, j, bits, 8)
                    assert lo <= q <= hi
                    counts["ambiguous short"] += lo != hi
                    lo, hi = wraps(coeff, j, bits, bits-base.bit_length()-1)
                    assert lo == q == hi
                    for p in (17, 101, 65537):
                        reduced = poly([x % p for x in coeff], j)
                        assert (reduced-q*(modulus % p)) % p == val % p
                        counts["wrong uncorrected"] += reduced % p != val % p
                        counts["reductions"] += 1
    assert counts["wrong uncorrected"] and counts["ambiguous short"]
    print("seeds", counts, "span", span)


def check_sampling():
    counts = Counter()
    for n in range(1, 9):
        for m in range(1, n+1):
            for cap in range(1, m+1):
                for live in range(n+1):
                    size = max(live, m)
                    ways = comb(size, cap)
                    selected = Counter()
                    joint = Counter()
                    for subset in combinations(range(size), cap):
                        ranks = [i for i in subset if i < live]
                        selected.update(ranks)
                        joint.update(combinations(ranks, 2))
                        counts["subsets"] += 1
                        counts["empty"] += not ranks
                        counts["padded"] += len(ranks) < cap
                    assert all(selected[i]*size == ways*cap for i in range(live))
                    assert all(joint[p]*size*(size-1) == ways*cap*(cap-1)
                               for p in combinations(range(live), 2))
                    for start in range(size):
                        window = {(start+j) % size for j in range(cap)}
                        assert len(window) == cap
                        counts["rotations"] += 1
    for size in range(1, 123):
        for left in range(size+1):
            threshold = 256*left//size
            assert 0 <= 256*left-threshold*size < size
            counts["rounded"] += threshold*size != 256*left
    for start, stop in ((0, 128), (1024, 1280)):
        labels = [17+72*i for i in range(start, stop) if gcd(17+72*i, 35) == 1]
        survivors = [x for x in labels if gcd(x, 11*13) == 1]
        primes = [x for x in labels if is_prime(x)]
        assert set(primes) <= set(survivors)
        assert len(primes) < len(survivors) < len(labels)
        for x in survivors:
            norm = sum(isqrt(x-2*y*y)**2 == x-2*y*y for y in range(1, isqrt(x//2)+1))
            score = 948819*prod(norm-a for a in (0, 2, 4, 8, 16, 32)) % 2**20
            if score != int(x in primes):
                assert any(x % (p*p) == 0 for p in range(2, isqrt(x)+1))
                counts["repeat errors"] += 1
        print("labels", start, len(labels), len(survivors), len(primes))
    print("selection", counts)


def series(g, k, h):
    return sum(comb(g, i+1)*(-h)**i for i in range(k))


def check_stopping():
    counts = Counter()
    for k in ORDERS:
        g = k+1
        # The first k independent values and their sum modulo 5 are
        # k-wise independent. Count wins by prefix state, including
        # triples that would terminate the actual decoder.
        for labels in ((0, 0, 0, 0, 1), (0, 0, 0, 1, 2), (0, 0, 0, 1, 3)):
            states = Counter({(0, 0): 1})
            for _ in range(k):
                after = Counter()
                for (total, first), weight in states.items():
                    for a, x in enumerate(labels):
                        after[(total+a) % 5, first or x] += weight
                states = after
            wins = sum(weight for (total, first), weight in states.items()
                       if (first or labels[total]) == 1)
            h = Fraction(sum(x > 0 for x in labels), 5)
            s = Fraction(labels.count(1), 5)
            assert Fraction(wins, 5**k) >= s*series(g, k, h)
            counts["stopped laws"] += 1
            counts["dependence"] += Fraction(wins, 5**k) != s*series(g, g, h)
    # A slope mixture with perfect positive dependence across panels.
    assert 1-Fraction(7, 8)**8 > HALF > Fraction(1, 8)
    for g in (16, 35, 80, 256):
        h = Fraction(9, 8*g)
        for k in ORDERS:
            assert g/3 < series(g, k, h) <= series(g, g, h)
            counts["series"] += 1
    assert counts["dependence"]
    for weights in product(range(4), repeat=4):
        # Counts one through four, with the rest empty. A true
        # singleton wins, a triple stops, and even words are skipped.
        s, pairs, bad, more = (Fraction(weight, 256) for weight in weights)
        mean = s+2*pairs+3*bad+4*more
        two = pairs+3*bad+6*more
        clean = max(0, mean-2*two)
        assert s >= clean+3*bad or clean == 0
        chance = 0
        for g in range(1, 17):
            chance = s+(1-s-bad)*chance
            assert chance >= 1-(1-clean)**g
            counts["independent"] += 1
    print("stopping", counts)


@lru_cache(None)
def batches(b):
    if b == WHEEL:
        return 0
    count = (pack.PRIME_COUNTS[b]-pack.PI_WHEEL if b in pack.PRIME_COUNTS
             else pack.visits(b)[1])
    return (count+65535)//65536


@lru_cache(None)
def charges(g, k, style):
    length = caps.N//g
    n = g*length
    free, old_tape = draw.calendar(g, 1, False)
    tape = old_tape if not k else (k*draw.V_BITS+draw.SLOPE_BITS+7)//8
    tape += 16*{"prefix": 0, "rotate": g, "subset": n}[style]
    packed = n*8+(n+7)//8+3*g
    free -= D(tape)/10**9+D(tape+packed)/pack.TRANSPORT
    free -= n*pack.PER_RANK*(1+(style == "subset"))
    wide = k+2 if k else 2*g+1
    fee = D("8.015529")+65536*wide*D(".000009622")+D(tape)/pack.TRANSPORT
    return free, fee, tape


def price(g, k, b, style, ns=1000, multiplier=1):
    free, fee, tape = charges(g, k, style)
    update = D(g*65536*ns)/10**9 if k else D(0)
    early = (g if b > WHEEL else 0)+multiplier*batches(b)*(fee+update)
    return free-early, early, tape


@lru_cache(None)
def moments(g, b):
    length = caps.N//g
    low, high = pack.survival(b)
    center = max(low, min(HALF, high))
    mean = 1+(length-1)*(high+pack.EPS)
    variance = (length-1)*center*(1-center)+3*length**2*pack.EPS
    return mean, variance


def padding(g, b, offset):
    if b == WHEEL:
        return caps.N//g
    length = caps.N//g
    _, var = moments(g, b)
    return min(length, max(1, ceil(length*pack.survival(b)[1]+offset*var.sqrt())))


def coefficients(g, b, m, style):
    length = caps.N//g
    if b == WHEEL:
        return caps.PL, UPPER_PAIR, -UPPER_PAIR, caps.PU, pack.repeat(b, "norm")*g
    mean, var = moments(g, b)
    gap = mean-m
    denominator = m+(gap+(var+gap**2).sqrt())/2
    marginal = length*(caps.PL-D(2)**-60)/denominator
    pair = length*(length-1)*UPPER_PAIR/m
    if style == "rotate":
        return marginal-pair, D(0), D(0), length*caps.PU/m, D(0)
    return marginal, pair/(m-1), -pair/(m-1), length*caps.PU/m, D(0)


def loss(g, b):
    return BASE_LOSS+(g*(caps.N//g)*pack.repeat(b, "norm") if b > WHEEL else 0)


def floor(g, k, b, m, cap, style):
    linear, square, correction, h, debit = coefficients(g, b, m, style)
    good = cap*(linear-correction-square*cap)
    assert 0 < good <= cap*h and cap <= m
    gross = good*series(g, k, h*cap) if k else 1-(1-good)**g
    return gross-loss(g, b)-debit*cap


def least(g, k, b, m, style, row, target):
    linear, square, correction, h, debit = row
    terms = [comb(g, i+1)*(-1)**i for i in range(k)]

    def passes(cap):
        good = cap*(linear-correction-square*cap)
        if not k:
            return 1-(1-good)**g >= target+debit*cap
        scale = h*cap
        value = 0
        for coeff in reversed(terms):
            value = value*scale+coeff
        return good*value >= target+debit*cap

    if not passes(m):
        return None
    lo, hi = 0, m
    while hi-lo > 1:
        mid = (lo+hi)//2
        if passes(mid):
            hi = mid
        else:
            lo = mid
    return hi


def by_position(g, k, b, m, cap, style):
    length = caps.N//g
    single = pack.inclusion(length, m, b)*D(cap)/m if b > WHEEL else D(cap)/length
    expected = length*(caps.PL-(D(2)**-60 if b > WHEEL else 0))*single
    pair = comb(length, 2)*UPPER_PAIR
    if b == WHEEL:
        pair = comb(cap, 2)*UPPER_PAIR
    elif style == "subset":
        pair *= D(comb(cap, 2))/comb(m, 2)
    else:
        pair *= D(cap)/m
    clean = expected-2*pair
    h = length*caps.PU*cap/m
    if k:
        gross = clean*sum(sum(comb(i, j)*(-h)**j for j in range(min(i+1, k)))
                          for i in range(g))
    else:
        gross = D(0)
        for _ in range(g):
            gross += clean*(1-gross)
    return gross-BASE_LOSS-g*(length if b > WHEEL else cap)*pack.repeat(b, "norm")


def grid(style, k, ns=1000, multiplier=1, fixed=None):
    best = None
    tested = 0
    if fixed:
        cells = [fixed]
    elif style == "prefix":
        cells = [(g, WHEEL) for g in range(16, 257)]
    else:
        cells = [(g, b) for g in range(16, 257) for b in range(26, 41)]
    # A relaxed, collision-free bound limits the number of full
    # calculations. Visit the most promising price envelopes first.
    active = []
    for g, b in cells:
        cash = price(g, k, b, style, ns, multiplier)[0]
        if cash <= 0:
            continue
        target = float(HALF+loss(g, b))
        necessary = -expm1(log(1-target)/g)
        denom = float(moments(g, b)[0]) if b > WHEEL else caps.N//g
        cap = max(1, int(necessary*denom/((caps.N//g)*float(caps.PL)))-1)
        active.append((float(cash)/(g*cap), g, b, target, float(cash)))
    for ceiling, g, b, target, cash in sorted(active, reverse=True):
        if best and ceiling < best[0]-1e-10:
            break
        for j in ((0,) if b == WHEEL else range(-4, 5)):
            m = padding(g, b, j)
            row = tuple(map(float, coefficients(g, b, m, style)))
            cap = least(g, k, b, m, style, row, target)
            tested += 1
            if cap is None:
                continue
            result = cash/(g*cap), g, b, j, m, cap
            if best is None or result > best:
                best = result
    assert best
    _, g, b, j, m, cap = best
    net = floor(g, k, b, m, cap, style)
    prev = floor(g, k, b, m, cap-1, style)
    assert prev < HALF <= net
    for slots, expected in ((cap, net), (cap-1, prev)):
        assert abs(by_position(g, k, b, m, slots, style)-expected) < D("1e-55")
    cash, early, tape = price(g, k, b, style, ns, multiplier)
    rate = cash/(g*cap)
    print(style, k, ns, multiplier, "g b j m cap", g, b, j, m, cap,
          "net", f"{net:.12f}", f"{prev:.12f}", "total", g*cap,
          "rate", f"{rate:.10f}", "cash", f"{cash:.3f}",
          "early", f"{early:.3f}", "tape", tape, "evaluated", tested)
    return rate, g, b, m, cap, cash


def compare():
    for style in ("rotate", "subset"):
        m = 176401
        print("prior slots", style, floor(35, 4, 34, m, 115372, style))
    assert caps.PU*caps.N < D("1.125")
    for style in ("prefix", "rotate", "subset"):
        candidates = [grid(style, k) for k in ORDERS]
        if style == "subset":
            chosen = max(candidates)
    rate, g, b, m, cap, cash = chosen
    for ns, multiplier in ((60, 1), (100, 1), (1000, 2)):
        max(grid("subset", k, ns, multiplier) for k in ORDERS)
    independent = grid("subset", 0)
    controls = [independent, grid("subset", 0, fixed=(g, b)),
                grid("prefix", 0), grid("prefix", 0, fixed=(g, WHEEL))]
    for old_g, old_b in ((35, 34), (34, 25)):
        old_cap = pack.least_cap(old_g, old_b)
        old_rate, _, _, _, old_cash = pack.quote(old_g, old_b, old_cap)
        controls.append((old_rate, old_g, old_b, 0, old_cap, old_cash))
    for old_rate, old_g, old_b, _, old_cap, old_cash in controls:
        delta = cash-old_rate*g*cap
        print("control", old_g, old_b, old_cap, f"{old_rate:.9f}",
              "early+fixed differential", f"{old_cash-cash:.4f}",
              "sec saved", f"{delta:.4f}", "fraction", f"{delta/caps.YEAR:.9f}",
              "speed", f"{caps.YEAR/(caps.YEAR-delta):.7f}")
    assert 0 < cap <= m <= caps.N//g
    print("selected", "batches", batches(b), "moments", *map(float, moments(g, b)),
          "survival", *map(float, pack.survival(b)), "loss", float(loss(g, b)))
    print("unmasked crossover", (controls[3][-1]-cash)/(g*(controls[3][4]-cap)))


if __name__ == "__main__":
    check_seeds()
    check_sampling()
    check_stopping()
    compare()
