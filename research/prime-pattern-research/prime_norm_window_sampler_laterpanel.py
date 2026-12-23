"""Upper bounds for prime selection after a shared first-strike record."""

from collections import Counter
from fractions import Fraction
from itertools import product

from flint import arb, ctx

from prime_norm_window_sampler_afterhit import WINDOW, inherited, path_tail
from prime_norm_window_sampler_cutscan import WALK, inverse_density
from prime_norm_window_sampler_forecast import N, SEGMENTS, START_BITS, WIDTH

TWO = arb(2)
MIN_LIVE = 7_000_000
# Degree, additional binary answers, prefix cap, centered margin, blank margin.
# The last three columns are in thousands of bits.
DEGREES = (
    (5_000, 0, 216_800, 195, 80),
    (6_000, 0, 216_600, 195, 60),
    (7_000, 0, 216_350, 165, 40),
    (7_500, 0, 216_200, 135, 40),
    (4_000, 10, 216_350, 150, 140),
    (5_000, 9, 216_350, 150, 120),
    (6_000, 8, 216_300, 150, 100),
    (7_000, 6, 216_200, 120, 80),
)
# Adaptive addresses per score, Legendre order and the same prefix parameters.
RANKS = (
    (64, 256, 216_650, 180, 120),
    (128, 144, 216_550, 180, 140),
    (256, 92, 216_400, 165, 120),
    (384, 64, 216_350, 150, 120),
    (420, 60, 216_350, 150, 120),
)


def prefix(cap, margin, extra):
    slack = cap-215_976_084-margin
    assert slack > 0
    variance = arb(2_845_000_000)
    missed = (-extra**2/(2*(variance+arb(32)*extra/3))).exp()
    inflation = 1/(1-missed)
    risk = arb(52_100**2)/(52_100**2+slack**2)
    risk += inflation*path_tail(arb(2_224_000_000), 32, margin)
    assert inherited()[1]+TWO**-450 < arb("1.36e-10")
    return risk+arb("1.36e-10"), inflation


def levels(n, bits, cap, extra):
    """Use separate truncations for the early blanks and the late replies."""
    mean = arb("8.11")*n
    assert n < 2**32 and arb("3.3")/32 < arb(".11")

    def tail(limit):
        return (limit*(limit/mean).log()-limit+mean)/(40*TWO.log())

    low, high = 811*n//100, 1_000_000
    while high-low > 1:
        mid = (low+high)//2
        if tail(mid) > bits+155:
            high = mid
        else:
            low = mid
    assert mean < high and tail(high) > bits+150
    spare = START_BITS-WINDOW-cap-2*(extra+1)-3*high-40
    level = 100*int(((spare-bits-1100)/200).floor().unique_fmpz())
    assert level > 0 and spare-2*level > bits+1000
    assert cap+48+2*(extra+1)+WINDOW < START_BITS-1000
    return high, level


def price(n, bits, weight, parameters, exception=0):
    cap, margin, extra = (1000*x for x in parameters)
    loss, inflation = prefix(cap, margin, extra)
    limit, level = levels(n, bits, cap, extra)
    assert inverse_density(40)/TWO.log() < arb("71.29")
    upper = loss+exception+inflation*arb("71.29")*weight/level+TWO**-90
    assert upper < arb(".5")
    print("slots, L, R, early loss, multiplier, upper", n, limit, level,
          float(loss), float(inflation), float(upper))
    return upper


def selection():
    assert N == 768*16_384 and WINDOW == 100_000 and START_BITS == 219_000_000
    for degree, side, *parameters in DEGREES:
        bits = degree*(1+(arb(3*N)/degree).log())/(2*TWO.log())
        assert degree < 3*N//2
        print("degree, extra answers", degree, side)
        price(degree, bits, 2**(side+1), parameters)

    live_mean = arb(".62515")*N
    variance = N*(arb(1)/4+WIDTH*TWO**-351)*(1+WALK)/(1-WALK)
    small = variance/(variance+(N*arb(".624")-MIN_LIVE)**2)
    assert small < arb(".000004337")
    for queries, order, *parameters in RANKS:
        assert 2*order*(order+1) < MIN_LIVE
        response = (1-2*arb(order)*(order+1)/MIN_LIVE)**2
        weight = live_mean/((order+1)**2*response)
        bits = 2*order*arb(6).log()/TWO.log()
        print("queries per score, order", queries, order)
        price((2*order+1)*queries, bits, weight, parameters, arb(".000004337"))

    width = 52_500
    step = width-32*SEGMENTS+1
    panels = 1+live_mean/step
    assert panels < 283 and (N+step-1)//step < 512
    print("live panels, step", float(panels), step)
    price(width, arb(0), 2*panels, (216_450, 165, 120))


def envelope_checks():
    """Hold the early record fixed even when its blank restrictions fail."""
    # One forced class mod 3. The upper square retains singles at 5 and 7.
    # Its value is one on joint blanks. The tests at 11 and 13 are adaptive.
    upper_sum = Counter()
    reference = Counter()
    joint = Counter()
    inconsistent = Counter()
    reused = Counter()
    for a, b in product(range(11), range(13)):
        first = int(a in (1, 2))
        second = int(b in (first, first+3, first+5))
        reference[first, second] += 1
    for x in range(1, 3*5*7*11*13*17, 3):
        miss5, miss7 = x % 5 != 0, x % 7 >= 2
        amplitude = 20+(5 if miss5 else -20)+(8 if miss7 else -20)
        assert (miss5 and miss7) <= Fraction(amplitude**2, 33**2)
        first = int(x % 11 in (1, 2))
        second = int(x % 13 in (first, first+3, first+5))
        key = first, second
        upper_sum[key] += amplitude**2
        joint[key] += amplitude**2*(x % 17 != 0)
        reused[key] += amplitude**2*(x % 11 != 1)
        if not (miss5 and miss7):
            inconsistent[key] += amplitude**2
    assert len(reference) == 4
    for key, count in reference.items():
        assert Fraction(upper_sum[key], 35*17*count*33**2) == Fraction(20, 33)
        assert 17*joint[key] == 16*upper_sum[key]
        assert inconsistent[key] > 0 and 11*reused[key] != 10*upper_sum[key]
    for signs in product((-1, 1), repeat=4):
        weighted = sum(sign*joint[key] for sign, key in zip(signs, reference))
        target = sum(sign*count for sign, count in zip(signs, reference.values()))
        assert weighted == 16*35*20*33*target
    print("envelope cases, adaptive leaves, signed comparisons", sum(reference.values())*35*17,
          len(reference), 2**len(reference))


def panel_checks():
    """Place windows by the ordinal of their first survivor, including ties."""
    rows, columns, window, width = 2, 6, 3, 8
    step = width-rows*window+1
    covered = winners = 0
    for mask in product((0, 1), repeat=rows*columns):
        live = [i for i, value in enumerate(mask) if value]
        panels = {}
        scores = {}
        for start in range(columns-window+1):
            members = [i for i in live if start <= i//rows < start+window]
            if not members:
                continue
            left = live.index(members[0])//step*step
            assert set(members) <= set(live[left:left+width])
            covered += 1
            for i in members:
                if i//rows == start+1:
                    scores[i] = (-len(members), i)
                    panels.setdefault(left, []).append(i)
        assert len(panels)*step <= step+len(live)
        retained = set()
        for block in panels.values():
            retained.update(sorted(block, key=scores.get)[:2])
        best = sorted(scores, key=scores.get)[:2]
        assert retained.issuperset(best)
        winners += len(best)
    print("live windows, local winner inclusions", covered, winners)


if __name__ == "__main__":
    with ctx.workprec(192):
        envelope_checks()
        panel_checks()
        selection()
