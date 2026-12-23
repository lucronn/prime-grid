"""Combine first-strike histories, early equalities and arbitrary-order shared tests."""
from collections import defaultdict
from itertools import product

from flint import arb, ctx, fmpz

from grid_affine_depth import mertens
from grid_order_new_theta36_chaincost import smooth_tail
from grid_order_new_theta36_rowcache import NOMINATIONS, charge, exceptional_draws
from grid_order_new_theta36_rowmask import (
    DOMAIN, ROWS, START_BITS, TWO, WIDTH, check_constants,
    rectangle_cost, verify_theta, wheel,
)
from grid_order_new_theta36_rowuniform import FULL_GUESSES, MAX_GUESSES, RAW, bounds


DEPTH = 10_000_000
LARGE = 10_200_000
RESERVE = 32_000_000
MARGIN = 350_000
LOWER_MARGIN = 1_500_000
# Depth of the prime screen, independent starts, extra physical rows, bits at either
# end, full disclosure limit, first nomination count reaching 1/2 in the upper bound.
CASES = (
    (33, 1, 0, 0, 11_200_000, 326_314),
    (36, 1, 0, 0, 11_200_000, 167_165),
    (50, 4, 0, 0, 3_200_000, 380_104),
    (50, 8, 0, 24_000_000, 3_200_000, 356_595),
    (50, 16, 0, 0, 3_200_000, 547_861),
    (50, 32, 8, 0, 8_000_000, 337_828),
    (50, 64, 8, 24_000_000, 8_000_000, 321_392),
    (50, 256, 8, 24_000_000, 8_000_000, 411_294),
)


def bernstein(bits, margin):
    return (-arb(margin)**2/(2*bits*(arb(110_622_000) + arb(margin)/3))).exp()


def margins():
    assert START_BITS < 2*110_622_000 and 2*LOWER_MARGIN+50 < RESERVE
    lower_error = bernstein(50, LOWER_MARGIN)
    assert TWO**50 * lower_error/(1-lower_error) < TWO**-230
    assert (1+TWO**-80)/(1-TWO**-79) < 1+TWO**-70
    # Negative bracket and contracted interval use the same error as the upper bound.
    assert TWO**(3*(START_BITS-128)-17*2**27) < TWO**-1000
    assert RAW*9 < 2**31 and 31+2+8 < 4096-4000
    # Once S_B <= 0.7 B, all later miss probabilities have a controlled product.
    assert -arb("0.3").log() < arb("2.5")*arb("0.7")*TWO.log()
    assert 2**21 < min(case[4] for case in CASES)
    assert arb("2.5")*110_622_000/21 < 14_000_000
    assert RESERVE-14_000_000 > LARGE+3
    smooth = RAW*smooth_tail(LARGE, START_BITS-LARGE, "4.1")
    assert smooth < TWO**-47
    roots = TWO**(DEPTH+1-RESERVE)
    divisible = TWO**(DEPTH+62+1-LARGE)
    assert TWO**80*(roots + divisible) < TWO**-1900
    assert smooth + TWO**-1900 + TWO**-4000 + TWO**-39 < TWO**-38
    print("All-position smooth exception", smooth.str(14))


def price(bits):
    """Numerator of the conditional single-target estimate in units of room."""
    return 2*(1+TWO**-70)*mertens(bits)[1]/(TWO.log()*(1-bernstein(bits, MARGIN)))


def report(per_guess, offset, necessary):
    assert offset+(necessary-1)*per_guess < arb(1)/2
    assert offset+necessary*per_guess > arb(1)/2
    values = [100*(offset+count*per_guess) for count in (MAX_GUESSES, FULL_GUESSES, NOMINATIONS)]
    assert values[-1] < 50
    print("Percent bounds at short, full and cached limits, necessary guesses",
          *(v.str(13) for v in values), necessary)


def adaptive():
    """The single-start selector can choose which cells get the deeper screen."""
    limit = 3_200_000
    low, high = arb(limit).log(), 50*TWO.log()
    slack = ((1+arb("0.2")/high**2)/(1-arb("0.2")/low**2)).log()
    reciprocal = (high-low+high*slack)/TWO.log()
    pilot = arb("1.0005")*limit/TWO.log()
    probes = 1_000_000
    assert probes < arb("0.7")*limit
    cost = pilot+probes*(50+2*reciprocal)
    room = START_BITS-4096-130-2*MARGIN-cost
    assert room > RESERVE and reciprocal < arb("28.444")
    print("Adaptive probes, reciprocal sum upper, F upper, room",
          probes, reciprocal.str(10), cost.str(14), room.str(14))
    report(price(50)/room, TWO**-38, 306_080)


def entry(bits, starts, additional, edges, limit, necessary):
    assert ROWS % starts == 0 and bits >= 28 and bits <= 50 and starts <= 256
    rows = ROWS//starts
    copies = 1+additional
    cost, deviation = rectangle_cost(bits, [(rows, WIDTH)]*copies, limit)
    density = 1/wheel(arb(limit).log())[0]
    mean = rows*WIDTH*density
    sigma = (mean*(1+arb(rows-1)/DOMAIN) + 18*(rows*density)**2 + TWO**-650).sqrt()
    gap = arb("0.7")*limit - copies*mean
    assert gap > 0
    crowded = starts*(copies*sigma/gap)**2

    length = START_BITS - 2*edges - 4096
    room = length - 130 - cost - 2*MARGIN
    assert room > RESERVE
    tail = starts*(deviation/(room-RESERVE))**2
    deviation_ratio = arb(starts).sqrt()*deviation/room
    per_guess = price(bits)/room*(1+deviation_ratio)
    offset = crowded + tail + deviation_ratio**2 + TWO**-38
    print("Depth, starts, additional, edges, F*, sigma, room, exceptional and quadratic terms",
          bits, starts, additional, edges, cost.str(13), deviation.str(12), room.str(14), offset.str(12))
    report(per_guess, offset, necessary)
    if bits != 36:
        assert offset+MAX_GUESSES*per_guess < arb(1)/2


def control():
    """Exhaust a finite two-start controller, keeping repeated rows in the screen."""
    q, width, count = 17, 5, 420
    screens = (2, 3, 5, 7)
    offsets = [t*11+i for t in (0, 1, 1, 3) for i in range(width)]
    histories = defaultdict(list)
    for z in range(count):
        labels = [1+q*(count+z+h) for h in offsets]
        strikes = tuple(next((p for p in screens if n % p == 0), 0) for n in labels)
        histories[z%6, strikes].append((z, labels))
    # Use a controller that picks from either start after seeing both histories.
    trials = accepted = queries = repeated = 0
    for first, second in product(histories.values(), repeat=2):
        groups = (first, second)
        ranks = []
        for j, group in enumerate(groups):
            mask = [all(n%p for p in screens) for n in group[0][1]]
            for i, survives in enumerate(mask):
                if survives:
                    ranks.append((sum(mask), j, i))
        trials += len(first)*len(second)
        if not ranks:
            continue
        _, j, i = max(ranks)
        successes = sum(int(fmpz(values[i]).is_prime()) for _, values in groups[j])
        direct = 0
        for pair in product(*groups):
            n = pair[j][1][i]
            other = pair[1-j][1][i]
            direct += int(fmpz(n).is_prime())
            if any(other % p == 0 for p in screens):
                continue
            assert all(n % p for p in screens)
            # A product query with a repeated factor needs the residual polynomial.
            numerator = n*other*(other-n+2*q)
            assert (numerator % (n*n*other) == 0) == ((other+2*q) % n == 0)
            queries += 1
            repeated += int(numerator % (n*n*other) == 0)
        assert direct == successes*len(groups[1-j])
        accepted += direct
    assert trials == count**2 and (accepted, queries, repeated) == (91_744, 37_564, 179)
    print("Uniform start pairs, histories per start, prime hits, eligible queries, repeated-factor zeros",
          trials, len(histories), accepted, queries, repeated)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 1100
    check_constants()
    ctx.prec = 192
    bounds()
    exceptional_draws()
    charge()
    verify_theta(case[4] for case in CASES)
    margins()
    adaptive()
    for case in CASES:
        entry(*case)
    control()
