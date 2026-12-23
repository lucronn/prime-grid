"""Bound and test a Gaussian parity query over a random arithmetic progression."""
from collections import Counter
from random import Random

from flint import arb, ctx, fmpz

from grid_circle_cube import (PHI, POWER, Q, RESIDUE, add_extras, independent_marks,
                              locate, rates, rows, verify_finalist)
from grid_circle_windows import independent_sieve

DEPTH = 23
LENGTH = 1 << DEPTH
ATTEMPTS = 7
SCALE = 11


def bounds():
    lower, upper, extra = rates()
    a, b, f = map(arb, ("2.09003687e-8", "2.0900488e-8", "4.755e-10"))
    assert (Q, PHI, RESIDUE, POWER) == (9240, 1920, 17, 332_192_797)
    assert lower > a and upper < b and extra < f
    # D=H/(L*2^11). A+iB spans at most H*(1+2^-11) consecutive indices.
    log_x = POWER*arb(2).log()
    log_d = (POWER-6-DEPTH-SCALE)*arb(2).log()
    assert log_d > 0 and POWER > DEPTH
    assert arb(Q)/(PHI*log_x) < b
    average = (arb(1)/12).exp()
    pair = 2*(1+arb(2)**-SCALE)*average*log_x/log_d
    assert pair < arb("2.2")
    good = LENGTH*a-arb("2.2")*(LENGTH*b)**2-LENGTH*f
    bad = LENGTH*f
    first = good/(good+bad)*(1-(1-good-bad)**ATTEMPTS)
    assert 0 < good < good+bad < 1 and first > arb("0.52926258")
    print("Pair coefficient before rounding", pair)
    print("Good lower, bad upper, first of seven lower", good, bad, first)
    print("Maximum parity queries", ATTEMPTS+DEPTH)


def check_trace(markers, result, start, stride, answers):
    """Check every query by summing directly over the corresponding subinterval."""
    assert answers[0] == int(markers.sum()) % 2
    if answers[0] == 0:
        assert result is None and len(answers) == 1
        return
    low, high = 0, len(markers)
    for answer in answers[1:]:
        mid = (low+high)//2
        assert answer == int(markers[mid:high].sum()) % 2
        if answer:
            low = mid
        else:
            high = mid
    assert high == low+1 and markers[low] and result == start+low*stride


def controls(power, depth, scale, trials, seed, viewer=False):
    """Scaled arithmetic progressions. Fixed seeds are for these checks only."""
    rng = Random(seed)
    x = 1 << power
    width, length = x//64, 1 << depth
    stride_limit = width//(length << scale)
    assert stride_limit > 1 and trials % ATTEMPTS == 0
    cap = x+width-1+(length-1)*stride_limit
    table = rows(cap)
    if viewer:
        marks, prime = independent_marks(cap, True)
        marks, prime = marks[x:], prime[x:]
    else:
        prime = independent_sieve(x, cap-x+1)
        marks = add_extras(prime, x)
    totals = Counter()
    winners = []
    for trial in range(trials):
        if trial % ATTEMPTS == 0:
            winners.append(None)
        start = x+rng.randrange(width)
        stride = rng.randint(1, stride_limit)
        steps = [stride << j for j in range(depth)]
        result, answers = locate(start, steps, table, cap)
        offset = start-x
        markers = marks[offset:offset+length*stride:stride]
        assert len(markers) == length
        check_trace(markers, result, start, stride, answers)
        totals["queries"] += len(answers)
        if result is None:
            totals["even"] += 1
            continue
        n = Q*result+RESIDUE
        actual = bool(prime[result-x])
        assert actual == bool(fmpz(n).is_prime()) == (verify_finalist(n) == (1, 1, 1))
        totals["prime" if actual else "extra"] += 1
        if winners[-1] is None:
            winners[-1] = (n, actual)
    assert totals["queries"] == trials+depth*(trials-totals["even"])
    print("Power, length, max stride, trials, totals", power, length, stride_limit,
          trials, totals)
    print("First-of-seven groups, primes, empty, examples", len(winners),
          sum(outcome[1] for outcome in winners if outcome), winners.count(None), winners[:3])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 160
    ctx.threads = 1
    bounds()
    controls(15, 5, 1, 140, 2310, viewer=True)
    controls(22, 3, SCALE, 21, 9699690)
