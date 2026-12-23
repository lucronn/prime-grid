"""Abstaining masked harmonic scores with adversarial error and three proofs."""

from itertools import product
from math import comb

from flint import arb, ctx, fmpz

from prime_norm_prefix import LOSS
from prime_norm_window_sampler import prime_density
from prime_norm_window_sampler_bulk import (
    LEVEL_BITS, PROB_BITS, START_BITS, WHEEL_BITS, energy_bound, round_weights, weights,
)
from prime_norm_window_sampler_cubic import supply
from prime_norm_window_sampler_log import DEBIT
from prime_norm_window_sampler_occupancy import BLOCKS, V_MAX, V_MIN, WIDTH
from prime_norm_window_sampler_order import certificate
from prime_norm_window_sampler_spacing import calendar
from prime_norm_window_sampler_stages import ball
from prime_norm_window_sampler_votes import FIRST_COST, TAPE

DEPTH = 15
PLANS = (
    # Score scale bits, denominator of error, admission cap, paired roots.
    (24, 32, 32, 10, 17),
    (24, 32, 27, 10, 17),
    (23, 32, 30, 10, 18),
    (22, 128, 40, 11, 18),
)


def inputs():
    assert WIDTH == (1 << DEPTH)-1 and BLOCKS == 300
    assert 2*(LEVEL_BITS+PROB_BITS) <= START_BITS
    # Four additional coefficients give one independent rounding word per
    # row in each four-row marginal, up to the same box correction.
    assert supply()+arb(3*(BLOCKS+4))*arb(2)**-START_BITS < ball(TAPE)
    bits = 12*START_BITS+2304+2*DEPTH*BLOCKS
    print('input bytes, calendar seconds, after optional TF32',
          (bits+7)//8, float(calendar(BLOCKS, 3)), float(calendar(BLOCKS, 3)-FIRST_COST))


def score_moment(bits):
    """Second moment at any slot, also conditional on a different prime slot."""
    two = arb(2)
    logz = LEVEL_BITS*two.log()
    wheel = 2**WHEEL_BITS
    high = arb('.041')
    norm = (1+1/(arb(wheel)-1))**2*(1+two**-WHEEL_BITS)*(1+two**-122)
    bias = two**(-50-bits)
    assert two**(-90-bits)*(2*(1+logz)**3).sqrt() < bias
    weighted = ((norm/logz).sqrt()+high.sqrt()*bias)**2
    weighted += high**2*(logz+251)/(4*two**(2*bits))
    if bits == 24:
        assert weighted.overlaps(energy_bound(LEVEL_BITS))
    return weighted/arb(V_MIN)


def admission_tail(rate, cap, a, b):
    """Quartic upper bound for the number of possible admissions."""
    assert 0 <= a < b < cap < BLOCKS

    def polynomial(n):
        return (n-a)*(n-a-1)*(n-b)*(n-b-1)

    # Extract binomial-basis coefficients by finite differences.
    values = [polynomial(n) for n in range(5)]
    mean = 0
    for j in range(5):
        mean += values[0]*comb(BLOCKS, j)*rate**j
        values = [y-x for x, y in zip(values, values[1:])]
    threshold = polynomial(cap+1)
    direct = arb(0)
    mass = (1-rate)**BLOCKS
    for n in range(BLOCKS+1):
        assert polynomial(n) >= threshold*(n > cap)
        direct += mass*polynomial(n)
        mass *= (BLOCKS-n)*rate/((n+1)*(1-rate))
    assert mean.overlaps(direct)
    return mean/threshold


def plan(bits, denominator, cap, a, b):
    error = arb(1)/denominator
    moment = score_moment(bits)
    rho = prime_density(arb(V_MAX))
    contrast = 2*(WIDTH+1)-2-DEPTH
    loss = moment*((WIDTH-1)/(arb('.5')-error)**2+contrast/(1-error)**2)
    win = WIDTH*rho*(1-loss)
    false = WIDTH*(moment-rho)/(1-2*error)**2
    possible = WIDTH*moment/(arb('.5')-error)**2
    assert 0 < win < win+false < possible < 1
    # The old fourth-degree minorant holds for every count pair, independent
    # of the probabilities used to find its interpolation points.
    _, divisor, coeff = certificate(4)
    basis = [(i, d-i) for d in range(5) for i in range(d+1)]
    gross = sum(c*comb(BLOCKS, i)*comb(BLOCKS-i, j)*win**i*false**j
                for c, (i, j) in zip(coeff, basis, strict=True))/divisor
    overflow = admission_tail(possible, cap, a, b)
    net = gross-overflow-ball(LOSS+DEBIT+TAPE)
    assert net > arb('.5')
    calls = BLOCKS+cap*(DEPTH+2)
    budget = calendar(BLOCKS, 3)-FIRST_COST
    print('bits, error denominator, cap, calls, whole seconds per bit',
          bits, denominator, cap, calls, budget//calls)
    print('moment, win, false, expected possible admissions, gross, tail, net',
          *map(float, (moment, win, false, BLOCKS*possible, gross, overflow, net)))


def signs(width, a, b):
    return [1 if (a*i+b) % width < width//2 else -1 for i in range(width)]


def decode(read, width):
    """Use one response per request. The interval endpoints are half-open."""
    if not read('root', 0, width):
        return None
    orientation = read('sign', 0, width)
    low, high = 0, width
    while high-low > 1:
        middle = (low+high)//2
        if read('contrast', low, high) == orientation:
            high = middle
        else:
            low = middle
    return low if read('gate', low, high) else None


def outcomes(scores, mask, unit, error):
    """Enumerate all outputs reachable by bounded perturbations of each reply."""
    width = len(scores)
    signed = [x*s for x, s in zip(scores, mask)]
    pending = [()]
    found = set()
    while pending:
        choices = pending.pop()
        history = []

        def read(mode, low, high):
            middle = (low+high)//2
            value = sum(signed[low:high])
            size = 2*unit
            if mode == 'root':
                value += unit//2
                size = unit
            if mode == 'contrast':
                value -= 2*sum(signed[middle:high])
            if mode == 'gate':
                value = scores[low]+unit+error
            # A span shorter than one band meets at most two adjacent bands.
            first, last = ((value+t)//size % 2 for t in (-error, error))
            if len(history) < len(choices):
                answer = choices[len(history)]
            else:
                answer = first
                if last != first:
                    pending.append((*history, last))
            history.append(answer)
            return answer

        found.add(decode(read, width))
    return found


def guaranteed(scores, mask, i, unit, error):
    """Independent sufficient inequalities on the path to a particular prime."""
    if abs(sum(s*t for j, (s, t) in enumerate(zip(scores, mask)) if j != i)) >= unit//2-error:
        return False
    length = len(scores)
    while length > 1:
        low = i//length*length
        half = length//2
        noise = sum(scores[j]*mask[j]*(1 if j < low+half else -1)
                    for j in range(low, low+length) if j != i)
        if abs(noise) >= unit-error:
            return False
        length = half
    return True


def miniature():
    unit, error = 64, 2
    masks = [signs(8, a, b) for a, b in product(range(8), repeat=2)]
    for i, j in product(range(8), repeat=2):
        assert sum(s[i]*s[j] for s in masks) == len(masks)*(i == j)
    exact = weights(30, 32)
    rows = []
    for start in range(2, 22):
        table = round_weights(exact, 6, 32, (start*11, 37), 12)
        labels = [1+30*(start+i*11) for i in range(7)]
        assert min(labels) > 32
        scores = [sum(v for d, v in table.items() if n % d == 0) for n in labels]
        primes = [i for i, n in enumerate(labels) if fmpz(n).is_prime()]
        assert all(scores[i] == unit for i in primes)
        rows.append((scores+[0], primes))
    # Isolated, tied, opposite-sign, wrapped, and near-boundary controls.
    for x in (0, 29, 30, 31, 32, 60, 62, 64, -64, 192, -257):
        rows.append(([0, 0, x, 0, 0, unit, 0, 0], [5]))
    forced = possible = ambiguous = rejected = 0
    for scores, primes in rows:
        energy = 0
        for mask in masks:
            root = sum(v*s for v, s in zip(scores, mask))
            energy += root**2
            options = outcomes(scores, mask, unit, error)
            ambiguous += len(options) > 1
            rejected += None in options
            for winner in options-{None}:
                assert abs(root) >= unit//2-error
                assert abs(scores[winner]) >= unit-2*error
                possible += 1
            for i in primes:
                if guaranteed(scores, mask, i, unit, error):
                    assert options == {i}
                    forced += 1
        assert energy == len(masks)*sum(v*v for v in scores)
    assert min(forced, possible, ambiguous, rejected) > 0
    print('rows, masks, forced wins, nominations, ambiguous, rejection possible',
          len(rows), len(masks), forced, possible, ambiguous, rejected)


if __name__ == '__main__':
    with ctx.workprec(180):
        inputs()
        miniature()
        for row in PLANS:
            plan(*row)
