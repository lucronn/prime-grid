"""Audit the square-complement grid and bound uniform selection within a cell."""
from fractions import Fraction
from itertools import combinations
from math import prod, sqrt
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_companion_powers import viewer_sieve
from grid_parallel_sqjointmarks import J
from grid_parallel_sqjointpick import (
    BITS, EXPONENT, LEAVES, POSITIONS, SCREEN, START_BITS, character,
)
from grid_parallel_sqtheta import product
from grid_strip_holdout import small_primes


def screening():
    """Stratified random draws among the 65,536 survivors in jointmarks."""
    rows = [(7612, 82, 5562, 60), (68205, 937, 49889, 682)]
    mean = variance = Fraction()
    seen = hits = 0
    for size, chosen, passed, actual in rows:
        seen += chosen
        hits += actual
        mean += Fraction(chosen*passed, size)
        variance += Fraction(chosen*(size-chosen)*passed*(size-passed),
                             size*size*(size-1))
    print("Selected, survived, stratified expectation, reference SD, deviation in SDs",
          seen, hits, float(mean), sqrt(variance), float(hits-mean)/sqrt(variance))


def exact_controls(primes, power, cutoff):
    """Exhaust full periods and verify the integer Gram matrix of the sieve."""
    moduli = {q: q**power for q in primes}
    period = prod(moduli.values())
    t = 1 + 54*np.arange(period, dtype=np.int64)
    values = 2*3**27 - t*t
    assert values.min() > 0
    local = {}
    denominator = {}
    numerator = {}
    hits = np.zeros(period, np.int64)
    for q in primes:
        strike = values % q == 0
        if power == 2:
            strike &= values % (q*q) != 0
        hits += strike
        modulus = moduli[q]
        count = 2 if power == 1 else 2*(q-1)
        assert strike.sum()*modulus == period*count
        numerator[q] = count
        denominator[q] = modulus-count
        local[q] = count-modulus*strike

    scale = prod(denominator.values())
    columns = []
    norms = []
    for k in range(len(primes)+1):
        for subset in combinations(primes, k):
            if prod(subset) > cutoff:
                continue
            divisor = prod(denominator[q] for q in subset)
            column = np.full(period, scale//divisor, dtype=np.int64)
            for q in subset:
                column *= local[q]
            columns.append(column)
            norms.append(scale//divisor * prod(numerator[q] for q in subset))
    basis = np.column_stack(columns)
    assert int(np.max(np.abs(basis)))**2 * period < 2**63
    assert np.array_equal(basis.T @ basis, np.diag(norms)*scale*period)
    weights = basis.sum(axis=1)
    assert np.all(weights[hits == 0] == sum(norms))
    assert int((hits == 0).sum())*sum(norms) <= scale*period
    print("Power, period, cutoff, basis size, zero and one strikes",
          power, period, cutoff, len(columns), np.bincount(hits)[:2].tolist())


def grid_constants():
    """Check the original viewer's prime list and an exact rational product."""
    pixels = viewer_sieve(SCREEN,
        'process.stdout.write(primeProgression(3999999,2000000,2).reverse());')
    grid = [2]+(2*np.flatnonzero(np.frombuffer(pixels, dtype=np.uint8))+1).tolist()
    assert grid == list(small_primes(SCREEN))
    split = [q for q in grid if character(q) == 1]
    top = product([fmpz(q) for q in split])
    bottom = product([fmpz(q-1) for q in split])
    assert top**2*1000 < bottom**2*8094
    wheel = fmpz.primorial_ui(SCREEN)
    assert len(grid) == 283_146 and len(split) == 141_525
    assert wheel.bit_length() == 5_766_919
    print("Prime pixels, split, small product, wheel bits",
          len(grid), len(split), float((arb(top)/bottom)**2), wheel.bit_length())

    partial = Fraction()
    for k in range(1, 49):
        partial += Fraction(character(k), k)
        assert partial > Fraction(83, 100)
    assert [k for k in range(18, 42) if character(k)] == [19, 23, 25, 29, 31, 35, 37, 41]
    assert all(character(k) == 1 for k in (19, 23, 25, 29))
    assert all(character(k) == -1 for k in (31, 35, 37, 41))
    # One million extra bits, 216,697 construction primes, s < 10^555
    # and even one exceptional strike fit inside the omission allowance.
    extra = arb(1_000_000)/21 + (555*arb(10).log())/arb(SCREEN).log() + 1
    omission = 2*extra/(SCREEN-2) + 2*arb(LEAVES)/(arb(2)**511-2)
    assert omission < arb(1)/40
    cost = arb.pi()**2/3 * arb("8.094") * (arb(1)/40 + arb(4)/SCREEN).exp()
    assert cost < 33*arb("0.83")
    print("Upper coefficient of 1/log R", float(cost/arb("0.83")))
    return wheel.bit_length()


def practical(wheel_bits):
    log2, log3, log10 = (arb(k).log() for k in (2, 3, 10))
    log_t = log2+EXPONENT*log3
    assert (BITS-1)*log2 < log_t < BITS*log2
    assert log_t < 100_001_109*log10
    assert log_t+(arb(3)/4).log() > 100_000_000*log10
    # Progression step M*F, start in the middle half-radius interval.
    step_bits = 1_000_000 + 512*LEAVES
    assert (BITS-1)//2 - 1 - step_bits > START_BITS
    assert step_bits + POSITIONS.bit_length() + 2 < (BITS-1)//2
    log_h = (START_BITS-wheel_bits-1)*log2 - 1110*log10 - 1
    log_r = 15_000_000
    assert log_h > 33_500_000 and arb(11)/5*log_r-log_h < -500_000
    assert log_r < 99_999_999*log10 and SCREEN > 4**10
    # Sum the endpoint loss across s and across its possible roots.
    tail = 2*(2+arb(SCREEN).log())/SCREEN
    main = arb(33)/log_r
    error = arb(-500_000).exp()
    per_draw = (main+error)*(1+tail)*(1+arb(-33_500_000).exp())
    cap = arb(2201)/10**9
    assert per_draw < cap
    assert 227_169*cap < arb(1)/2 and 227_170*cap > arb(1)/2
    print("Minimum log H, per-position and 14-position upper bounds",
          float(log_h), float(per_draw), float(14*per_draw))


def giant(wheel_bits):
    exponent = arb(3)**J
    log_r = exponent/20
    assert exponent*arb(3).log()/2-(1_000_000+wheel_bits)*arb(2).log() > arb("0.54")*exponent
    mu = 2*arb(1).exp()*(1+log_r).log()
    main = 33*(1+mu)/log_r
    # R^6 + R^9 < 2 R^9, H > exp(0.54 E).
    assert arb("0.09")*exponent > 100_000_000*arb(10).log()
    assert main + 2*arb(10)**(-100_000_000) < arb(10)**(-96_057_185)
    print("Log10 main bound for a uniform mark", float(main.log()/arb(10).log()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the audit")
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    screening()
    exact_controls((5, 19, 23), 1, 100)
    exact_controls((5, 19), 2, 40)
    exact_controls((5, 19), 2, 95)
    bits = grid_constants()
    practical(bits)
    giant(bits)
    print("Python CPU seconds", process_time()-start)
