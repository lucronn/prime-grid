"""Supply, calendar and selector costs with fresh intercepts between cubic walks."""

from itertools import product
from math import comb
from os import urandom
from time import perf_counter

from flint import arb, ctx

from prime_norm_prefix import H, LOSS
from prime_norm_window_sampler_bulk import START_BITS
from prime_norm_window_sampler_laddercost import (
    calendar, check_credit, constants, credit, envelope, transfer, workload,
)
from prime_norm_window_sampler_log import DEBIT
from prime_norm_window_sampler_occupancy import V_MAX
from prime_norm_window_sampler_stages import ball
from prime_norm_window_sampler_thin import errors, search, shifts

ROWS = 768
WIDTH = 16_384
SLOTS = ROWS*WIDTH
LEVEL = 70_000_000
WORD = START_BITS//8


def occupancy(groups, modulus, upper):
    """Dominate each row's count clipped at three, then pay separately for larger rows."""
    eps = arb(2)**-176
    tails = [comb(WIDTH, k)*(upper**k+eps) for k in range(1, 5)]
    assert 1 > tails[0] > tails[1] > tails[2] > tails[3] > 0
    law = [1-tails[0], tails[0]-tails[1], tails[1]-tails[2], tails[2]]
    below = [arb(1)]+[arb(0)]*(modulus-1)
    for _ in range(ROWS//groups):
        below = [sum(law[j]*below[i-j] for j in range(min(i, 3)+1))
                 for i in range(modulus)]
    overflow = groups*(1-sum(below))+ROWS*tails[3]
    calls = groups-1+2*(1+(SLOTS//groups-1).bit_length())
    print('selector groups, modulus, cap, overflow', groups, modulus, calls, float(overflow))
    return overflow


def tape(groups, full, transition_bits):
    assert ROWS % groups == 0 and START_BITS % 8 == 0
    starts = 4*groups if full else groups+3
    normal = (ROWS-groups)*(transition_bits//8)
    three = (transition_bits-192-36+7)//8
    boundary = 0 if full else (groups-1)*three
    return starts, starts*WORD+normal+boundary


def plans():
    constants()
    assert 3+110_730_949+2**21+START_BITS+60 < H-30
    fixed_prime = 1/(arb(V_MAX)*H*arb(2).log())-arb(2)**-180
    assert fixed_prime > arb(2)**-24
    table = errors()
    lam, bad, step = shifts()
    upper = envelope(LEVEL, table)[0]
    rates = transfer(WIDTH, LEVEL, table)
    gross = sum(credit(rates, rates, ROWS, 0))
    check_credit(rates, rates, ROWS, 0, gross)
    print('single-slot prime lower, gross discovery', float(fixed_prime), float(gross))
    selector = {g: occupancy(g, 16 if g == 2 else 8, upper) for g in (2, 3, 4, 8, 24)}
    for x in (250, 675):
        mean, fourth, _, wrap, visits, increments, bands = workload(
            LEVEL, WIDTH, ROWS, table, x, lam)
        print('price, bands, mean, fourth root, wrap, visits, increments', x, bands,
              *map(float, (ROWS*mean, fourth, wrap, ROWS*visits, ROWS*increments)))
        for g, full in ((2, False), (4, False), (8, False), (24, False), (4, True), (8, True)):
            starts, size = tape(g, full, step)
            seconds = (size+999_999)//1_000_000
            room = calendar(2, SLOTS, ROWS)+120-seconds
            assert room > ROWS*mean
            overrun = (fourth/(room-ROWS*mean))**4
            cuts = ROWS-g if full else ROWS-1
            net = gross-wrap-overrun-ball(LOSS+DEBIT)-cuts*bad

            def modular(j):
                modulus = 16 if j == 2 else 8
                return net-selector[j]-cuts*3*modulus*lam/4

            cached = net-cuts*lam/2
            fixed, local = modular(3), modular(g)
            assert cached > fixed > arb('.5') and cached > local > arb('.5')
            print('groups, full, words, bytes, seconds, remaining, overruns, cached, fixed, local',
                  g, full, starts, size, seconds, *map(float, (room, overrun, cached, fixed, local)))


def checks():
    total = 0
    for g, w in ((2, 5), (3, 4), (4, 3), (8, 1), (24, 1)):
        # Enumerate up to two marks across groups, including empty groups.
        for i in range(g*w+1):
            for j in range(i+1, g*w+2):
                marks = [k for k in (i, j) if k < g*w]
                groups = [[int(row*w+col in marks) for col in range(w)] for row in range(g)]
                sites, calls = search(groups, 2, 8)
                assert [row*w+col for row, col in sites] == marks
                assert calls <= g-1+2*(1+(w-1).bit_length())
                total += 1
    print('selector controls', total)
    # Check that a fresh intercept kills all characters with a nonzero first bit.
    cases = 0
    for k in product((0, 1), repeat=4):
        for shift in product((0, 1), repeat=3):
            y = sum((-1)**sum(a*b for a, b in zip(k, (u,)+shift)) for u in (0, 1))
            assert (y == 0) == bool(k[0])
            cases += 1
    print('boundary multiplier checks', cases)
    # Measure just input delivery on small, discarded buffers.
    start = perf_counter()
    for _ in range(16):
        assert len(urandom(262_144)) == 262_144
    print('4 MiB local input seconds', perf_counter()-start)


if __name__ == '__main__':
    with ctx.workprec(192):
        checks()
        plans()
