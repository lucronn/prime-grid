"""Independent starts and independent short lines with a common proof budget."""

from fractions import Fraction as F
from itertools import permutations, product
from math import prod

from flint import arb, ctx

from prime_norm_prefix import LOSS
from prime_norm_window_sampler import PRIMARY, REPLAY, SQUARE, prime_density
from prime_norm_window_sampler_bulk import LEVEL_BITS, START_BITS
from prime_norm_window_sampler_log import DEBIT, first_feasible, wheel_density
from prime_norm_window_sampler_smooth import effective

MAXIMUM = 2**26
STREAM_RATE = 1_000_000_000


def stop_law(blocks, attempts, mark, prime):
    """First attempts nonempty blocks, stopping at a success or the block cap."""
    miss = 1-prime/mark
    full = miss**attempts
    success = 1-full
    probability = (1-mark)**blocks
    for j in range(attempts):
        success -= probability*(miss**j-full)
        probability *= (blocks-j)*mark/((j+1)*(1-mark))
    return success


def floor(level, attempts, width, blocks, density):
    assert blocks*width <= MAXIMUM
    if 4*level < LEVEL_BITS:
        return arb(0)
    two = arb(2)
    mass = effective(level)*two.log()
    mark = (1+two**-122)/(arb('.04049846092781')*mass)
    extra = (width-1)*(1+two**-20)*mark
    assert extra < 1 and width*mark < 1
    prime = width*prime_density(density)*(1-extra/2)
    assert 0 < prime < width*mark
    debit = LOSS+DEBIT
    chance = stop_law(blocks, attempts, width*mark, prime)
    return chance-arb(debit.numerator)/debit.denominator-two**-102


def calendar(attempts, width, blocks):
    slots = width*blocks
    seed = START_BITS if width == 1 else 2*START_BITS+128
    packed = (blocks*seed+7)//8
    # Charge the full cap even if the sampler succeeds on its first test.
    time = 290*86400-10800-max(120, F(packed, STREAM_RATE))-F(slots, 1000)
    time -= (attempts*PRIMARY+REPLAY)*SQUARE
    assert time > 0
    print('slots, input bytes, seconds left, seconds per slot',
          slots, packed, float(time), float(time/slots))


def physical():
    density = wheel_density()
    for attempts, width in ((4, 1), (3, 1), (2, 1), (4, 8192), (4, 65536)):
        blocks = MAXIMUM//width
        threshold = first_feasible(LEVEL_BITS,
                                   lambda l: floor(l, attempts, width, blocks, density))
        lower, upper = (floor(l, attempts, width, blocks, density)
                        for l in (threshold-1, threshold))
        print('attempts, width, minimum level, neighboring net floors',
              attempts, width, threshold, float(lower), float(upper))
        calendar(attempts, width, blocks)
        if attempts == 4:
            print('net at 30613116', float(floor(30_613_116, attempts, width, blocks, density)))
    for level, width, blocks in ((30_000_000, 8192, 3072), (30_613_116, 8192, 1536),
                                 (32_000_000, 65536, 160), (LEVEL_BITS, 65536, 104)):
        minimum = first_feasible(MAXIMUM//width, lambda b: floor(level, 4, width, b, density))
        net = floor(level, 4, width, blocks, density)
        assert net > arb('.5') and blocks >= minimum
        print('level, width, minimum blocks, proposed blocks, net',
              level, width, minimum, blocks, float(net))
        calendar(4, width, blocks)


def direct(blocks, attempts, mark, prime):
    """Enumerate every ordered sequence of empty, composite and prime outcomes."""
    probabilities = (1-mark, mark-prime, prime)
    total = F(0)
    for sequence in product(range(3), repeat=blocks):
        used = 0
        for status in sequence:
            if status == 2:
                total += prod(probabilities[i] for i in sequence)
                break
            used += status
            if used == attempts:
                break
    return total


def miniature():
    checks = sequences = 0
    for blocks in (3, 5, 7):
        for attempts in range(1, 5):
            for mark, prime in ((F(1, 2), F(1, 3)), (F(3, 4), F(2, 7))):
                exact = direct(blocks, attempts, mark, prime)
                assert exact == stop_law(blocks, attempts, mark, prime)
                assert exact >= stop_law(blocks, attempts, mark+F(1, 8), prime)
                assert exact >= stop_law(blocks, attempts, mark, prime/2)
                checks += 1
                sequences += 3**blocks
    print('exact stopping laws, ordered sequences', checks, sequences)

    # A fixed population with distinct marks at positions zero and five.
    # The labels in a block share an origin and slope, including zero slopes.
    panel = []
    width = 3
    for x, y in product(range(8), repeat=2):
        panel.append([2 if x+i*y == 0 else int(x+i*y == 5) for i in range(width)])
    nonempty = sum(bool(sum(row)) for row in panel)
    selected = F(0)
    priorities = 0
    for row in panel:
        marks = [i for i in range(width) if row[i]]
        if not marks:
            continue
        wins = 0
        for order in permutations(range(width)):
            winner = next(i for i in order if row[i])
            wins += int(row[winner] == 2)
            priorities += 1
        assert F(wins, 6) == F(row.count(2), len(marks))
        selected += F(wins, 6)
    mark = F(nonempty, len(panel))
    prime = selected/len(panel)
    majorant = sum(F(sum(bool(row[i]) for row in panel), len(panel)) for i in range(width))
    lower = F(0)
    for i in range(width):
        targets = [row for row in panel if row[i] == 2]
        extra = sum(sum(bool(t) for t in row)-1 for row in targets)
        lower += F(len(targets), len(panel))*(1-F(extra, 2*len(targets)))
    assert 0 < lower <= prime <= mark < majorant < 1
    assert direct(5, 3, mark, prime) >= stop_law(5, 3, majorant, lower)
    # Multiple prime positions on one line still supply only one choice.
    assert selected < sum(row.count(2) for row in panel)
    print('correlated lines, priority orders, prime, mark, lower, upper',
          len(panel), priorities, prime, mark, lower, majorant)


if __name__ == '__main__':
    with ctx.workprec(180):
        physical()
    miniature()
