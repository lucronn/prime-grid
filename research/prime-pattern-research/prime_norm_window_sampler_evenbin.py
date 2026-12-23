"""Binary parity on synthetic incidence bins and its conditional error budget."""

from bisect import bisect_left
from itertools import groupby, product

from flint import arb, ctx

from prime_norm_window_sampler_bulk import START_BITS
from prime_norm_window_sampler_cubicgate import PLANS, minorant, selection_bound
from prime_norm_window_sampler_mix import LIMIT, MESH, SCALE, bounds
from prime_norm_window_sampler_occupancy import V_MIN, interval
from prime_norm_window_sampler_project import LEVEL, SLOTS

EARLY = 26
DEPTH = 5
PLANS_BIN = ((64, 28), (128, 27), (160, 26), (4096, 26))


def prior():
    plan, = [row for row in PLANS if row[1] == SLOTS]
    proofs, n, intercept, slope = plan
    assert minorant(proofs, intercept, slope) > 0
    base, mixed, lo, _ = selection_bound(*plan)
    two = arb(2)
    table = bounds()
    j = LIMIT*MESH//LEVEL
    error = arb(int(table[j-MESH]))/SCALE
    a = LEVEL*two.log()
    rate = (1+error)*(-arb.const_euler()).exp()/(arb(V_MIN)*a*(1-1/(2*a*a)))
    rate += two**(LIMIT+90-START_BITS)
    exact = base+mixed*n*(rate-lo+two**-180)
    assert exact > arb('.50886302') and mixed < 0
    return exact, mixed*n


def square_tail():
    two = arb(2)
    a = EARLY*two.log()
    # Upper endpoint in partial summation uses pi(x) >= x/log(x).
    return arb('1.51012')/(two**EARLY*a)+two**(LEVEL//2-START_BITS)


def continuation(ratio, error, groups):
    """Reciprocal mass after the obligatory first pair, retaining only group size."""
    mass = ratio.log()+error
    if groups == 1:
        return mass**2/2
    values = {k: arb(1) for k in range(groups+1, 2*groups+1)}
    for done in range(groups-1, 0, -1):
        next_values = {}
        for k in range(done+1, 2*done+1):
            pair = ((k*ratio**2).log()+error)/2
            next_values[k] = mass*(values[k+1]+pair*values[k+2])
        values = next_values
    return mass**2*values[2]/2


def thresholds(ratio, length):
    """Certify the exponent and leading 96 bits of each internal cutoff."""
    assert length < 2**16 and LEVEL+95 < START_BITS
    x = arb(EARLY)
    short = 0
    for _ in range(1, length):
        x *= ratio
        exponent = int(x.floor().unique_fmpz())
        word = int((arb(2)**(95+x-exponent)).floor().unique_fmpz())
        assert 2**95 <= word < 2**96 and EARLY <= exponent < LEVEL
        if exponent < 95:
            assert word >> (95-exponent) == int((arb(2)**x).floor().unique_fmpz())
            short += 1
    print('internal thresholds and short exact cutoffs', length-1, short)


def prices(size, bits, exact, charge):
    two = arb(2)
    ratio = 1+arb(1)/size
    growth = 1+ratio+ratio**2
    # A prefix of four groups is enough to price the fifth.
    assert (ratio-1)*ratio**2*(1+ratio)*growth**(DEPTH-2) < 1
    assert growth < arb('3.1')
    # Prefix log product plus twice the log denominator is below 6h.
    assert (arb('3.1')+4/(1+ratio)) < 6
    assert two**(6*LEVEL-START_BITS)*(2+4*LEVEL*two.log()) < two**-180
    length = int(((arb(LEVEL)/EARLY).log()/ratio.log()).ceil().unique_fmpz())
    thresholds(ratio, length)
    totals = [arb(0) for _ in range(DEPTH+1)]
    u = arb(EARLY)
    # Replace all decreasing factors within a short block by their left
    # envelopes and use the smallest guaranteed depth over the entire block.
    block = max(1, size//128)
    for start in range(0, length, block):
        count = min(block, length-start)
        end = u*ratio**count
        groups = 1
        budget = (1+ratio)*end
        while groups < DEPTH and budget < LEVEL:
            groups += 1
            budget *= growth
        a = u*two.log()
        error = 1/(a*a-arb('.5'))
        smooth = (3-2*two.log())*a-two.log()-(a+1)*error
        assert smooth > 0
        survival = (1+two**-180)/(arb(V_MIN)*smooth)
        if survival > 1+two**-180:
            survival = 1+two**-180
        totals[groups] += count*survival*continuation(ratio, error, groups)
        u = end
    assert u/ratio < LEVEL < u
    error = sum(totals)+square_tail()+two**-77
    projected = error+two**-bits*interval(EARLY)[1]
    net = exact+charge*error
    folded = exact+charge*projected
    assert folded > arb('.5') and net > folded
    print('spacing denominator, bins, bits, packed random bytes',
          size, length, bits, (length+bits-1+7)//8)
    print('costs by group depth', *map(float, totals[1:]))
    print('binary error, projected error, additional mean, raw and projected floors',
          *map(float, (error, projected, SLOTS*projected, net, folded)))


def parity(words, edges, limit):
    """Each synthetic input log contributes to all subset sums, with multiplicity."""
    sums = [0]
    for word in words:
        sums.extend([x+word for x in sums if x+word <= limit])
    odd = set()
    for value in sums[1:]:
        odd.symmetric_difference_update((bisect_left(edges, value),))
    return odd


def toy():
    # Positive input symbols with synthetic log coordinates. They are not labels.
    unit = 10**7
    edges = [(unit*65**j)//64**j for j in range(1, 300)]
    alphabet = sorted((unit+1000)*k+2**j
                      for j, k in enumerate((1, 1, 2, 4, 8, 16, 32, 3, 3, 7, 7)))
    checks = passes = singles = pairs = longest = 0
    for level in (2, 5, 13, 29, 61):
        cutoff = level*unit
        possible = [x for x in alphabet if x <= cutoff]
        for keep in product((False, True), repeat=len(possible)):
            active = [x for x, live in zip(possible, keep) if live]
            if not active:
                continue
            checks += 1
            if parity(active, edges, cutoff):
                continue
            passes += 1
            groups = []
            for index, positions in groupby(active, key=lambda x: bisect_left(edges, x)):
                row = list(positions)
                if len(row) % 2:
                    groups.append((index, [row.pop(0)]))
                groups.extend((index, row[j:j+2]) for j in range(0, len(row), 2))
            assert len(groups[0][1]) == 2
            old = []
            last = -1
            for index, part in groups[:DEPTH]:
                if old and sum(old) >= cutoff:
                    break
                if old:
                    assert 64*part[0] <= 65*sum(old)
                if len(part) == 1:
                    assert index > last
                    forced = parity(old, edges, cutoff)
                    assert min(i for i in forced if i > last) == index
                    singles += 1
                else:
                    assert 64*part[1] <= 65*part[0]
                    pairs += 1
                old.extend(part)
                last = index
            if len(groups) < DEPTH:
                assert sum(old) > cutoff
            longest = max(longest, len(groups))
    assert longest >= DEPTH and singles and pairs
    # A bin (4096,4160] contains both a later atom and a mixed incidence.
    assert parity([27, 4100], [4096, 4160], 4160) == {0}
    print('synthetic words, all-even, forced singles, free pairs, longest',
          checks, passes, singles, pairs, longest)


def projection_check():
    cases = 0
    for width, bits in ((5, 3), (7, 2)):
        for vector in range(1, 2**width):
            histogram = [0]*2**bits
            for tape in range(2**(width+bits-1)):
                response = sum((((tape >> j) & vector).bit_count() % 2) << j
                               for j in range(bits))
                histogram[response] += 1
            assert set(histogram) == {2**(width-1)}
            cases += 1
    print('nonzero vectors with uniform projected responses', cases)


if __name__ == '__main__':
    toy()
    projection_check()
    with ctx.workprec(192):
        inputs = prior()
        print('square debit and initial exact bound', float(square_tail()), float(inputs[0]))
        for plan in PLANS_BIN:
            prices(*plan, *inputs)
