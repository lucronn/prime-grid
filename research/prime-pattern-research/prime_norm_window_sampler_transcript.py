"""First-strike information on all 300 cubic lines, with exact small CRT controls."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, lcm, prod

from flint import arb, ctx

from prime_norm_window_sampler_bulk import START_BITS, WHEEL_BITS
from prime_norm_window_sampler_cubic import pi, polynomial, supply
from prime_norm_window_sampler_local import PLANS
from prime_norm_window_sampler_occupancy import BLOCKS, SLOTS, WIDTH, interval

PIVOT = 25
END = 32
MARGIN = 5_000_000
EXCESS = 220_000
MEAN_CAP = 198_410_000
EXTRA_BITS = 9_000
TAIL = 7_570_000


def centered_cost():
    """Bound the sum of dependent slot charges by four independent row moments."""
    counts = [pi(2**h) for h in range(WHEEL_BITS, PIVOT+1)]
    early = sum(h*(end-start) for h, start, end in
                zip(range(WHEEL_BITS+1, PIVOT+1), counts, counts[1:]))
    assert early == 47_776_108
    eta = 1/(2*(PIVOT*arb(2).log())**2-1)
    charges = [PIVOT+3+4*END*eta]+[3]*(END-PIVOT-1)+[-END]
    low = high = second = partial = arb(0)
    for h, change in enumerate(charges, PIVOT):
        lower, upper = interval(h)
        square_change = (partial+change)**2-partial**2
        assert (change > 0) == (square_change > 0)
        low += change*(lower if change > 0 else upper)
        high += change*(upper if change > 0 else lower)
        second += square_change*(upper if square_change > 0 else lower)
        partial += change
    peak = partial+END
    assert partial > 0 and peak+END < 79 and peak-low > high
    variance = second-low**2+(WIDTH-1)*arb(2)**-351*(peak+END)**2
    row_variance = WIDTH*variance
    centered = WIDTH*(peak-low)
    fourth = BLOCKS*centered**2*row_variance+3*BLOCKS*(BLOCKS-1)*row_variance**2
    mean = early+SLOTS*high
    tail = fourth/MARGIN**4
    assert mean < MEAN_CAP and tail < arb('2.242e-6')
    print('prime counts, early bits', counts, early)
    print('eta, slot mean bounds, variance, maximum centered line, total mean, tail',
          *map(float, (eta, low, high, variance, centered, mean, tail)))
    return eta, tail


def many_grids(maximum, density):
    """Charge rare records per grid and the ordinary prime upper per chosen rank."""
    seconds = 36525*864
    price = F('8.015529')*3101
    grids = seconds//price
    assert grids == 1269
    two = arb(2)
    t = arb(2)/10_000
    extra = 400_000
    drop = (maximum*((END*t).exp()-1-END*t)/END-extra*t).exp()
    assert drop < arb('5.2e-16')
    endpoint = two**-450
    print('grid seconds, full grids in one CPU year, subset tail',
          float(price), grids, float(drop))
    for margin, level in ((14_000_000, 2_890_000), (19_000_000, 390_000)):
        slack = START_BITS-MEAN_CAP-margin-2*(extra+1+level)-EXTRA_BITS
        assert slack == 998
        cost_tail = arb('2.242e-6')*(arb(MARGIN)/margin)**4
        debit = cost_tail+arb('8.763e-10')
        per_rank = 1/((1-drop)*density*level*two.log())
        # One additive endpoint for the complement and another for the chosen event.
        per_grid = debit+3*per_rank*(debit+drop+2*endpoint)
        ceiling = 3*per_rank+grids*per_grid
        crossing = int(((arb('.5')-3*per_rank)/per_grid).ceil().unique_fmpz())
        print('margin, level, debit, per rank, year upper, necessary grids, projected CPU years',
              margin, level, *map(float, (debit, per_rank, ceiling)),
              crossing, float(crossing*price/seconds))
        if margin == 14_000_000:
            assert ceiling < arb('.0001067')
        else:
            assert 3*per_rank+42_900_000*per_grid < arb('.5')
            assert 42_900_000*price > 33_780*seconds


def discovery():
    eta, exceptional = centered_cost()
    maximum = SLOTS*(END-PIVOT+2*END*eta)
    t = arb(1)/10_000
    drop = (maximum*((END*t).exp()-1-END*t)/END-EXCESS*t).exp()
    assert maximum < 69_861_000 and drop < arb('.000021')
    two = arb(2)
    a = END*two.log()
    density = 1/(arb.const_euler().exp()*(a+1/(2*a)))
    assert density > arb('.02528726')
    assert START_BITS == 219_000_000 and (BLOCKS+1)*(2+START_BITS*two.log()) < 2**37
    tape = supply()
    assert tape < arb('8.763e-10')
    print('worst subset mean, mass loss, tail wheel ratio', *map(float, (maximum, drop, density)))
    for features, level in ((EXTRA_BITS, TAIL), (10_000_000, 2_570_000)):
        slack = START_BITS-features-MEAN_CAP-MARGIN-2*(EXCESS+1+level)
        assert slack >= 512
        per_guess = (1+two**-450)/((1-drop)*density*level*two.log())
        debit = exceptional+tape
        minimum = int(((arb('.5')-debit)/per_guess).ceil().unique_fmpz())
        print('feature bits, tail level, slack, cap per guess, one, three, necessary guesses',
              features, level, slack, *map(float, (per_guess, debit+per_guess,
                                                  debit+3*per_guess)), minimum)
        if features == EXTRA_BITS:
            assert debit+3*per_guess < arb('.00002486') and minimum >= 66_342
            assert debit+3*2**14*per_guess < arb('.371')
        else:
            assert debit+3*per_guess < arb('.00006885')
    many_grids(maximum, density)


def grouped_starts():
    """Use a separate uniform constant on each group, with common higher terms."""
    groups = 8
    rows, _, _, bits = PLANS[-1]
    counts = Counter(j % groups for j in range(BLOCKS))
    assert max(counts.values()) <= rows == 40 and bits == 500_000
    cap = arb('1.717449831898e-7')
    assert 2_911_293*cap+arb(2)**-234 < arb('.5')
    assert 3*2**19*cap+arb(2)**-215 < arb('.271')
    raw_bytes = (groups+7)*START_BITS//8+288
    repeated = F('8.015529')*3101*groups
    assert repeated < F('.030')*SLOTS
    print('group sizes, tape bytes, repeated synthetic seconds',
          list(counts.values()), raw_bytes, float(repeated))

    # Two independent constants and one shared nonconstant cubic on five rows.
    # A power-of-two ring is a negative control for the unit-gap hypothesis.
    for modulus in (5, 4):
        joint = {indices: Counter() for indices in combinations(range(5), 4)}
        for row in product(range(modulus), repeat=5):
            starts = [polynomial([row[j % 2], *row[2:]], j) % modulus for j in range(5)]
            for indices, counts in joint.items():
                counts[tuple(starts[j] for j in indices)] += 1
        uniform = sum(len(c) == modulus**4 and set(c.values()) == {modulus}
                      for c in joint.values())
        assert (uniform == len(joint)) == (modulus == 5)
        print('toy ring, assignments, uniform four-row marginals', modulus, modulus**5, uniform)


def direct_record(seed, offsets, primes):
    """Record each position's first divisor separately, with zero for a survivor."""
    labels = [101+6*(seed+c) for c in offsets]
    return (seed % 5, tuple(next((p for p in primes if n % p == 0), 0)
                           for n in labels))


def branch_law(offsets, primes, stats):
    """Enumerate the disjoint ideal paths, branching only on newly hit residues."""
    frontier = [(tuple([0]*len(offsets)), F(1), 1, {})]
    for p in primes:
        next_paths = []
        for record, mass, modulus, missed in frontier:
            groups = {}
            for i, c in enumerate(offsets):
                if not record[i]:
                    root = (-101*pow(6, -1, p)-c) % p
                    groups.setdefault(root, []).append(i)
            for simultaneous in groups.values():
                changed = list(record)
                for i in simultaneous:
                    changed[i] = p
                stats['multiple'] += len(simultaneous) > 1
                next_paths.append((tuple(changed), mass/p, modulus*p, missed))
            if len(groups) < p:
                blank = mass*(p-len(groups))/p
                next_paths.append((record, blank, modulus, {**missed, p: set(groups)}))
        frontier = next_paths
    law = {}
    for record, mass, modulus, missed in frontier:
        assert record not in law
        assert mass*modulus == prod(F(p-len(bad), p) for p, bad in missed.items())
        law[record] = mass
    assert sum(law.values()) == 1
    return law


def integer_square(bad, cap, step, start):
    """Evaluate the truncated centered sum on a full period of a coprime AP."""
    primes = tuple(bad)
    period = prod(primes)
    assert gcd(step, period) == 1
    terms = []
    retained = F(0)
    for chosen in product((False, True), repeat=len(primes)):
        subset = [p for p, take in zip(primes, chosen) if take]
        if prod(subset) <= cap:
            terms.append(subset)
            retained += prod(F(len(bad[p]), p) if take else F(p-len(bad[p]), p)
                             for p, take in zip(primes, chosen))
    norm = sum(prod(F(len(bad[p]), p-len(bad[p])) for p in term) for term in terms)
    assert retained == norm*prod(F(p-len(bad[p]), p) for p in primes)
    scale = prod(p-len(bad[p]) for p in primes)
    values = []
    for k in range(period):
        a = start+step*k
        numerators = {p: len(bad[p])-p*(a % p in bad[p]) for p in primes}
        score = sum(prod(numerators[p] if p in term else p-len(bad[p])
                         for p in primes) for term in terms)
        if all(a % p not in bad[p] for p in primes):
            assert score == scale*norm
        values.append(score)
    assert sum(x*x for x in values) == period*scale**2*norm
    return values, scale**2*norm, terms


def miniature():
    stats = Counter()
    primes = (7, 11, 13)
    period = 5*prod(primes)
    for offsets in ((0, 0, 1, 2, 2, 3), (0, 7, 14, 3, 16, 29), tuple(range(9))):
        law = branch_law(offsets, primes, stats)
        direct = Counter(direct_record(a, offsets, primes) for a in range(period))
        assert len(direct) == 5*len(law)
        for (_, record), count in direct.items():
            assert count == period*law[record]/5
        stats['direct'] += period
        stats['paths'] += len(direct)
    # Reconstruct the affine offsets from the cubic quotients on each side of a wrap.
    modulus = 61
    for higher in ((0, 0, 0), (1, 4, 3), (20, 27, 50)):
        slopes = [polynomial([2, 5, 9, 4], j) % modulus for j in range(5)]
        fixed = [polynomial([0, *higher], j) for j in range(5)]
        cuts = sorted({0, modulus, *(-c % modulus for c in fixed)})
        for left, right in zip(cuts, cuts[1:]):
            reduced = [c-modulus*((c+left)//modulus) for c in fixed]
            offsets = [c+i*y for c, y in zip(reduced, slopes) for i in range(3)]
            for seed in range(left, right):
                raw = [(seed+c) % modulus+i*y for c, y in zip(fixed, slopes) for i in range(3)]
                assert direct_record(0, raw, primes)[1] == direct_record(seed, offsets, primes)[1]
                stats['wraps'] += 1
    # Mixed products and primitive frequencies on progressions with different steps.
    for step in (5, 20, 80):
        for cap in (11, 80, 1001):
            bad = {7: {0, 1, 6}, 11: {1, 2}, 13: {5}}
            early, e_norm, early_terms = integer_square(bad, cap, step, 23)
            late, l_norm, late_terms = integer_square({17: {4}, 19: {5}}, 19, step, 23)
            size = lcm(len(early), len(late))
            total = sum((early[k % len(early)]*late[k % len(late)])**2 for k in range(size))
            assert total == size*e_norm*l_norm
            frequencies = []
            for d, r in product(early_terms, late_terms):
                q = prod(d)*prod(r)
                frequencies.extend((step*a % q)*(size//q) for a in range(q) if gcd(a, q) == 1)
            frequencies.sort()
            gaps = [b-a for a, b in zip(frequencies, frequencies[1:])]
            assert min(gaps+[size-frequencies[-1]])*(cap*19)**2 >= size
            stats['mixed'] += size
            stats['frequencies'] += len(frequencies)
    print('exact controls', dict(stats))


if __name__ == '__main__':
    ctx.prec = 180
    discovery()
    grouped_starts()
    miniature()
