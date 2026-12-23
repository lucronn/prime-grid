"""Per-row shortlist limits with complete strike reports and displaced phases."""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb, floor, lcm, prod

from flint import arb, ctx

from prime_norm_prefix import H
from prime_norm_window_sampler import prime_density
from prime_norm_window_sampler_bulk import START_BITS, WHEEL_BITS
from prime_norm_window_sampler_cascade import WIN
from prime_norm_window_sampler_occupancy import BLOCKS, WIDTH, V_MAX

PASSES = 5_026_590
TAPE = '8.763e-10'


def ceiling(x):
    return int(x.ceil().unique_fmpz())


def parameters(bits):
    ln2 = arb(2).log()
    low = WHEEL_BITS*ln2
    high = bits*ln2
    wheel = arb.const_euler().exp()*(high+1/(2*high))
    lam = WIDTH*(arb(V_MAX)*wheel).log()
    mean = WIDTH*(bits-WHEEL_BITS+2*bits/(2*low**2-1))
    ratio = arb(107)/100
    level = ceiling(mean*ratio)+bits
    delta = ((ratio-1-ratio*ratio.log())*mean/bits).exp()
    assert 2*level < START_BITS and delta < arb(2)**-42
    records = level+ceiling(lam/ln2)
    loss = 1-arb(START_BITS)/(bits*(2**bits-1))
    assert loss > arb('.998')
    return level, records, lam, delta, wheel/loss


def shortlist(bits, extra, take, grh):
    level, records, lam, delta, wheel = parameters(bits)
    two = arb(2)
    ln2 = two.log()
    length = START_BITS-records-extra-256
    late = (length-320)//2-level
    assert late >= 20_000 and late > bits
    assert 113_000_000+START_BITS-length+1+2*level < H
    eps = two**-280
    assert (1+START_BITS*ln2)*two**-320 < eps
    assert (2+2*level*ln2)*two**(bits+2*level-length) < eps
    lower = 1-eps-(1+eps)*lam*delta/(1-delta)
    assert lower > 1-two**-29
    tail = 2*delta+two**-256
    if grh:
        # The common integral is kept until the full signed sum is bounded.
        budget = START_BITS-H//2-30
        charge = extra+records+2*level+4*lam/ln2
        assert charge < budget-512
        tail += two**-512
        cap = wheel/((H-34)*ln2*lower)
    else:
        cap = (1+eps)*wheel/(late*ln2*lower)
    single = take*(cap+tail)
    recall = single/(WIDTH*prime_density(arb(V_MAX)))
    assert 0 < single < 1
    upper = sum((-1)**(k+1)*comb(BLOCKS, k)*single**k for k in (1, 2, 3))
    upper += arb(TAPE)
    return length, late, single, recall, upper, cap, tail


def limits():
    assert 491_505*10**6//97_781 == PASSES
    # One batch of displacements with at most one turn across the box.
    cuts = 1+PASSES*WIDTH*(1+2**64)
    charge = (cuts-1).bit_length()
    assert charge == 102
    plans = [
        (32, 0, 1024, False), (32, 51_000_000, 1024, True),
        (32, 32*PASSES+charge, 1024, False),
        (32, 35*PASSES+charge, 1024, False),
        (52, 49_000_000, 1024, True),
        (128, 0, 1024, False), (410, 10_000_000, 1024, True),
        (512, 100_000, 1024, True),
        (1400, 2_000_000, 32, False), (1960, 2_000_000, 1, False),
    ]
    for bits, extra, take, grh in plans:
        length, late, single, recall, upper, _, _ = shortlist(bits, extra, take, grh)
        level, records, *_ = parameters(bits)
        print(bits, extra, take, 'GRH' if grh else 'sieve', level, records,
              length, late, *map(float, (single, recall, upper)))
        if bits == 512 or extra == 35*PASSES+charge:
            assert single < arb(WIN) and recall < arb('.81450625')
        else:
            assert upper < arb('.5')


def admission():
    # A proposer reading only the row report must decide whether to admit the row.
    # On admitting more than 32 rows this particular schedule aborts.
    p = arb('.00326141')
    expected = arb('14.68')
    for bits, extra in ((32, 51_000_000), (52, 49_000_000), (64, 47_000_000),
                        (88, 45_000_000), (108, 43_000_000), (128, 40_000_000),
                        (350, 15_000_000)):
        _, _, _, _, _, cap, tail = shortlist(bits, extra, 1, True)
        # Conservative even when every tail event is charged separately by slot.
        prime = WIDTH*cap
        assert prime < 1
        miss = p-prime*expected/BLOCKS-WIDTH*tail
        upper = arb('32.25')*prime+BLOCKS*WIDTH*tail+arb('1e-9')
        if bits == 108:
            d = prime+WIDTH*tail
            z = arb('35.5')*prime+BLOCKS*WIDTH*tail
            assert d < z < 1
            low = z-z**2/2+z**3/6+(1-z)*d*z/2+d**2*z/3
            high = z*arb('34.5')/(arb('34.5')+arb('3.5')**2)
            assert high < low
            upper = low+arb('1e-9')
        assert miss > 0
        if bits <= 108:
            assert upper < arb('.5')
        print('root', bits, extra, 'invalid lower', float(miss),
              'aborting cap', float(min(1, upper)))


def weighted_tail():
    """Test the product cutoff, blank cancellation and residue-table costs."""
    primes = (5, 7, 11, 13)
    bad = {p: set(range(i+1)) for i, p in enumerate(primes)}
    subsets = [a for k in range(len(primes)+1) for a in combinations(primes, k)]
    rate = {p: F(len(bad[p]), p) for p in primes}
    norms = {a: prod(rate[p]/(1-rate[p]) for p in a) for a in subsets}
    coefficients = {a: prod(2*len(bad[p]) for p in a) for a in subsets}
    checks = 0
    for limit in (1, 5, 31, 64, 93, 105, 1024, 4096):
        kept = [a for a in subsets if prod(a) <= limit]
        weight = sum(norms[a] for a in kept)
        assert sum(coefficients[a] for a in kept) <= limit*prod(1+2*r for r in rate.values())
        norm = 0
        for hits in subsets:
            g = {p: (rate[p]-int(p in hits))/(1-rate[p]) for p in primes}
            psi = sum(prod(g[p] for p in a) for a in kept)
            mass = prod(rate[p] if p in hits else 1-rate[p] for p in primes)
            norm += mass*psi**2
            assert (not hits)*weight**2 >= (1-len(hits))*psi**2
            for p in hits:
                assert psi == sum(prod(g[q] for q in a) for a in kept
                                  if p not in a and p*prod(a) > limit)
            if prod(hits) > limit//max(primes):
                # exp(t log2 p) = p in this check.
                partial = sum(prod(p-1 for p in a) for a in kept if set(a) <= set(hits))
                assert partial > F(limit, max(primes))
            checks += 1
        assert norm == weight
    print('product-truncated tails and blank controls', checks)


def replies(x, bank):
    return tuple(floor(8*((F(a, q)+error)*x+shift)) % 8
                 for a, q, error, shifts in bank for shift in shifts)


def partition(points, step, bank):
    """Group exact rational parts, then cut only when a response changes."""
    new_step = lcm(step, *(q for _, q, _, _ in bank))
    span = points[-1]-points[0]
    cuts = 1+sum(len(shifts)*(1+floor(8*span*abs(error)))
                 for _, _, error, shifts in bank if error)
    cells = []
    for offset in range(min(new_step//step, len(points))):
        run = []
        for x in points[offset::new_step//step]:
            value = replies(x, bank)
            if run and value != prior:
                cells.append(run)
                run = []
            run.append(x)
            prior = value
        cells.append(run)
    fan = cuts*(new_step//step)
    assert len(cells) <= fan
    return cells, new_step, fan


def adaptive():
    shifts = (F(-1, 2), F(0), F(3, 7))
    first = [(1, 3, F(0), shifts), (-2, 5, F(1, 4096), shifts)]
    tested = leaves = longest = 0
    for step, start in product((1, 3, 5, 15), (0, 2)):
        points = list(range(start, 4096, step))
        cells, new_step, fan = partition(points, step, first)
        total = 0
        seen = []
        for cell in cells:
            key = replies(cell[0], first)
            next_bank = [(3, 6+key[-1], F(-1, 1000+key[2]), shifts)]
            children, last, split = partition(cell, new_step, next_bank)
            total += F(len(children), fan*split)
            for group in children:
                leaves += 1
                longest = max(longest, len(group))
                assert group == list(range(group[0], group[-1]+1, last))
                assert all(replies(x, first) == key for x in group)
                assert len({replies(x, next_bank) for x in group}) == 1
                seen.extend(group)
        assert sorted(seen) == points and total <= 1
        tested += len(seen)
    print('adaptive inputs, leaves, longest', tested, leaves, longest)


if __name__ == '__main__':
    with ctx.workprec(192):
        limits()
        admission()
        weighted_tail()
        adaptive()
