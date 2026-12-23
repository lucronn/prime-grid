"""One clipped fifth-degree Dirichlet logarithm for boolean prime selection."""

from collections import Counter
from fractions import Fraction as F
from itertools import product as pairs
from math import comb, gcd, isqrt, prod
from random import Random
from time import perf_counter

from flint import arb, ctx

from prime_norm_prefix import H, LOSS
from prime_norm_window_sampler import calendar, prime_density
from prime_norm_window_sampler_bulk import LEVEL_BITS, START_BITS, WHEEL_BITS
from prime_norm_window_sampler_implicit import product
from prime_norm_window_sampler_panels import progression
from prime_norm_window_turns import proof, trial

MODULUS = 7200
LOG = (0, 60, -30, 20, -15, 12)
DEBIT = F(1, 10_000)


def counts(limit, step):
    """Build the clipped polynomial with exactly three Dirichlet products."""
    a = [int(d > 1 and gcd(d, step) == 1) for d in range(limit+1)]
    square = product(a, a, MODULUS)
    cube = product(a, square, MODULUS)
    row = [12*y-15*x for x, y in zip(a, square)]
    row[1] = 20
    tail = product(cube, row, MODULUS)
    return [(60*x-30*y+z) % MODULUS for x, y, z in zip(a, square, tail)]


def tuple_counts(limit, step):
    """Independent traversal of all eligible ordered tuples at each depth."""
    rows = [[0]*(limit+1) for _ in LOG]

    def visit(index, depth):
        if depth:
            rows[depth][index] += 1
        if depth < 5:
            for j in range(2, limit//index+1):
                if gcd(j, step) == 1:
                    visit(index*j, depth+1)

    visit(1, 0)
    return rows


def profiles(stats):
    # An exponent pattern with singles and repeated pairs. Inclusion-exclusion
    # enforces a nonempty product in each of the ordered tuple positions.
    for singles, doubles in pairs(range(121), range(3)):
        if singles+doubles == 0:
            continue
        def weak(j):
            return j**singles*comb(j+1, 2)**doubles

        ordered = [sum((-1)**(j-t)*comb(j, t)*weak(t) for t in range(j+1))
                   for j in range(6)]
        terms = [a*b for a, b in zip(LOG, ordered)]
        answer = sum(terms)
        if doubles <= 1:
            expected = 60*(singles == 1 and not doubles)+30*(not singles and doubles == 1)
            modulus = MODULUS if doubles == 0 else MODULUS//2
            assert (answer-expected) % modulus == 0
            assert (weak(64)-int(singles == 1 and not doubles)*64
                    -int(not singles and doubles == 1)*2080) % (4096 if not doubles else 2048) == 0
            stats['profiles'] += 1
            stats['lost quintic'] += int((sum(terms[:5])-expected) % modulus != 0)
        else:
            stats['excess mismatches'] += int(answer % (MODULUS//2) != 0)
    # A complete squarefree support has m singleton contributions. The
    # restricted coefficient identity also holds when larger products are cut.
    for m in range(1, 121):
        assert (60*m % MODULUS == 0) == (m == 120)
        assert all((60*m+30+t*3600) % MODULUS for t in (0, 1))
    assert stats['excess mismatches'] and stats['lost quintic']


def miniature(depth, bits, side, width, stats):
    limit = 1 << bits
    step, sites = progression(depth, 1, width*(side-1)+1)
    assert sites[0] > limit
    began = perf_counter()
    values = counts(limit, step)
    prep = perf_counter()-began
    rows = tuple_counts(limit, step)
    assert all(values[d] == sum(w*row[d] for w, row in zip(LOG, rows)) % MODULUS
               for d in range(1, limit+1))
    # Repeated squaring of the all-ones series is a separate unsigned check.
    unsigned = [int(d > 0 and gcd(d, step) == 1) for d in range(limit+1)]
    for _ in range(6):
        unsigned = product(unsigned, unsigned, 4096)
    primes = [p for p in range(2, limit+1) if trial(p) and gcd(p, step) == 1]
    out = []
    truth = []
    labels = []
    began = perf_counter()
    for n in sites:
        divs = [d for d in range(2, limit+1) if n % d == 0]
        hit = [p for p in primes if n % p == 0]
        squares = sum(n % (p*p) == 0 and p*p <= limit for p in hit)
        excess = sum(n % (p*p) == 0 for p in hit) > 1 or any(n % (p**3) == 0 for p in hit)
        code = sum(values[d] for d in divs) % MODULUS
        positive = sum(unsigned[d] for d in divs) % 4096
        prime = trial(n)
        assert proof(n, depth) == prime
        assert not prime or code == 0
        if not excess and len(hit) < 60:
            expected = {p: 60 for p in hit}
            expected.update({p*p: 30 for p in hit if p*p <= limit and n % (p*p) == 0})
            observed = {d: values[d] % 3600 for d in divs if values[d] % 3600}
            assert observed == expected and (code % 3600 == 0) == (not hit)
            assert sum(d.bit_length() for d in observed) <= 2*n.bit_length()+60
            stats['canceled terms'] += len(divs)-len(observed)
            stats['remaining terms'] += len(observed)
        if not excess and len(hit) < 64:
            assert code % 3600 == (60*len(hit)+30*squares) % 3600
            assert (code == 0) == (positive == 0) == (not hit)
            stats['eligible'] += 1
        else:
            stats['exceptional'] += 1
        labels.append(prime)
        out.append(code == 0)
        truth.append(not hit)
        stats['false marks'] += int(not prime and code == 0)
        stats['squares'] += squares
        stats['proofs'] += 1
    elapsed = perf_counter()-began
    rng = Random(953+bits)
    hits = attempts = 0
    for x, y in pairs(range(side), repeat=2):
        indices = [x+i*y for i in range(width)]
        slots = [i for i in indices if out[i]]
        if slots != [i for i in indices if truth[i]]:
            stats['exceptional disagreements'] += 1
        stats['panels'] += 1
        if not slots:
            stats['empty'] += 1
            continue
        rank = rng.getrandbits(128) % len(slots)
        choice = slots[rank]
        # Scan the actual modular indicators in order, including duplicate slots.
        for i in indices:
            rank -= int(out[i])
            if rank < 0:
                assert choice == i
                break
        hits += labels[choice]
        attempts += 1
        stats['selected'] += 1
    print('limit, tuple visits, active coefficients, selections, primes, setup/replay ms',
          limit, sum(map(sum, rows)), sum(v != 0 for v in values), attempts, hits,
          round(prep*1000, 3), round(elapsed*1000, 3))


def wheel_density():
    wheel = 1 << WHEEL_BITS
    flags = bytearray([1])*(wheel+1)
    for p in range(2, isqrt(wheel)+1):
        if flags[p]:
            flags[p*p::p] = bytes((wheel-p*p)//p+1)
    density = arb(1)
    for p in range(2, wheel+1):
        if flags[p]:
            density *= 1-arb(1)/p
    assert flags.count(1)-2 == 82025
    assert arb('.04049846092781') < density < arb('.04049846092782')
    return arb('.04049846092782')


def tails():
    two = arb(2)
    wheel = 2**WHEEL_BITS
    coprime = arb(48)/210
    # Witness p^3 or (pq)^2, individually indexed by p or pq.
    repeated = (coprime+coprime**2)/(2*(wheel-210)**2)+two**(1+H//2-START_BITS)
    t, u = WHEEL_BITS*two.log(), LEVEL_BITS*two.log()
    bound = (arb('1.782')*(u+1/(2*u))/(arb('1.781')*(t-1/(2*t)))).log()
    assert bound < arb('15.53')
    for threshold in (60, 64, 120):
        length, cutoff = 34, 200_000_000
        fraction = 1-arb(length)*H/(threshold*cutoff)
        assert fraction > 0
        large = (bound**length/prod(range(threshold-length+1, threshold+1))
                 +two**(cutoff-START_BITS))/fraction
        overall = (large+repeated)*2**28
        print('threshold, prime reciprocal bound, fraction, large debit, repeats, total',
              threshold, *map(float, (bound, fraction, large*2**28, repeated*2**28, overall)))
        assert overall < arb(DEBIT.numerator)/DEBIT.denominator


def net(draws, width, level, density):
    two = arb(2)
    energy = (1+two**-20)*(1+two**-122)/(level*two.log())
    extra = (width-1)*energy/density
    k = int(extra.floor().unique_fmpz())+1
    chance = width*prime_density(density)*(2*k-extra)/(k*(k+1))
    debit = LOSS+DEBIT
    return 1-(1-chance)**draws-arb(debit.numerator)/debit.denominator-draws*two**-102


def first_feasible(high, test):
    lo = 1
    assert test(high) > arb('.5')
    while lo+1 < high:
        mid = (lo+high)//2
        value = test(mid)
        assert value < arb('.5') or value > arb('.5')
        if value > arb('.5'):
            high = mid
        else:
            lo = mid
    assert test(high-1) < arb('.5') < test(high)
    return high


def physical():
    density = wheel_density()
    tails()
    assert 26+24+2*LEVEL_BITS-START_BITS+28 == -122
    assert 1+2*LEVEL_BITS*arb(2).log() < 2**28
    for draws, blocks in ((4, 5), (3, 9), (2, 50)):
        n = blocks << 19
        minimum = first_feasible(2**26, lambda w: net(draws, w, LEVEL_BITS, density))
        level = first_feasible(LEVEL_BITS, lambda l: net(draws, 2**26, l, density))
        assert level > 2**19+2
        print('draws, first width, first level at width 2^26, net at practical width',
              draws, minimum, level, float(net(draws, n, LEVEL_BITS, density)))
        print('width and level crossings',
              *(float(net(draws, minimum+i, LEVEL_BITS, density)) for i in (-1, 0)),
              *(float(net(draws, 2**26, level+i, density)) for i in (-1, 0)))
        # A 32-bit length and a 32-bit slot address for each surviving record.
        volume = draws*n*(2*H+60*(1+64))
        print('emitted bits upper, seconds at 320 GB/s', volume, volume/(8*320*10**9))
        calendar(draws, n, 2*START_BITS+128)


if __name__ == '__main__':
    with ctx.workprec(180):
        physical()
    stats = Counter()
    profiles(stats)
    for plan in ((5, 5, 8, 16), (6, 7, 16, 32), (7, 9, 12, 64)):
        miniature(*plan, stats)
    print('checks', dict(stats))
