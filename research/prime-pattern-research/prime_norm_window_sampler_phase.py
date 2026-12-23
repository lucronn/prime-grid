"""Conditional prime counts after complete row strikes and affine phase words."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod
from statistics import median

from flint import arb, ctx

from prime_norm_prefix import H
from prime_norm_window_sampler import prime_density
from prime_norm_window_sampler_bulk import START_BITS, WHEEL_BITS
from prime_norm_window_sampler_cascade import LIMITS, WIN
from prime_norm_window_sampler_local import PRIMES
from prime_norm_window_sampler_occupancy import BLOCKS, V_MAX, WIDTH
from prime_norm_window_sampler_spacing import calendar
from prime_norm_window_sampler_votes import FIRST_COST

END = 32
HITS = 18_000
RECORD_BITS = 550_000
MISS_BITS = 440_000
RELATIVE_BITS = 25_000
LIMBS = (H+63)//64
PAIR = ('0.031410', '0.016801', '0.017625', '0.016865', '0.017104')
SHARED = ('0.108767', '0.098073', '0.097342', '0.097730', '0.097781')


def constants():
    two = arb(2)
    ln2 = two.log()
    lo, hi = WHEEL_BITS*ln2, END*ln2
    mean = WIDTH*((hi+1/(2*hi))/(lo-1/(2*lo))).log()
    count = HITS*(1+(arb(PRIMES)*WIDTH/HITS).log())/ln2
    assert mean < 15_520 and mean/ln2 < 24_000
    assert 15_520 < HITS < 2*15_520 and HITS*END < START_BITS-1
    tail = 2*(HITS-15_520-HITS*(arb(HITS)/15_520).log()).exp()
    assert count < RECORD_BITS and tail < two**-200
    print('hitting primes mean, log2 records, log2 overflow',
          *map(float, (mean, count, tail.log()/ln2)))

    eta = 1/(2*lo**2-1)
    maximum = WIDTH*(END-WHEEL_BITS+2*END*eta)
    t = arb('.003')
    delta = (maximum*((END*t).exp()-1)/END-t*(MISS_BITS-END)).exp()
    assert maximum < 398_675 and delta < two**-93
    endpoint = two**-320*(1+START_BITS*ln2)
    assert endpoint < two**-280
    # Lower envelope for the no-strike count times the early squared norm.
    lower = 1-endpoint-(1+endpoint)*mean*delta/(1-delta)
    assert lower > 1-two**-77
    density = 1/(arb.const_euler().exp()*(hi+1/(2*hi)))
    density *= 1-arb(START_BITS)/(END*(2**END-1))
    constant = (1+endpoint)/(lower*density*ln2)
    assert constant < arb('57.2')
    print('subset mean, log2 boundary, final constant',
          float(maximum), float(delta.log()/ln2), float(constant))


def levels(queries):
    """Long-line and remaining prime-sieve exponents after the lifted partition."""
    dimension = queries+1
    leaves = RECORD_BITS+80*queries
    bits = (START_BITS-leaves-256)//dimension
    length = bits-RELATIVE_BITS-4-4*(dimension-1).bit_length()
    return length, (length-320)//2-MISS_BITS


def ranking():
    rho = prime_density(arb(V_MAX))
    assert rho > arb('1.07237e-7')
    assert WIDTH*2**64+1 <= 2**80
    epsilon = arb(2)**-198
    for stage, take in enumerate(LIMITS, 1):
        for target in (WIDTH*rho*(arb(19)/20)**stage, arb(WIN)):
            def cap(n):
                size, level = levels(n)
                if level < 1:
                    return arb(take)
                assert size > 2*MISS_BITS+320 and size < START_BITS
                return take*(arb('57.2')/level+epsilon)

            queries = 0
            while cap(queries+1) < target:
                queries += 1
            assert cap(queries) < target < cap(queries+1)
            length, level = levels(queries)
            print('kept, target, queries, length, level, upper count and retention',
                  take, float(target), queries, length, level, float(cap(queries)),
                  float(cap(queries)/(WIDTH*rho)))
    _, level = levels(223)
    assert BLOCKS*(arb('57.2')/level+epsilon) < arb('.492')
    print('one choice per row, 223 queries, grid upper', float(BLOCKS*arb('57.2')/level))


def votes():
    """Amplify a fixed-input guarantee using the intersection of positive events."""
    for count, repeats in ((8, 27), (9, 24)):
        _, level = levels(count*repeats)
        cap = F('57.2')/level
        rate = (cap*F(2, 3)**repeats+F(5, 3)**repeats/2**198)/(1-cap)
        assert rate < F('1.07237e-7')
        print('probes, repeats, level, implied prime density and grid upper',
              count, repeats, level, float(rate), float(BLOCKS*WIDTH*rate))


def uniform_probes():
    two = arb(2)
    precision = 144
    assert LIMBS == 5_190_514 and WIDTH < 2**15
    assert START_BITS+2+66*63+6+precision+15*63 < 64*LIMBS
    for degree in (1, 2, 4, 8, 16, 32, 64):
        bits = precision*degree+15*comb(degree, 2)
        calls = 216_000_000//bits
        excess = calls*bits+RECORD_BITS+WIDTH-START_BITS
        assert excess <= -2_000_000
        loss = two**-64+two**-200+two**(excess//2)
        loss += calls*degree*WIDTH*two**(64-precision)
        assert loss < arb('4.1e-14')
        print('degree, uniform phases, log2 compression slack, error',
              degree, calls, -excess, float(loss))
    for take in LIMITS:
        mass = take*(arb('1.71744984e-7')+arb('4.1e-14'))
        print('uniform phase expected prime count and retention upper',
              take, float(mass), float(mass/(WIDTH*prime_density(arb(V_MAX)))))
    price = median([F(t) for t in PAIR])
    budget = calendar(BLOCKS, 3)-FIRST_COST
    guard = F(2*LIMBS*WIDTH, 2**128)*WIDTH*BLOCKS*1_500_000
    print('median CPU seconds, projected grid seconds, three-proof probe budget, guard loss',
          float(price), float(price*BLOCKS), budget//(price*BLOCKS), float(guard))
    assert budget//(price*BLOCKS) < 1_500_000 and guard < F(1, 2**45)
    shared = median([F(t) for t in SHARED])
    spans = [sum(j**k for k in range(4)) for j in range(BLOCKS)]
    assert 2*LIMBS*WIDTH*max(spans) < 2**64
    error = F(4*LIMBS*sum(spans)*comb(WIDTH+1, 2), 2**128)
    print('shared median, grid words/second, error per grid, first-stage passes, full passes',
          float(shared), float(BLOCKS*WIDTH/shared), float(error),
          491_505//shared, budget//shared)
    assert (budget//shared)*error < F(1, 200_000)


def kernel():
    """Check the lower square, the single-hit cancellation and restricted norms."""
    bad = {5: {1, 2}, 7: {1, 3, 4}, 11: {0, 8}}
    primes = list(bad)
    period = prod(primes)
    rates = {p: F(len(bad[p]), p-len(bad[p])) for p in primes}
    checks = Counter()
    for cut in (1, 4, 5, 10, 11, 34, 35, 55, 77, 384, 385):
        subsets = [d for j in range(4) for d in combinations(primes, j) if prod(d) <= cut]
        norm = sum(prod(rates[p] for p in d) for d in subsets)
        lower = F(0)
        restricted = Counter()
        for x in range(period):
            strikes = [p for p in primes if x % p in bad[p]]
            g = {p: (-1 if p in strikes else rates[p]) for p in primes}
            terms = {d: prod(g[p] for p in d) for d in subsets}
            score = sum(terms.values())
            value = (1-len(strikes))*score**2
            assert value <= (not strikes)*norm**2
            lower += value
            checks['points'] += 1
            for p in strikes:
                assert score == sum(v for d, v in terms.items() if p not in d and p*prod(d) > cut)
                restricted[p] += score**2
                checks['cancellations'] += 1
        assert lower+sum(restricted.values()) == period*norm
        for p in primes:
            boundary = sum(prod(rates[q] for q in d) for d in subsets
                           if p not in d and p*prod(d) > cut)
            assert restricted[p] == period//p*len(bad[p])*boundary
            checks['norms'] += 1
    print('lower square checks', dict(checks))


def lifts():
    """Reconstruct adaptive row answers from lifted cells before enforcing blanks."""
    stats = Counter()
    for slope in (0, 1, 7, 13):
        size, width, scale, bins = 503, 4, 37, 4
        records = defaultdict(set)
        for x in range(size):
            hits = tuple((p, x % p) for p in (5, 7, 11)
                         if any((101+6*(x+i*slope)) % p == 0 for i in range(width)))
            records[hits].add(x)
        overlap = F(0)
        for hits, actual in records.items():
            modulus = prod(p for p, _ in hits)
            overlap += F(1, modulus)
            reduced = next(iter(actual)) % modulus
            recovered = set()
            for x in range(reduced, size, modulus):
                stats['raw'] += 1
                alpha = 3+len(hits)
                for _ in range(2):
                    shifts = [alpha*(101+6*i*slope) for i in range(width)]
                    quotient, rem = divmod(6*alpha*x, scale)
                    assert 0 <= 6*alpha*x-scale*quotient < scale
                    starts = {0, scale*bins}
                    for offset in shifts:
                        starts.update((k*scale-bins*offset) % (scale*bins) for k in range(bins))
                    lower = max(s for s in starts if s <= rem*bins)
                    words = [((lower+bins*v) % (scale*bins))//scale for v in shifts]
                    direct = [bins*((alpha*(101+6*(x+i*slope))) % scale)//scale
                              for i in range(width)]
                    assert words == direct and len(starts)-1 <= width*bins+1
                    alpha = sum(words)-3
                    stats['lifted'] += 1
                if all((101+6*(x+i*slope)) % p for p in (5, 7, 11)
                       if modulus % p for i in range(width)):
                    recovered.add(x)
            assert recovered == actual
        assert overlap <= prod(1+F(width, p) for p in (5, 7, 11))
        stats['admitted'] += sum(map(len, records.values()))
    assert stats['raw'] > stats['admitted']
    print('adaptive path checks', dict(stats))


def pairs():
    """Exhaust two shifted high bits from a quadratic on a tiny dyadic ring."""
    modulus = 16
    for step in (2, 4):
        counts = {pair: Counter() for pair in combinations(range(4), 2)}
        for first, second, b0, b1 in product(range(modulus), repeat=4):
            table = []
            for x in range(4):
                constant = (first*x+second*x*x+b0) % modulus
                linear = (step*(first+2*second*x)+b1) % modulus
                table.append((constant//8, linear//8))
            for (x, y), histogram in counts.items():
                histogram[table[x], table[y]] += 1
        flat = sum(len(c) == 16 and set(c.values()) == {4096} for c in counts.values())
        assert (flat == 6) == (step == 2)
        print('quadratic step, seed tuples, uniform pairs', step, modulus**4, flat)


if __name__ == '__main__':
    ctx.prec = 180
    constants()
    ranking()
    votes()
    uniform_probes()
    kernel()
    lifts()
    pairs()
