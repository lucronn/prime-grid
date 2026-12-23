"""Conditional service rate of the 15-bit selector given all clipped hits."""

from collections import Counter
from fractions import Fraction as F
from math import gcd, lcm

from flint import arb, ctx

from prime_norm_prefix import H, LOSS
from prime_norm_window_sampler import PRIMARY, REPLAY, SQUARE, prime_density
from prime_norm_window_sampler_bulk import LEVEL_BITS, START_BITS, WHEEL_BITS
from prime_norm_window_sampler_iid import stop_law
from prime_norm_window_sampler_log import DEBIT
from prime_norm_window_sampler_smooth import effective
from prime_norm_window_sampler_walk import STEP_BUDGET, WORDS, multiply

WIDTH = 32767
BINS = 65536


def upper(x):
    return int(x.ceil().unique_fmpz())


def probability(level, blocks, proofs, lam):
    two = arb(2)
    mark = (1+two**-122)/(arb('.04049846092781')*effective(level)*two.log())
    q = WIDTH*mark
    target = WIDTH*prime_density(arb('.04049846092782'))
    prime = target*(1-(WIDTH-1)*(1+two**-20)*mark)
    coupling = (blocks-1)*proofs*lam*(q+lam*q.sqrt())
    loss = LOSS+DEBIT
    return stop_law(blocks, proofs, q, prime)-arb(loss.numerator)/loss.denominator-coupling


def costs(level, lam):
    """Per-slot integer bounds on mean and on the variance per summed slot."""
    assert level <= LEVEL_BITS and WIDTH < 2**WHEEL_BITS
    two = arb(2)
    b = level*two.log()
    log_w = WHEEL_BITS*two.log()
    density = arb('.04049846092782')
    assert density+1+log_w*(1+log_w) < 210
    mean = upper(density*(b+251))
    envelope = upper(density*b+210)
    assert mean <= envelope < 2**24
    # Cover all endpoint terms in a target-conditioned line, including centering.
    assert 2**30*WIDTH**3*two**(2*level+24-START_BITS) < 1
    second = arb(envelope)**2*(210+arb(envelope)/3)
    variance = upper((second+1)*(1+2*lam/(1-lam)))
    return mean, variance


def tail(n, mean, variance, capacity):
    """Cantelli on an independent prefix and a prime-conditioned final block."""
    extra = capacity-n*mean
    if extra <= 0:
        return arb(1)
    return arb(n*variance)/(n*variance+extra**2)


def physical():
    two = arb(2)
    lam = (WORDS-1)/two**64
    prime_bound = arb('1.086e-7')
    assert 1/(arb('.04')*(H-34)*two.log())+two**-180 < prime_bound
    for proofs, blocks, level, rate in ((4, 320, 32_000_000, 15_000_000),
                                       (4, 380, 32_000_000, 7_200_000),
                                       (4, 320, 38_000_000, 5_000_000),
                                       (3, 333, 51_000_000, 3_250_000)):
        n = WIDTH*blocks
        assert n <= 2**26
        seconds = 290*86400-10800-120-F(n, 1000)-(blocks-1)*STEP_BUDGET
        seconds -= (proofs*PRIMARY+REPLAY)*SQUARE
        budget = int(seconds)*rate
        mean, variance = costs(level, lam)
        floor = probability(level, blocks, proofs, lam)
        direct = tail(n, mean, variance, budget)
        markov = arb(n*mean)/budget
        stopped = n*lam*((BINS+1)*prime_bound).sqrt()
        for j in range(1, blocks+1):
            stopped += WIDTH*prime_bound*tail(j*WIDTH, mean, variance,
                                                budget*(BINS-1)//BINS)
        assert stopped < direct < markov
        assert floor-stopped > arb('.5')
        print('proofs, blocks, level, slots, whole seconds, rate, budget',
              proofs, blocks, level, n, int(seconds), rate, budget)
        print('mean, variance, total expected upper, packed input',
              mean, variance, n*mean, 8*WORDS+16*(blocks-1))
        print('net, Markov, Cantelli, stopped debit, stopped net',
              *map(float, (floor, markov, direct, stopped, floor-stopped)))
        if blocks == 320 and level == 32_000_000:
            naive = tail(n, mean, variance, int(seconds)*20_000_000)
            print('full cap at 20M/s, net', float(naive), float(floor-naive))
            assert floor-naive > arb('.5')


def mini_moments():
    """Exact pair sums for arbitrary finite sets of coprime update periods."""
    for step, width, limit in ((30, 4, 121), (210, 7, 169)):
        periods = [d for d in range(2, limit+1) if gcd(d, step) == 1]
        mean = sum(F(1, d) for d in periods)
        second = sum(F(1, lcm(d, e)) for d in periods for e in periods)
        major = F(0)
        for g in [1]+periods:
            mass = sum(F(1, a) for a in range(1, limit//g+1) if gcd(a, step) == 1)
            major += mass**2/g
        assert second <= major
        assert all(gcd(h, d) == 1 for h in range(1, width) for d in periods)
        # Two different slots are independent over a complete period for each pair.
        pairs = sum(F(1, d*e) for d in periods for e in periods)
        assert pairs == mean**2
        print('miniature periods, pairs, second, majorant',
              len(periods), len(periods)**2, float(second), float(major))


def mini_stopped():
    """Exact stopped costs on the same 16-state stationary walk as the selector."""
    steps = Counter(b+4*multiply(a, b, 7) for a in range(4) for b in range(4))
    lam = F(1, 4)
    assert max(abs(sum(mult*(-1)**((offset & mask).bit_count())
                       for offset, mult in steps.items())) for mask in range(1, 16)) == 4
    cost = [10, 9, 9, 9, 0, 4, 2, 0, 1, 1, 0, 5, 1, 2, 3, 0]
    target = {0, 1, 2}
    bins = 16
    previous = Counter({(x, cost[x]): 1 for x in range(16)})
    checks = altered = 0
    for depth in range(1, 5):
        counts = Counter()
        for (x, used), weight in previous.items():
            for offset, mult in steps.items():
                counts[x ^ offset, used] += weight*mult
        size = 16**(depth+1)
        for cap in range(1, 41):
            actual = sum(w for (x, u), w in counts.items() if x in target and u+cost[x] > cap)
            independent = sum(w for (_, u), w in previous.items()
                              for x in target if bins*(u+cost[x]) > (bins-1)*cap)
            excess = F(max(0, actual-independent), size)
            assert excess**2 <= lam**2*(bins+1)*F(len(target), 16)
            altered += int(actual > independent)
            checks += 1
        previous = Counter()
        for (x, u), weight in counts.items():
            previous[x, u+cost[x]] += weight
        assert sum(previous.values()) == size
    assert altered > 0
    print('stopped cost comparisons, positive errors after bucketing', checks, altered)


def mini_or():
    """Check first-hit semantics, repeated records and omitted unique witnesses."""
    width = 7
    changed = 0
    for mask in range(1 << width):
        expected = 0
        updates = []
        for j in range(1, width+1):
            if mask & (1 << (j-1)):
                updates.append(j)
            else:
                expected ^= j

        def decode(stream):
            occupied = result = 0
            for j in stream:
                if not occupied & (1 << j):
                    occupied |= 1 << j
                    result ^= j
            return result

        assert decode(updates+updates[::-1]) == expected
        if updates:
            assert decode(updates[1:]) == expected ^ updates[0]
            changed += 1
    print('OR supports, omissions changing result', 1 << width, changed)


if __name__ == '__main__':
    mini_moments()
    mini_stopped()
    mini_or()
    with ctx.workprec(180):
        physical()
