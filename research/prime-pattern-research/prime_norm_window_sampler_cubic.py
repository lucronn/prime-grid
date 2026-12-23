"""Shared cubic starts, exact order certificate, and first-stage timing budget."""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, gcd, isqrt
from random import Random

from flint import arb, ctx, fmpz

from prime_norm_prefix import LOSS
from prime_norm_window_sampler_bulk import START_BITS, WHEEL_BITS
from prime_norm_window_sampler_fft import small_weights
from prime_norm_window_sampler_log import DEBIT
from prime_norm_window_sampler_occupancy import BLOCKS, LIMIT, SLOTS, WIDTH, interval, survival
from prime_norm_window_sampler_order import gross
from prime_norm_window_sampler_panels import progression
from prime_norm_window_sampler_spacing import calendar, checkpoints
from prime_norm_window_sampler_stages import ball, overflow, stages
from prime_norm_window_turns import proof

ORDER = 4
TOP = 64
RANK_BITS = 2304


def polynomial(row, j):
    value = 0
    for x in reversed(row):
        value = value*j+x
    return value


def wrap(top, j, kept):
    """Certify the quotient from leading words alone, or flag ambiguity."""
    low = polynomial(top, j)
    size = polynomial([1]*len(top), j)
    quotient = low >> kept
    if (low+size)//(2**kept-1) != quotient:
        return None
    return quotient


def permutation(size, rank):
    names = list(range(size))
    for count in range(size, 1, -1):
        rank, index = divmod(rank, count)
        names[index], names[count-1] = names[count-1], names[index]
    return tuple(names)


def supply():
    for gap in range(1, BLOCKS):
        assert gcd(pow(2, START_BITS, gap)-3, gap) == 1
    assert factorial(BLOCKS).bit_length() == 2042
    # One upper word per coefficient, both coordinate polynomials.
    span = sum(polynomial([1]*ORDER, j) for j in range(BLOCKS))
    ambiguous = F(8*span, 2**TOP-1)
    # Rejected coefficient draws, replacing the exceptional part of K^2,
    # lattice rounding at both ends, and the finite permutation tape.
    assert 6*ORDER+14*BLOCKS < 2**15 and START_BITS > 300
    # The C pilot rejects the entire highest leading-word bucket.
    tape = ambiguous+F(2*ORDER, 2**TOP)+F(1, 2**200)
    assert tape < F(1, 2**29)
    print('uniform start bytes, permutation bytes, wrap loss upper',
          2*ORDER*START_BITS//8, RANK_BITS//8, float(tape))
    return ball(tape)


def miniature():
    # The 6-bit domain has U=61. On a smaller composite ring (35),
    # consecutive evaluation points 0 through 4 have unit differences.
    subsets = 0
    for modulus in (35, 61):
        for indices in combinations(range(5), ORDER):
            for j in indices:
                denominator = 1
                for k in indices:
                    if k != j:
                        denominator *= j-k
                inv = pow(denominator, -1, modulus)
                for x in indices:
                    value = inv
                    for k in indices:
                        if k != j:
                            value = value*(x-k) % modulus
                    assert value == (x == j)
            subsets += 1
    # A small direct enumeration tests all ordered quadruples and a bad modulus.
    for modulus, size, expected in ((5, 5, 5**4), (8, 4, 8**4//4)):
        images = {tuple(polynomial(row, j) % modulus for j in range(size))
                  for row in product(range(modulus), repeat=ORDER)}
        assert len(images) == expected
    assert len({permutation(7, i) for i in range(factorial(7))}) == factorial(7)

    rng = Random(3031)
    checked = ambiguous = comparisons = 0
    for bits, kept in ((16, 8), (128, 64), (521, 64)):
        modulus = 2**bits-3
        for _ in range(5):
            rows = [[rng.randrange(modulus) for _ in range(ORDER)] for side in range(2)]
            for j in range(BLOCKS):
                residues = []
                exact = []
                for row in rows:
                    numerator = sum(a*j**k for k, a in enumerate(row))
                    top = [value >> (bits-kept) for value in row]
                    guess = wrap(top, j, kept)
                    if guess is None:
                        ambiguous += 1
                        assert bits == 16
                        break
                    quotient, coordinate = divmod(numerator, modulus)
                    assert guess == quotient
                    exact.append(coordinate)
                    residues.append((row, guess))
                    checked += 1
                else:
                    # Compare a direct progression with the transposed calculation.
                    for p in (37, 71, 211):
                        x, y = [(polynomial([a % p for a in row], j) - guess*(modulus % p)) % p
                                for row, guess in residues]
                        assert [x, y] == [a % p for a in exact]
                        start, step = (5+42*x) % p, (42*y) % p
                        if step:
                            index = -start*pow(step, -1, p) % p
                            hits = set(range(index, 31, p))
                        else:
                            hits = set() if start else set(range(31))
                        reference = {i for i in range(31)
                                     if (5+42*(exact[0]+i*exact[1])) % p == 0}
                        assert hits == reference
                        comparisons += 31
    assert checked > 6000 and ambiguous > 0
    print('interpolation sets, quotient checks, ambiguous tiny cases, slot checks',
          subsets, checked, ambiguous, comparisons)


def tiled():
    """Replay the same starts across batches, including the final partial one."""
    bits, blocks, width, depth = 128, 10, 127, 64
    modulus = 2**bits-3
    assert all(gcd(modulus, i) == 1 for i in range(1, blocks))
    step, (origin,) = progression(depth, 5, 1)
    rng = Random(937)
    rows = [[rng.randrange(modulus) for _ in range(ORDER)] for side in range(2)]
    leading = [[value >> (bits-TOP) for value in row] for row in rows]
    quotients = [[wrap(top, j, TOP) for top in leading] for j in range(blocks)]
    _, phi = small_weights(1024)
    primes = [p for p in range(8, len(phi)) if phi[p] == p-1]
    occupied = [set() for j in range(blocks)]
    size = 17
    assert len(primes) % size
    for first in range(0, len(primes), size):
        for p in primes[first:first+size]:
            vectors = [[u % p for u in row] for row in rows]
            for j in range(blocks):
                x, y = [(polynomial(coef, j)-q*(modulus % p)) % p
                        for coef, q in zip(vectors, quotients[j])]
                a, b = (origin+step*x) % p, step*y % p
                if b:
                    occupied[j].update(range(-a*pow(b, -1, p) % p, width, p))
                elif a == 0:
                    occupied[j].update(range(width))
    proofs = survivors = 0
    for j in permutation(blocks, rng.getrandbits(64)):
        x, y = [polynomial(row, j) % modulus for row in rows]
        sites = [origin+step*(x+i*y) for i in range(width)]
        reference = {i for i, n in enumerate(sites) if any(n % p == 0 for p in primes)}
        assert reference == occupied[j]
        result = 0
        for i in range(width):
            if i not in occupied[j]:
                survivors += 1
                result ^= i+1
        if result:
            n = sites[result-1]
            assert proof(n, depth) == bool(fmpz(n).is_prime())
            proofs += 1
    print('tiled slots, primes, final batch, survivors, proof comparisons',
          blocks*width, len(primes), len(primes) % size, survivors, proofs)


def prices(levels):
    total = F(0)
    mean = second = calls = arb(0)
    other_mean = other_second = arb(0)
    for prior, level in zip(levels, levels[1:]):
        cost = F(level-prior+6, 600)
        reach = survival(prior)
        calls += reach
        mean += reach*ball(cost)
        second += reach*ball(cost*(cost+2*total))
        total += cost
        leave = reach-survival(level) if level < LIMIT else reach
        other_mean += leave*ball(total)
        other_second += leave*ball(total**2)
    assert mean.overlaps(other_mean) and second.overlaps(other_second)
    return mean, second, calls


def schedules():
    loss = ball(LOSS+DEBIT)+supply()
    budget = ball(calendar(BLOCKS, 3))
    print('budget seconds', float(budget))
    for count in (48, 63, 64, 80, 4242):
        levels = stages(LIMIT, True) if count == 4242 else checkpoints(LIMIT, count)
        mean, second, calls = prices(levels)
        charge = overflow(SLOTS, budget, WIDTH, mean, second, arb(0))
        net = gross(4)-loss-charge
        print('stages, first three levels, expected calls and seconds upper, cost loss, net',
              count, levels[1:4], float(SLOTS*calls), float(SLOTS*mean), float(charge), float(net))
        if count in (64, 80, 4242):
            assert net > arb('.5')


def pi(n):
    """Count primes on the quotient grid by sieving the count of survivors."""
    root = isqrt(n)
    grid = [n//j for j in range(1, root+1)]
    grid.extend(range(grid[-1]-1, 0, -1))
    count = {h: h-1 for h in grid}
    for p in range(2, root+1):
        small = count[p-1]
        if count[p] == small:
            continue
        for h in grid:
            if h < p*p:
                break
            count[h] -= count[h//p]-small
    return count[n]


def pilot_projection():
    before = pi(2**WHEEL_BITS)
    after = pi(2**32)
    assert (before, after) == (82025, 203280221)
    primes = after-before
    batches = (primes+65535)//65536
    split_time = F('6.513796')
    apply_time = F('1.501733')
    projected = batches*(split_time+apply_time)
    budget = SLOTS*F(3, 100)
    print('prime count, batches, projected CPU seconds, ms/slot, headroom',
          primes, batches, float(projected), float(projected*1000/SLOTS), float(budget/projected))
    print('per-batch ceilings, µs per prime for 300 blocks and per line',
          float(budget/batches), float(budget*10**6/primes), float(budget*10**6/(primes*BLOCKS)))
    assert projected*11 < budget
    # The single representative sample is extrapolated linearly here.
    baseline = 2*BLOCKS*primes*F('7.86497')/10**6
    print('unshared projection at faster sampled tree rate, seconds', float(baseline))
    assert baseline > budget

    t = arb(2)**52
    # Rosser and Schoenfeld, Corollary 1, for t >= 17.
    lower = t/t.log()-after
    seconds = lower*BLOCKS*52/(8*320*10**9)
    second_cap = SLOTS*F(26, 600)
    pooled = budget+second_cap+F(SLOTS, 1000)+10800+120+F(BLOCKS-1, 4)
    assert seconds*(BLOCKS-7)/BLOCKS > ball(pooled)
    low, high = interval(32)
    variance = WIDTH*(high*(1-low)+(WIDTH-1)*arb(2)**-351)
    empty = variance/(WIDTH*low)**2
    tail = comb(BLOCKS, 4)*empty**4/comb(8, 4)
    assert tail < arb('6e-13')
    print('empty-line upper, eight empty lines upper, 293-line seconds',
          float(empty), float(tail), float(seconds*(BLOCKS-7)/BLOCKS))
    print('pooled two-stage ceiling with setup and overheads', float(pooled))
    print('second stage maximum allowance, explicit 52-bit starts transfer lower',
          float(second_cap), float(seconds))
    root_time = arb('30.99268')/10**6
    print('root allowance ns, median-rate projection years and ratio to second cap',
          float(ball(second_cap)*10**9/lower), float(lower*root_time/(365*86400)),
          float(lower*root_time/ball(second_cap)))
    print('second allowance at expected occupancy upper',
          float(SLOTS*survival(32)*arb(26)/600))


if __name__ == '__main__':
    miniature()
    tiled()
    with ctx.workprec(180):
        schedules()
        pilot_projection()
