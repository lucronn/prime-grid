"""Early-stage occupancy, unequal-cutoff pairs and high-cutoff block visits."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb, factorial, prod

from flint import arb, ctx

from prime_norm_window_sampler import PRIMARY, REPLAY, SQUARE
from prime_norm_window_sampler_bulk import LEVEL_BITS, START_BITS, WHEEL_BITS
from prime_norm_window_sampler_service import WIDTH, probability
from prime_norm_window_sampler_smooth import effective, integrals
from prime_norm_window_sampler_stages import FIXED, ball, overflow, stages
from prime_norm_window_sampler_walk import STEP_BUDGET, WORDS, multiply

BLOCKS = 300
SLOTS = WIDTH*BLOCKS
LIMIT = 72_000_000
EARLY = 1_000_000
V_MIN = '.04049846092781'
V_MAX = '.04049846092782'


def constants():
    two = arb(2)
    a = EARLY*two.log()
    product_upper = arb(V_MAX)*arb.const_euler().exp()*(a+1/(2*a))
    assert product_upper.log() < 11
    endpoint = two**(200*EARLY+39-START_BITS)
    assert endpoint+arb(22)**200/factorial(200) < two**-352
    # A triple of slots through EARLY and up to 4096 slots through 80.
    assert two**(200*(EARLY+2)+2-START_BITS)+arb(33)**200/factorial(200) < two**-220
    b = 80*two.log()
    assert (arb(V_MAX)*arb.const_euler().exp()*(b+1/(2*b))).log() < 2
    assert two**((80+12)*65536+2-START_BITS)+(arb(1).exp()/8)**65536 < two**-65536
    assert WIDTH < 2**WHEEL_BITS and WIDTH*2**24 < 2**39
    # The moving smooth limit R=z^4 starts at h=10^6.
    delta = 2/a**2
    assert arb(4).log()+delta < 2
    repeated = 2*(4*a+1)*two**-EARLY
    harmonic = (1/a+2*delta)*arb(8)/3
    replacement = 5*(4*a+1)*delta
    assert repeated+harmonic+replacement < arb('.0001')
    print('prime reciprocal cap, moving smooth error, middle coefficient',
          float(product_upper.log()), float(repeated+harmonic+replacement),
          float(middle_constant()))


def interval(h):
    """Single-slot bounds, also valid given another surviving or prime slot."""
    assert WHEEL_BITS <= h <= EARLY
    if h == WHEEL_BITS:
        return arb(1), arb(1)
    a = h*arb(2).log()
    gamma = arb.const_euler().exp()
    error = arb(2)**-352
    lower = 1/(arb(V_MAX)*gamma*(a+1/(2*a)))-error
    upper = 1/(arb(V_MIN)*gamma*(a-1/(2*a)))+error
    return lower, upper


@cache
def middle_constant():
    slope = arb(4)
    offset = arb(1)
    for j, (i_term, j_term) in enumerate(integrals(arb(4)), 1):
        slope += (-1)**j*i_term
        offset += (-1)**j*j_term
    assert arb.const_euler()*offset > arb('.0001')
    return (1+arb(2)**-122)/(arb(V_MIN)*slope*arb(2).log())


@cache
def survival(h):
    """Upper envelope over earlier cutoffs, including the crossover points."""
    assert WHEEL_BITS <= h <= LIMIT
    if h <= EARLY:
        return interval(h)[1]
    if 4*h <= LEVEL_BITS:
        return min(survival(EARLY), middle_constant()/h)
    mass = effective(h)*arb(2).log()
    return min(survival(LEVEL_BITS//4), (1+arb(2)**-122)/(arb(V_MIN)*mass))


def early_rows():
    lam = arb(WORDS-1)/2**64
    for h in (20, 32, 52, 80, 116, EARLY):
        low, high = interval(h)
        variance = high*(1-low)+(WIDTH-1)*arb(2)**-351
        if h == WHEEL_BITS:
            variance = arb(0)
        print('level, rate range, mean/line range, SD caps per line and walk',
              h, *map(float, (low, high, WIDTH*low, WIDTH*high, (WIDTH*variance).sqrt(),
                              (SLOTS*variance*(1+lam)/(1-lam)).sqrt())))


def early_caps():
    """A one-in-a-million upper tail on each line using fixed slot moments."""
    for h, r in ((32, 1100), (52, 700), (80, 512)):
        rate = interval(h)[1]
        moment = comb(WIDTH, r)*(rate**r+arb(2)**-65536)
        low, high = r, WIDTH+1
        while low+1 < high:
            k = (low+high)//2
            if moment*10**6 < comb(k, r):
                high = k
            else:
                low = k
        assert moment*10**6 < comb(high, r)
        print('h, order, line cap, overflow', h, r, low, float(moment/comb(high, r)))


def visit_cap(q, order, lam, debit):
    """Upper count at failure probability debit for blocks with any live slot."""
    # Any k visits give at least binom(k,r) r-subsets of visiting blocks.
    k = BLOCKS+1
    for r in range(1, order+1):
        if r >= k:
            break
        moment = comb(BLOCKS, r)*q*(q+lam)**(r-1)
        while k > r and moment < debit*comb(k-1, r):
            k -= 1
    return k-1


def eighth_cap(q, debit):
    """Dominate by 8-wise Bernoullis of rate q and use centered moments."""
    center = int((BLOCKS*q).floor().unique_fmpz())
    mass = (1-q)**BLOCKS
    moment = arb(0)
    for i in range(BLOCKS+1):
        moment += mass*(i-center)**8
        mass *= (BLOCKS-i)*q/((i+1)*(1-q))
    k = BLOCKS+1
    while k-1 > center and moment < debit*(k-1-center)**8:
        k -= 1
    return k-1


def visits():
    lam = arb(WORDS-1)/2**64
    for h in (EARLY, 5_000_000, 32_000_000, 52_000_000, 71_978_272):
        debit = arb('.001')
        q = WIDTH*survival(h)
        if h == EARLY:
            low, high = interval(h)
            q -= comb(WIDTH, 2)*(low**2-arb(2)**-351)
            q += comb(WIDTH, 3)*(high**3+arb(2)**-220)
        assert q < 1
        # Pairwise independence also gives a direct Cantelli upper tail.
        k = BLOCKS+1
        variance = BLOCKS*q*(1-q)
        while k-1 > BLOCKS*q and variance < debit*(variance+(k-1-BLOCKS*q)**2):
            k -= 1
        eighth = min(eighth_cap(q, debit), visit_cap(q, 8, arb(0), debit))
        print('h, expected slots / blocks, 99.9% caps pairwise / 8-wise / iid / walk',
              h, float(SLOTS*survival(h)), float(BLOCKS*q), k-1, eighth,
              visit_cap(q, BLOCKS, arb(0), debit), visit_cap(q, BLOCKS, lam, debit))


@cache
def price_law(reuse):
    """Use exit masses on the upper survival envelope to price both moments."""
    levels = stages(LIMIT, reuse)
    first = [arb(0), arb(0)]
    second = [arb(0), arb(0), arb(0)]
    spent = 0
    for stage, (previous, current) in enumerate(zip(levels, levels[1:]), 1):
        exit_mass = survival(previous)-(survival(current) if current < LIMIT else 0)
        assert exit_mass >= 0
        spent += current-previous if reuse else current
        fixed, variable = ball(stage*FIXED), arb(spent)/LIMIT
        first[0] += exit_mass*fixed
        first[1] += exit_mass*variable
        second[0] += exit_mass*fixed**2
        second[1] += exit_mass*2*fixed*variable
        second[2] += exit_mass*variable**2
    return first, second


def schedule(reuse, lam, extra_loss, input_time=120, transition=STEP_BUDGET):
    """The same charge envelope is used to isolate the effect of the new rates."""
    seconds = 290*86400-10800-input_time-F(SLOTS, 1000)-(BLOCKS-1)*transition
    seconds -= (3*PRIMARY+REPLAY)*SQUARE
    before = probability(LIMIT, BLOCKS, 3, lam)-extra_loss
    first, second = price_law(reuse)

    def net(price):
        mean = first[0]+price*first[1]
        square = second[0]+price*(second[1]+price*second[2])
        return before-overflow(SLOTS, ball(seconds), WIDTH, mean, square, lam)

    low, high = 0, int(seconds)
    assert net(low) > arb('.5') > net(high)
    while high-low > 1:
        middle = (low+high)//2
        if net(middle) > arb('.5'):
            low = middle
        else:
            high = middle
    assert net(low) > arb('.5') > net(high)
    chosen = 120000 if reuse else 50000
    return low, net(low), net(high), net(chosen)


def prices():
    for reuse in (False, True):
        first, _ = price_law(reuse)
        chosen = 120000 if reuse else 50000
        print('reuse, calls cap, normalized work cap, expected seconds cap',
              reuse, float(SLOTS*first[0]/ball(FIXED)), float(SLOTS*first[1]),
              float(SLOTS*(first[0]+chosen*first[1])))
        for kind, lam, debit in (('walk', arb(WORDS-1)/2**64, arb(0)),
                                 ('iid', arb(0), arb(0)),
                                 ('limited', arb(0), arb('.001'))):
            price, passed, failed, net = schedule(reuse, lam, debit)
            print(kind, 'price, crossing, next, chosen net',
                  price, *map(float, (passed, failed, net)))


def miniature():
    # Unequal levels on complete and clipped affine intervals.
    checks = 0
    levels = [(5,), (5, 7)]
    for side in (35, 61):
        lines = [[1+6*(x+i*y) for i in range(4)]
                 for x, y in product(range(side), repeat=2)]
        for i, j in product(range(4), repeat=2):
            if i == j:
                continue
            for first, second in product(levels, repeat=2):
                valid = [row for row in lines if all(row[i] % p for p in first)]
                hits = sum(all(row[j] % p for p in second) for row in valid)
                expected = prod(F(p-1, p) for p in second)
                if side == 35:
                    assert hits == len(valid)*expected
                assert abs(hits-len(valid)*expected) <= 4*side*2**len(second)
                checks += 1
    for p in (5, 7, 11, 13):
        for r in range(1, p+1):
            clean = sum(all((x+i*y) % p for i in range(r))
                        for x, y in product(range(p), repeat=2))
            assert clean == (p-1)*(p-r+1)
            assert F(clean, p*p) <= F(p-1, p)**r
    # Count visits for a stationary walk on F_4^2, checking every factorial moment.
    steps = Counter(b+4*multiply(a, b, 7) for a, b in product(range(4), repeat=2))
    assert max(abs(sum(c*(-1)**((j & d).bit_count()) for d, c in steps.items()))
               for j in range(1, 16)) == 4
    capacity_checks = 0
    for live in ((0,), (2, 6, 10), (1, 2, 3, 5, 9, 13)):
        q = F(len(live), 16)
        dist = Counter((x, int(x in live)) for x in range(16))
        for n in range(1, 9):
            for r in range(1, n+1):
                moment = sum(c*comb(k, r) for (_, k), c in dist.items())
                assert F(moment, 16**n) <= comb(n, r)*q*(q+F(1, 4))**(r-1)
                capacity_checks += 1
            following = Counter()
            for (x, k), count in dist.items():
                for step, mult in steps.items():
                    y = x ^ step
                    following[y, k+int(y in live)] += count*mult
            dist = following
    print('unequal-level conditional checks, walk factorial moments', checks, capacity_checks)


if __name__ == '__main__':
    with ctx.workprec(180):
        miniature()
        constants()
        early_rows()
        early_caps()
        visits()
        prices()
