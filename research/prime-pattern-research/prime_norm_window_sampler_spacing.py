"""Short deterministic screen schedules with deadlines by proof rank."""

from fractions import Fraction as F
from itertools import product
from math import comb, prod

from flint import arb, ctx

from prime_norm_prefix import H, LOSS
from prime_norm_window_sampler import PRIMARY, REPLAY, SQUARE, prime_density
from prime_norm_window_sampler_log import DEBIT
from prime_norm_window_sampler_service import BINS, WIDTH, probability
from prime_norm_window_sampler_smooth import effective
from prime_norm_window_sampler_stages import ball, overflow, survival
from prime_norm_window_sampler_walk import STEP_BUDGET, WORDS

PLANS = (
    (72_000_000, 48, (260, 260, 260)),
    (72_000_000, 48, (418, 369, 238)),
    (72_000_000, 21, (368, 312, 191)),
    (72_000_000, 14, (345, 300, 190)),
    (72_000_000, 13, (334, 286, 180)),
    (56_000_000, 32, (390, 350, 231)),
    (48_000_000, 32, (384, 384, 277, 91)),
    (46_000_000, 48, (395, 395, 295, 107)),
    (45_000_000, 72, (400, 400, 305, 114)),
    (44_000_000, 192, (405, 405, 316, 122)),
)


def checkpoints(limit, count):
    """Shoot for a final endpoint with a decreasing ratio, using fixed-point steps."""
    scale = 10**24

    def build(ratio):
        levels = [20, 32]
        x = 32*scale
        for _ in range(2, count+1):
            if ratio <= scale:
                break
            x = x*ratio//scale
            levels.append((x+scale//2)//scale)
            if x >= limit*scale:
                break
            ratio -= (6*scale*scale+x-1)//x
        return levels, x

    lo, hi = scale, 4*scale
    while lo+1 < hi:
        mid = (lo+hi)//2
        if build(mid)[1] >= limit*scale:
            hi = mid
        else:
            lo = mid
    result = build(hi)[0]
    assert len(result) == count+1 and result[-1] == limit
    assert all(x < y for x, y in zip(result, result[1:]))
    return result


def costs(levels):
    full = F(0)
    mean = second = visits = arb(0)
    direct = direct_square = arb(0)
    for x, y in zip(levels, levels[1:]):
        reach = ball(survival(x))
        price = F(y-x+6, 600)
        visits += reach
        mean += reach*ball(price)
        second += reach*ball(price*(price+2*full))
        full += price
        # Independent evaluation by the stage where a position exits.
        leave = reach-ball(survival(y)) if y < levels[-1] else reach
        direct += leave*ball(full)
        direct_square += leave*ball(full*full)
    assert direct.overlaps(mean) and direct_square.overlaps(second)
    return mean, second, ball(full), visits


def calendar(blocks, proofs):
    return (290*86400-10800-120-F(blocks*WIDTH, 1000)-(blocks-1)*STEP_BUDGET
            -(proofs*PRIMARY+REPLAY)*SQUARE)


def rank_law(limits, q, g):
    """The winning rank r needs exactly r-1 prior marked failures."""
    return sum(comb(j-1, r-1)*g*(q-g)**(r-1)*(1-q)**(j-r)
               for r, b in enumerate(limits, 1) for j in range(r, b+1))


def recurrence(limits, q, g):
    state = [0]*len(limits)
    state[0] = 1
    won = 0
    for j in range(1, limits[0]+1):
        following = [0]*len(limits)
        for used, mass in enumerate(state):
            if j <= limits[used]:
                won += mass*g
                following[used] += mass*(1-q)
                if used+1 < len(state):
                    following[used+1] += mass*(q-g)
        state = following
    return won


def prefix_debit(limits, mean, second, lam):
    # If several ranks use one horizon charge only the tightest budget there.
    total = arb(0)
    for b in set(limits):
        rank = max(i for i, h in enumerate(limits, 1) if h == b)
        total += overflow(WIDTH*b, ball(calendar(b, rank)), WIDTH, mean, second, lam)
    return total


def winning_debit(limits, mean, second, full, lam):
    """Charge prefix and own block once for each possible winning slot."""
    p = arb('1.073e-7')
    assert 1/(arb('.04049846092781')*(H-34)*arb(2).log())+arb(2)**-180 < p
    total = arb(0)
    for j in range(1, limits[0]+1):
        rank = max(i for i, h in enumerate(limits, 1) if h >= j)
        cap = ball(calendar(j, rank)*F(BINS-1, BINS))-full
        slots = WIDTH*(j-1)
        slack = cap-slots*mean
        assert slack > 0
        prefix = overflow(slots, cap, WIDTH, mean, second, lam) if slots else arb(0)
        conditional = prefix+(WIDTH-1)*mean/slack
        total += WIDTH*p*conditional
    return total+WIDTH*limits[0]*lam*((BINS+1)*p).sqrt()


def physical(level, count, limits):
    assert tuple(sorted(limits, reverse=True)) == limits
    assert WIDTH*limits[0] <= 2**26
    levels = checkpoints(level, count)
    mean, second, full, visits = costs(levels)
    lam = arb(WORDS-1)/arb(2)**64
    f = (1+arb(2)**-122)/(arb('.04049846092781')*effective(level)*arb(2).log())
    q = WIDTH*f
    g = WIDTH*prime_density(arb('.04049846092782'))*(1-(WIDTH-1)*(1+arb(2)**-20)*f)
    assert 0 < g < q < 1
    coupling = (limits[0]-1)*len(limits)*lam*(q+lam*q.sqrt())
    result = rank_law(limits, q, g)
    assert result.overlaps(recurrence(limits, q, g))
    floor = result-coupling-ball(LOSS+DEBIT)
    if len(set(limits)) == 1:
        assert floor.overlaps(probability(level, limits[0], len(limits), lam))
    broad = floor-prefix_debit(limits, mean, second, lam)
    sharp = floor-winning_debit(limits, mean, second, full, lam)
    print('limit, stages, horizons, initial and final endpoints',
          level, count, limits, levels[:5], levels[-4:])
    print('mean, second, full, visits, floor, prefix net, winning net',
          *map(float, (mean, second, full, visits, floor, broad, sharp)))
    if count == 48 and len(set(limits)) == 1:
        print('all levels', levels)
        print('stage prices',
              *(float(F(y-x+6, 600)) for x, y in zip(levels, levels[1:])))
    if count == 13:
        assert broad < arb('.5') and sharp < arb('.5')
    else:
        assert broad > arb('.5') or sharp > arb('.5')


def mini():
    q, g = F(5, 9), F(2, 9)
    weights = (1-q, q-g, g)
    paths = changes = 0
    for limits in ((5, 4, 3), (6, 6, 6), (7, 5, 4, 4)):
        def accepts(row):
            used = 0
            for j, symbol in enumerate(row, 1):
                if used == len(limits) or j > limits[used]:
                    return False
                if symbol == 2:
                    return True
                used += symbol
            return False

        total = F(0)
        for row in product(range(3), repeat=limits[0]):
            if accepts(row):
                total += prod(weights[x] for x in row)
            else:
                for i, symbol in enumerate(row):
                    if symbol != 1:
                        assert not accepts(row[:i]+(1,)+row[i+1:])
                        changes += 1
            paths += 1
        assert rank_law(limits, q, g) == recurrence(limits, q, g) == total
    # Test the shifted Cantelli inequality on exact rational inputs.
    checks = 0
    for variance, slack, shift in product(range(1, 13), range(1, 17), range(21)):
        conditional = F(variance, variance+max(0, slack-shift)**2)
        initial = F(variance, variance+slack**2)
        assert conditional <= initial+F(shift, slack)
        checks += 1
    print('exhaustive paths, degraded outputs, shifted tails', paths, changes, checks)


if __name__ == '__main__':
    mini()
    with ctx.workprec(180):
        for plan in PLANS:
            physical(*plan)
