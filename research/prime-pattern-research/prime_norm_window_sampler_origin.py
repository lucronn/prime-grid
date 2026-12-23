"""A single integer cubic with simultaneous prime and spurious-mark bounds."""

from fractions import Fraction
from itertools import combinations, product
from math import comb, gcd, prod
from time import process_time

from flint import arb, ctx, fmpz

from prime_norm_prefix import H, LOSS
from prime_norm_window_sampler import PRIMARY, REPLAY, SQUARE
from prime_norm_window_sampler_bulk import LEVEL_BITS, START_BITS, WHEEL_BITS
from prime_norm_window_sampler_log import DEBIT
from prime_norm_window_sampler_panels import progression
from prime_norm_window_sampler_smooth import effective
from prime_norm_window_turns import proof


def evaluate(row, i):
    a, b, c, d = row
    return a+i*(1+b+i*(c+i*d))


def null_direction(fixed):
    coefficients = [1]
    for j in fixed:
        following = [0]*(len(coefficients)+1)
        for i, value in enumerate(coefficients):
            following[i] -= j*value
            following[i+1] += value
        coefficients = following
    return coefficients+[0]*(4-len(coefficients))


def fibers():
    size, width, depth = 5, 6, 7
    box = list(product(range(size), repeat=4))
    step, labels = progression(depth, 5, evaluate(box[-1], width-1)+1)
    primes = [bool(fmpz(n).is_prime()) for n in labels]
    assert primes == [proof(n, depth) for n in labels]
    paths = visits = short = 0
    for count in range(4):
        for fixed in combinations(range(width), count):
            direction = null_direction(fixed)
            covered = set()
            lines = 0
            for point in box:
                if all(0 <= x-v < size for x, v in zip(point, direction)):
                    continue
                lines += 1
                current = point
                length = 0
                while all(0 <= x < size for x in current):
                    assert current not in covered
                    covered.add(current)
                    for i in range(width):
                        gap = prod(i-j for j in fixed)
                        index = evaluate(current, i)
                        assert index-evaluate(point, i) == length*gap
                        if gap:
                            assert gcd(labels[index], step*gap) == 1
                        visits += 1
                    current = tuple(x+v for x, v in zip(current, direction))
                    length += 1
                short += length == 1
            assert len(covered) == size**4
            assert lines <= size**3*prod(1+j for j in fixed)
            paths += lines
    print("labels, primes, fibers, singletons, checks",
          len(primes), sum(primes), paths, short, visits)


def selector():
    cases = equalities = 0
    for a, f in product(range(30), repeat=2):
        k = min(4, a+f)
        lost = Fraction(comb(f, k), comb(a+f, k))
        presence = sum((-1)**(j+1)*comb(a, j) for j in range(1, 5))
        lower = presence-Fraction(a*f*(f-1), 60)
        assert 1-lost >= lower
        equalities += a > 0 and f >= 4 and 1-lost == lower
        cases += 1
    assert equalities == 2
    print("count checks, positive-error ties", cases, equalities)


def supply(width, level):
    assert width <= 2**24 and level >= 2**24
    two = arb(2)
    epsilon = two**-120
    log_two = two.log()
    assert 3+110_730_949+2**21+START_BITS+75 < H-30
    assert H//2+30+72-START_BITS < -120
    assert 2*LEVEL_BITS-START_BITS+48+28 < -120
    assert 1+2*LEVEL_BITS*log_two < 2**28
    wheel = arb(2)**WHEEL_BITS
    correction = (1+1/wheel)**3
    lo = 1/(arb(".04049846092782")*H*log_two)
    hi = correction/(arb(".04049846092781")*(H-34)*log_two)
    false = correction/(arb(".04049846092781")*effective(level)*log_two)-lo
    assert 0 < lo < hi < false < arb(".001")
    presence = sum(comb(width, j)*((-1)**(j+1)*(lo if j%2 else hi)**j-2*epsilon)
                   for j in range(1, 5))
    missed = width*(width-1)*(width-2)*(hi*false**2+4*epsilon)/60
    debit = LOSS+DEBIT+Fraction(4*width, 2**128)
    net = presence-missed-arb(debit.numerator)/debit.denominator
    remaining = 290*86400-10_800-120-Fraction(width, 1000)-(4*PRIMARY+REPLAY)*SQUARE
    print("width, level, presence, misses, net, seconds, seconds/slot",
          width, level, *map(float, (presence, missed, net, remaining, remaining/width)))
    assert net > arb(".50")
    primes_through_52 = two**52/(52*log_two)-203_280_221
    print("maximum ns per prime through 52, all costs pooled",
          float(10**9*int(remaining+1)/primes_through_52))


def sample():
    """Time only small forward differences on one synthetic modulus."""
    modulus, width = 4_294_967_291, 65_536
    row = (212, 975_342, 2_023_512_888, 914_655_221)
    a, b, c, d = row
    first, second, third = 1+b+c+d, 2*c+6*d, 6*d
    start = process_time()
    sequence = []
    for _ in range(width):
        sequence.append(a)
        a = (a+first) % modulus
        first = (first+second) % modulus
        second = (second+third) % modulus
    elapsed = process_time()-start
    assert sequence == [evaluate(row, i) % modulus for i in range(width)]
    print("dummy reductions, CPU s", width, elapsed)


if __name__ == "__main__":
    with ctx.workprec(180):
        for parameters in ((2**23, 57_000_000), (7_500_000, 72_000_000),
                           (7_200_000, LEVEL_BITS)):
            supply(*parameters)
    print("tape bytes", (4*START_BITS+4*128)//8)
    selector()
    fibers()
    sample()
