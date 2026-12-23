"""A two-slot Selberg bound and the singleton contrast needed at one lag."""

from fractions import Fraction as F
from itertools import product

from quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice import (
    B, HEIGHT, LEVEL, LOSS, M, R, RATES, SIZES, U, step,
)


def tiny(primes, radii):
    local = wheels = wrong = 0
    for p in primes:
        for h in range(p):
            alive = sum((x*x-2*y*y) % p != 0 and ((x+h)**2-2*y*y) % p != 0
                        for x, y in product(range(p), repeat=2))
            assert alive == (p-1 if h == 0 else p-2)**2
            wrong += alive != (p-2)**2
            local += 1
    for radius, mul in product(radii, range(1, 5)):
        slots = [i for i in range(-radius, radius+1) if mul*i % 5 in (0, 1, 4)]
        table = {}
        density = F(1)
        for p in primes:
            r = next(j for j in range(p) if j*j % p == 2)
            density *= F(p-2, p)
            table[p] = []
            for h in range(p):
                alive = sum((x*x-2) % p != 0 and ((x+h)**2-2) % p != 0 for x in range(p))
                expected = p-4+2*(h == 0)+int((h-2*r) % p == 0)+int((h+2*r) % p == 0)
                assert alive == expected
                table[p].append(F(alive, p))
        terms = {}
        for h in range(-2*radius, 2*radius+1):
            weight = F(1)
            for p in primes:
                weight *= table[p][h % p]
            terms[h] = weight
        for i in slots:
            assert sum(terms[i-j] for j in slots) <= len(slots)*density**2+3
            wheels += 1
    print("Local pairs, frozen-window sums, missing coincidence errors", local, wheels, wrong)


def model(lag):
    count = SIZES[lag]
    mean = F(36999*count, 10000*HEIGHT)/F(693147181, 10**9)
    rate = F(37003, 10000*99999999)/F(2302585092, 10**9)
    pair = rate**2*(count**2+3*count/F(665848, 10**7)**2)*(1+F(3, 10**12))
    return mean, pair


def pair_bound():
    area = M+U-2*(2*B+384)-2
    divisors = (2*R+14)//20
    mixed = 6+F(2*LEVEL+575*27+26+divisors-area, 2)
    constant = 5+2*LEVEL+23*27-area
    axis = 5+24*27+U+1-area
    assert max(mixed, constant, axis)+2 < -180000
    assert 2*23726566 < B**2
    # exp(7/5 * 2.77) < 50 by a positive series with a geometric tail.
    x = F(7, 5)*F(277, 100)
    total = term = F(1)
    for i in range(1, 20):
        term *= x/i
        total += term
    assert total+term*x/(20-x) < 50
    gamma = F(6232, 10000)*F(6931, 10000)/2
    inflate = 1+F(1, 1 << 256)
    single = inflate*F(1154, 1000)/(gamma*(LEVEL-20))
    pair = inflate*2*(F(1154, 1000)/(gamma*(LEVEL-40)*(1-F(1, B))))**2
    print("Mixed, constant and axis exponents", mixed, constant, axis)
    for lag, size in SIZES.items():
        first_upper = size*single+F(1, 1 << 256)
        pair_upper = (size**2+7500*size)*pair+F(1, 1 << 256)
        mean, estimated = model(lag)
        assert pair_upper > mean and first_upper > mean
        assert size*(size-1) > 95*10**12*pair_upper
        print("Lag, mean and pair uppers, nominal pair, ratio",
              lag, float(first_upper), float(pair_upper), float(estimated), float(pair_upper/estimated))


def schedule(seven, common, discount=F(1, 20), inflation=F(1, 20), contrast=None):
    # Traverse from the default group back to the first.
    lags = ([21]*5 if seven else [21]*8) if common else (
        [20, 20, 21, 21, 22, 22] if seven else [20, 20]+[21]*7)
    short = 2 if common else 3
    available = 25 if seven else 28
    value = ratio = F(0)
    for j, lag in enumerate(lags):
        rate = F(40, 49) if j < short else F(1)
        assert min(len(lags)-j, len(lags)-1)+lag+int(rate == 1) <= available
        mean, pair = model(lag)
        p = (1-discount)*mean-(1+inflation)*pair if contrast is None else contrast
        charge = F(LOSS[lag], 10**9)*F(39, 36)**16*F(288, 13400)*F(10023, 10000)
        if rate < 1:
            charge *= F(22, 21)
        charge += F(1, 1 << 490)
        ratio = max(ratio, value/(rate-value))
        assert 2*value <= rate
        updated = value+(rate-value)*(p-RATES[seven]*SIZES[lag])-charge
        if contrast is None and discount == inflation == F(1, 20):
            assert updated == step(value, lag, rate, RATES[seven], 36, 13400)
        value = updated
    return value-F(2, 1000)-F(1, 1 << 256), ratio


def sensitivity():
    for seven in (False, True):
        joint = F(9093 if seven else 6534, 100000)
        extra = F(20498 if seven else 13581, 100000)
        # Intervals bracket the sensitivity of this lower-bound calculation.
        for x, both in ((joint, True), (extra, False)):
            low = schedule(seven, False, x if both else F(1, 20), x)[0]
            high_x = x+F(1, 100000)
            high = schedule(seven, False, high_x if both else F(1, 20), high_x)[0]
            assert high < F(1, 2) < low
        base, _ = schedule(seven, False)
        shared, _ = schedule(seven, True)
        threshold = F(161214 if seven else 160122, 10**6)
        assert schedule(seven, True, contrast=threshold-F(1, 10**6))[0] < F(1, 2)
        assert schedule(seven, True, contrast=threshold)[0] > F(1, 2)
        common, ratio = schedule(seven, True, contrast=F(16125, 100000))
        assert ratio < F(86, 100) and common > F(1, 2)
        print("Strike seven, mixed, joint and pair tolerances, one lag, common, ratio",
              seven, float(base), float(joint), float(extra), float(shared), float(common), float(ratio))
    mean, pair = model(21)
    assert F(19, 20)*mean-F(21, 20)*pair > F(16184, 100000)


if __name__ == "__main__":
    tiny((7, 17, 23), (9, 15))
    tiny((31, 41, 47), (26, 36))
    pair_bound()
    sensitivity()
