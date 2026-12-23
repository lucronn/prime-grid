"""Two CRT wheels, prime-first probabilities and adaptive binary calendars."""

from fractions import Fraction as F
from itertools import product
from math import ceil, factorial, isqrt, prod

from prime_norm_window_period_design import balanced


R = 166096404
H = 2*R+1
A_EXP = 110730965
G = 221461824
W = G-1
Z = (W-R)//2-200
PAIR = F(ceil(F(H*H, 2*R*Z)*10**8), 10**8)
SCALE = 10**24
RANK_CAP = 2**18
TOTAL = 2**23
EPS = F(1, 10**6)
EXECUTION = F(2002, 10**6)
OTHER = F(1, 2**60)+F(1, 2**260)+F(1, 2**80)
PRODUCTS = G//2+150004
PRIMARY = 1+(H-2)*F(66899224, 10**10)+F(2*PRODUCTS, 1000)
REPLAY = PRIMARY+F(PRODUCTS, 1000)
PREP = 4700
LOW_LOG, HIGH_LOG = F(693147180559945, 10**15), F(693147180559946, 10**15)


def extra_primes():
    """Only the added interval, in blocks of at most 524,288 odd numbers."""
    end = 105250000
    limit = isqrt(end)
    flags = bytearray([1])*(limit+1)
    for p in range(2, isqrt(limit)+1):
        if flags[p]:
            flags[p*p::p] = bytes((limit-p*p)//p+1)
    divisors = [p for p in range(3, limit+1) if flags[p]]
    for start in range(2**25, end, 2**20):
        size = min(end-start, 2**20)//2
        block = bytearray([1])*size
        for p in divisors:
            first = (-(start+1)*((p+1)//2)) % p
            block[first::p] = bytes((size-1-first)//p+1)
        for j, prime in enumerate(block):
            if prime:
                yield start+2*j+1


def rates():
    lo = 1/(F(3240017180909, 10**14)*H*HIGH_LOG)
    hi = 1/(F(3240017066179, 10**14)*H*LOW_LOG)
    mass = count = 0
    for p in extra_primes():
        mass += 2**56//p
        count += 1
    assert count+2063687 == 6046252
    x = F(mass, 2**56)
    y = F(mass+count, 2**56)*(1+F(1, 2**25))
    assert x < y < F(1, 10)
    low_ratio = sum(x**i/factorial(i) for i in range(9))
    high_ratio = sum(y**i/factorial(i) for i in range(9))+2*y**9/factorial(9)
    print("added primes, reciprocal numerator at 2^56", count, mass)
    for wheel, left, right in ((2**25, lo, hi), (105250000, lo*low_ratio, hi*high_ratio)):
        base = 10**17
        lower = F(left*base//1, base)
        upper = F(ceil(right*base), base)
        assert F(1, 2**23) < lower <= left < right <= upper
        assert upper*H*HIGH_LOG/3 < 12
        assert 2*PAIR*RANK_CAP*upper < 1-EPS
        print("wheel, nominal rate endpoints x1e17", wheel, lower*base, upper*base)
        yield lower, upper


def odd(n, rate):
    return (1-EPS)*n*rate-PAIR*n*(n-1)*rate**2


def calendar(count, slots):
    gross = 31557600-75*86400-1-PRIMARY-REPLAY-slots*F(10003, 10**7)
    left = gross-PREP*count
    assert left > 0
    print("slots, bytes, before setup, remaining, per reply", slots,
          count*((G+86+7)//8), float(gross), float(left), float(left/23))


def dyadic(lower, upper):
    for level in range(13, 19):
        n = 2**level
        depth = 23-level
        hit = odd(n, lower)
        assert F(1, 1000) < hit < F(1, 40)
        # The smallest possible improvement in gross success from one more start.
        assert hit*(1-2*hit)**(2**depth) > n*upper/2**23

        def net(count):
            failure = prod((1+(1-2*hit)**m)/2 for m in balanced(count, depth))
            return 1-failure-EXECUTION-OTHER-count*n*upper/2**23

        high = 2**depth
        full = net(high)
        if full < F(1, 2):
            print("dyadic miss", n, full*10**12//1)
            continue
        low = depth+1
        while high-low > 1:
            mid = (low+high)//2
            if net(mid) >= F(1, 2):
                high = mid
            else:
                low = mid
        assert net(low) < F(1, 2) <= net(high)
        print("dyadic ranks, starts, previous, net, full x1e12", n, high,
              net(low)*10**12//1, net(high)*10**12//1, full*10**12//1)
        calendar(high, n*high)
        if level == 17:
            print("path", balanced(high, depth), "q", float(hit))
            calendar(64, TOTAL)


def group(cap, count, rate, rank_cap):
    if not count:
        return 0, F(1)
    size = min(cap, rank_cap*count)
    length, extra = divmod(size, count)
    bias = (1-2*odd(length, rate))**(count-extra)
    if extra:
        bias *= (1-2*odd(length+1, rate))**extra
    return size, (1+bias)/2


def extend(states, choices, limit, destination):
    for old, (old_low, old_high, positions, path) in states.items():
        for added, (size, lo, hi) in enumerate(choices[:limit+1-old]):
            total = old+added
            low = old_low*lo//SCALE
            high = (old_high*hi+SCALE-1)//SCALE
            prev = destination.get(total)
            if prev is None or high < prev[1]:
                destination[total] = (min(low, prev[0]) if prev else low, high,
                                      positions+size, path+(added,))
            elif low < prev[0]:
                destination[total] = (low, *prev[1:])
    return destination


def best_groups(depth, limit, rate, rank_cap):
    """Enclose the minimum failure, allowing a fallback at every depth."""
    coeff = PAIR*rate**2
    slope = (1-EPS)*rate+coeff
    assert coeff*(1-2*odd(rank_cap, rate)) > slope**2
    states = {0: (SCALE, SCALE, 0, ())}
    terminals = {}
    for level in range(depth, -1, -1):
        cap = 2**level
        choices = []
        for count in range(min(cap, limit)+1):
            size, prob = group(cap, count, rate, rank_cap)
            choices.append((size, prob*SCALE//1, ceil(prob*SCALE)))
        if level < depth:
            states = extend(states, choices, limit, {})
        extend(states, choices, limit, terminals)
    return terminals


def unequal(lower, upper):
    plans = best_groups(23, 64, lower, RANK_CAP)
    previous = F(0)
    for count, (lo, hi, slots, path) in sorted(plans.items()):
        assert 0 <= hi-lo < 100
        gross = 1-F(lo, SCALE)-EXECUTION
        net = 1-F(hi, SCALE)-EXECUTION-OTHER-slots*upper/2**23
        if net >= F(1, 2):
            assert previous < F(1, 2)
            print("unequal minimum, earlier ceiling, net x1e12", count,
                  ceil(previous*10**12), net*10**12//1)
            print("path", path)
            calendar(count, slots)
            break
        previous = max(previous, gross)
    else:
        raise AssertionError("no passing allocation")
    _, hi, slots, path = plans[48]
    net = 1-F(hi, SCALE)-EXECUTION-OTHER-slots*upper/2**23
    assert net > F(1, 2)
    print("margin at 48", path, net*10**12//1)
    calendar(48, slots)


def small_controls():
    rate = F(1, 500)
    for depth in (2, 3):
        plans = best_groups(depth, 4, rate, 3)
        for count in range(1, 5):
            best = F(1)
            for sizes in product(range(1, 4), repeat=count):
                for terminal in range(depth+1):
                    caps = [2**(depth-j-1) for j in range(terminal)]+[2**(depth-terminal)]
                    for groups in product(range(terminal+1), repeat=count):
                        used = [0]*(terminal+1)
                        for n, j in zip(sizes, groups):
                            used[j] += n
                        if any(x > c for x, c in zip(used, caps)):
                            continue
                        bias = [F(1)]*(terminal+1)
                        for n, j in zip(sizes, groups):
                            bias[j] *= 1-2*odd(n, rate)
                        best = min(best, prod((1+b)/2 for b in bias))
            lo, hi = plans[count][:2]
            assert lo <= best*SCALE <= hi
    masks = wrong = 0
    for period in (32, 64, 128):
        for origin in (0, 1, period-1, 2*period+3):
            for stride in (3, 5, 15):
                inv = pow(stride, -1, period)
                for size in (1, 2, 4, 8):
                    for first in range(9-size):
                        mask = period-1-2*(size-1)
                        for f in range(-period, 2*period):
                            actual = (period-1-((f-origin)*inv-2*first) % period) & mask == mask
                            wanted = (f-origin)*inv % period in range(2*first, 2*(first+size), 2)
                            broken = (period-1-((f+origin)*inv-2*first) % period) & mask == mask
                            assert actual == wanted
                            masks += 1
                            wrong += broken != wanted
    assert wrong
    print("small optimizer cases, masks, wrong sign", 8, masks, wrong)


def physical():
    assert PAIR > F(H**2, 2*R*Z)+F(1, 2**200)
    assert A_EXP+5+2*Z < R and R+32+2*Z-W <= -368
    assert 151846100+6 <= 151846106 and 35 < 2**6
    assert 151846106+18+4 < G
    assert A_EXP+151846106+18 < 2*R-60
    assert 2*R-12092340 > A_EXP+151846106+18
    assert 12*F(240, 385)*(1+F(1, 2**80)) < F(15, 2)
    assert (F(15, 2)*TOTAL+1024)/2**86 < F(1, 2**60)
    assert 2*150000**2 > G*HIGH_LOG*(260+23+5)
    print("z, pair, small products, primary, replay", Z, float(PAIR), PRODUCTS,
          float(PRIMARY), float(REPLAY))
    for lower, upper in rates():
        dyadic(lower, upper)
        unequal(lower, upper)


if __name__ == "__main__":
    small_controls()
    physical()
