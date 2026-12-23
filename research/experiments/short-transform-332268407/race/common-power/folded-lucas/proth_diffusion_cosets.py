"""Best possible denoising of a hidden square coset from small projections."""

from math import gcd
from time import process_time

from flint import ctx, fmpz


def primitive(p):
    factors = [int(q) for q, _ in fmpz(p-1).factor()]
    for x in range(2, p):
        if all(pow(x, (p-1)//q, p) != 1 for q in factors):
            return x
    raise ValueError("expected a prime")


def accuracy(histogram, order):
    # Histogram stores the difference in counts between equal-size classes.
    return 0.5+sum(map(abs, histogram))/(4*order)


def experiment(m, k, t=3):
    p = 1+(k << m)
    assert fmpz(p).is_prime() and p % 24 == 17 and 0 < t < m
    order = (p-1) >> (t+1)
    multiplier = pow(primitive(p), 1 << (t+1), p)
    twist = pow(3, 1 << t, p)
    assert pow(twist, order, p) == p-1 and pow(multiplier, order, p) == 1
    # Exhaust the two supports simultaneously without discrete log tables.
    low, high, odd = [0]*256, [0]*256, [0]*255
    point = 1
    for _ in range(order):
        other = point*twist % p
        low[point % 256] += 1
        low[other % 256] -= 1
        high[256*point//p] += 1
        high[256*other//p] -= 1
        odd[point % 255] += 1
        odd[other % 255] -= 1
        point = point*multiplier % p
    assert point == 1
    if t == 3 and p % 256 == 1:
        # 2 is a square, hence multiplication by 256 preserves both cosets.
        assert all(high[j] == low[-j] for j in range(256))
    if order <= 4096:
        # Cross-check both histograms via every possible seed.
        direct = [0]*256
        for seed in range(1, p):
            a = pow(seed, 1 << (t+1), p)
            b = pow(3*seed*seed, 1 << t, p)
            direct[a % 256] += 1
            direct[b % 256] -= 1
        assert direct == [x << (t+1) for x in low]
    print("Prime, order, best accuracy low/high/mod255", p, order,
          *(round(accuracy(h, order), 8) for h in (low, high, odd)))


def product_control():
    # A small CRT product. The low-order component does not change law.
    p, q, t = 257, 23, 3
    assert gcd(p, q) == 1
    n = p*q
    arms = [{}, {}]
    for z in range(n):
        if gcd(n, z) != 1:
            continue
        for arm in (0, 1):
            y = pow((3**arm)*z*z, 1 << t, n)
            arms[arm][y] = arms[arm].get(y, 0)+1
    assert arms[0].keys().isdisjoint(arms[1])
    for arm in arms:
        assert len(arm) == 16*11 and set(arm.values()) == {32}
    assert {x % q for x in arms[0]} == {x % q for x in arms[1]}
    # A decision tree may choose the second bit based on the first.
    def observations(arm):
        counts = [0]*4
        for y, count in arm.items():
            first = (y >> 3) & 1
            second = (y >> (1+first*8)) & 1
            counts[2*first+second] += count
        return counts
    first, second = map(observations, arms)
    print("Small CRT counts", first, second)


def bound():
    m, labels, width, t = 332_192_807, 9_306_307, 61, 4096
    assert labels*(m+30) < 1 << 52
    # W < 2^82 per bit. Leaves cost at most 2^61 with a 1/2 TV factor.
    exponent = width-1+82*width+t+2+24-m/2
    assert exponent < -166_087_219
    print("Upper bound on log2 TV from changing prime coordinates", exponent)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    product_control()
    for m, k in ((13, 5), (15, 2), (17, 44), (21, 11)):
        experiment(m, k)
    bound()
    print("CPU seconds", process_time()-start)
