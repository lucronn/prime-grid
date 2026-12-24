"""Integer lower bounds for centered recovery of a weighted quadratic square."""

from collections import Counter
from itertools import product
from math import isqrt, prod


N = 1 << 21
J = N//4
HEIGHT = 833_544_587_590
UPPER = 1_087_000
RADIX_BOUND = 2*UPPER**8
UNIT_BOUND = 7
SCALE = 1 << 160
SIGNS = tuple(product((-1, 1), repeat=4))


def block(x, y):
    """Doubled terms for U and V in one pair of residue classes modulo j."""
    values = []
    for k in (3, 2, 0):
        values.append(sum(x[i]*y[(k-i) % 4]*(1 if i <= k else -1) for i in range(4)))
    return values[0], values[1]-values[2]


def verify_block():
    observed = Counter(block(x, y) for x, y in product(SIGNS, repeat=2))
    expected = Counter()
    for a, b, c, e in SIGNS:
        for active in (0, 1):
            expected[a+b+2*active*c, 4*active*e] += 8
    assert observed == expected
    print("One-plane patterns, distinct responses", sum(observed.values()), len(observed))

    # In the T plane a term for U pairs opposite lanes, a term for V
    # pairs identical lanes. Swap odd quarters and check the two sums.
    def swap(x, y):
        return (x[0], y[1], x[2], y[3]), (y[0], x[1], y[2], x[3])

    cache = {(x, y): block(x, y) for x, y in product(SIGNS, repeat=2)}
    count = 0
    for x, y, u, v in product(SIGNS, repeat=4):
        left, right = swap(x, y)
        first, second = swap(u, v)
        p, q = cache[left, first], cache[right, second]
        assert p[0]+q[0] == cache[x, v][0]+cache[y, u][0]
        assert p[1]+q[1] == cache[x, u][1]+cache[y, v][1]
        count += 1
    print("Two-plane patterns", count)


def tails(trials):
    """Lower dyadic masses of Pr(Bin(trials,1/2) >= trials/2 + t)."""
    half = trials//2
    assert trials % 2 == 0 and half > 8192
    # Wallis, with pi < 22/7. Truncate the positive tail after 8192.
    mass = isqrt(7*SCALE**2//(11*(trials+1)))
    lower = [mass]
    for t in range(1, 8193):
        mass = mass*(half-t+1)//(half+t)
        lower.append(mass)
    for t in range(len(lower)-2, -1, -1):
        lower[t] += lower[t+1]
    return lower


def verify_width(planes, scale, width):
    """Cover all absolute coefficient ratios by ten adjacent cones."""
    first = tails(planes*J)
    other = tails(planes*J//4)
    minimum = SCALE**3
    for i in range(10):
        x, y = 19-2*i, 2*i+1
        norm = x*x+2*y*y
        a = 2*(1+isqrt((scale*x)**2//(16*norm)))
        b = 2*(1+isqrt((scale*y)**2//(4*norm)))
        for t in (i, i+1):
            u, v = 10-t, t
            assert (2*a*u+2*b*v)**2 > (width+1)**2*(u*u+2*v*v)
        # Both tail directions cancel the lower bound of 1/2 on the
        # number of active blocks reaching at least half their count.
        tail = first[a]*other[a//2+1]*other[b//2+1]
        minimum = min(minimum, tail)
    assert minimum*10**11 > 2*SCALE**3
    print("Planes, width, minimum lower probability in 1e-16 units",
          planes, width, minimum*10**16//SCALE**3)


def product_at_cap(cap):
    primes = []
    for k in range((cap-1)//(1 << 19), 0, -1):
        q = (k << 19)+1
        if all(q % d for d in range(3, isqrt(q)+1, 2)):
            primes.append(q)
        if len(primes) == 11:
            return prod(primes[:10]), primes[-1]
    raise AssertionError(cap)


def extra_bits(numerator, denominator):
    """Least b >= 0 such that denominator times 2^b exceeds numerator."""
    return (numerator//denominator).bit_length()


def price(label, capacity):
    d = HEIGHT**8
    necessary = [extra_bits(w*d, capacity) for w in (3000, 4240)]
    sufficient_rule = [extra_bits(1000*w*d, 995*capacity) for w in (5413, 7695)]
    print(label, "Q10/H_min^8, necessary and design bits, single and coupled",
          f"{capacity/d:.11g}", *necessary, *sufficient_rule)


def main():
    assert RADIX_BOUND*2**19 < HEIGHT**8
    assert 2*N*UNIT_BOUND*(RADIX_BOUND+1)*2**128 < HEIGHT**8
    verify_block()
    verify_width(1, 3020, 3000)
    verify_width(2, 4270, 4240)
    for cap in (1_103_626_241, 2**31-1, 2**32-1):
        capacity, last = product_at_cap(cap)
        if cap == 1_103_626_241:
            assert last == 1_053_818_881
            assert 2*(995*capacity*last)**2*34 < (1000*5413)**2*UPPER**32
            for width in (3000, 4240):
                bound = ((capacity << 29)-1)//width
                ceiling = isqrt(isqrt(isqrt(bound)))
                assert width*ceiling**8 < capacity << 29 <= width*(ceiling+1)**8
                print("Native with 29 bits, width and maximum possible H", width, ceiling)
        price(cap, capacity)
    price("Ideal 31 bits", 2**310)
    price("Ideal 32 bits", 2**320)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable integer checks")
    main()
