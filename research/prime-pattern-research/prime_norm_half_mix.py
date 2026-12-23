"""One shared slope, a singleton address and a cubic sum shared with a backup group."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, product
from math import isqrt
from operator import xor

from flint import fmpz

from prime_norm_half_fiber import MUL, euler7, expand
from prime_norm_half_jump import positive
from prime_norm_half_rounds import EXTRA, L, LOSS, PAIR, U, V
from prime_norm_half_tags import recurrence
from prime_norm_prefix import K_BITS
from quadratic_line_radius_code import artin_schreier_basis
from theta_decode import Field


def corners(v, w):
    a = v+(1-v)*2*w*(1-w)
    b = v
    c = (1-v/2)*2*w*(1-w)+v/2*(1-w)**2
    d = v/2*(1-w/2)**2
    return a, b, c, d


def price(n, width):
    v, w = n*V/L, width*V/L
    a, b, c, d = corners(v, w)
    alpha = (1+w*w)/2
    beta = 2-F(3, 2)*v+(F(11, 8)*v-2)*w
    assert a-c == v*alpha and c-d == beta*w
    assert d-b-c+a == v*w*(F(5, 8)*w-F(1, 2))
    assert 1-2*v/2 > v/8 and alpha > F(1, 2) and beta > 0
    assert d-b-c+a < 0
    delta_a, delta_b = n*(V-U)/L, width*(V-U)/L
    cost_a = alpha*(n*(n-1)*PAIR/L**2+delta_a)+delta_a/2
    cost_b = beta*(width*(width-1)*PAIR/L**2+delta_b)
    return a-cost_a-cost_b-LOSS-(n+2*width)*EXTRA/L


def optimize(n):
    # Interpolate the cubic exactly in units of one B position. The zero-width
    # value is its polynomial extension, calculated from positive widths.
    first, second, third, fourth = [price(n, i) for i in range(1, 5)]
    q3 = (fourth-3*third+3*second-first)/6
    q2 = (third-2*second+first)/2-6*q3
    q1 = second-first-3*q2-7*q3
    q0 = first-q1-q2-q3
    assert q3 > 0 and 2*q2+6*q3*L < 0
    grid = {}
    for j in range(1, 33):
        w = j*65536
        grid[j] = price(n, w)
        assert q0+w*(q1+w*(q2+w*q3)) == grid[j]
    print("A width, first and best B grid", n, min(j for j in grid if grid[j] > F(".502")),
          max(grid, key=grid.get), [round(float(grid[j]), 12) for j in (25, 26, 29, 32)])
    lo, hi = 1, L
    while hi-lo > 1:
        mid = (lo+hi)//2
        if q1+mid*(2*q2+3*mid*q3) > 0:
            lo = mid
        else:
            hi = mid
    assert q1+lo*(2*q2+3*lo*q3) > 0 > q1+hi*(2*q2+3*hi*q3)
    best = max((lo, hi), key=lambda x: price(n, x))
    assert price(n, best-1) < price(n, best) > price(n, best+1)
    print("stationary bracket, best, net", lo, hi, best, float(price(n, best)))
    return best


def compare():
    # Four equally long rows. Credit the mixed decoder by its conditional chord.
    v = V
    high = 2*v*(1-v)+(2*v*(1-v)+v*v)*(1-v)**2
    low = v*(1-v/2)**3
    penalty = (high-low)/v
    assert penalty > 1
    four = high-penalty*PAIR*(1-F(1, L))-(penalty+1)*(V-U)-LOSS-4*EXTRA
    raw = 2*(U-PAIR*(1-F(1, L)))*(1-V)*(3+(1-2*V)**2)/2-LOSS-4*EXTRA
    # One row of 2L per group. The common slope selects one of two laws.
    v = 2*V
    double_law = 4*PAIR*(1-F(1, 2*L))/v
    assert 0 < double_law < 1
    two = (1-double_law)*v*(2-v)+double_law*v/2*(1-v/2)
    print("old four-row parity floor, mixed four-row floor, two-row adverse gross",
          float(raw), float(four), float(two))
    assert raw < F(".502") < four and two < F(".49")


def laws():
    # Fix the mean as in the endpoint calculation, and distribute its mass
    # between one, two, three and six marks. Empty probability is the balance.
    def samples(mean):
        for a, b, c in product(range(5), repeat=3):
            if a+b+c > 4:
                continue
            counts = {1: a, 2: b, 3: c, 6: 4-a-b-c}
            probs = {k: mean*j/(4*k) for k, j in counts.items()}
            f = sum(k*(k-1)*p for k, p in probs.items())
            yield 1-sum(probs.values()), probs[1], probs[2], f

    checks = strict = 0
    for v, w in ((2*V, V), (2*V, V*F(29, 32)), (F(1, 2), F(1, 4))):
        a, _, c, d = corners(v, w)
        for left, right in product(samples(v), samples(w)):
            e, s, two, f = left
            empty, single, _, g = right
            event = s+e*2*single*empty+two*empty**2
            floor = a-(a-c)*f/v-(c-d)*g/w
            assert floor <= event
            checks += 1
            strict += floor < event
    print("conditional laws, strict", checks, strict)


def decode_pair(field, basis, linear, cubic):
    """Recover the pair from x+y and x³+y³ by binary elimination."""
    assert linear
    rhs = 1 ^ field.mul(cubic, field.inverse(field.power(linear, 3)))
    root = 0
    while rhs:
        pivot = basis.get(rhs.bit_length())
        if pivot is None:
            return ()
        image, lift = pivot
        root ^= lift
        rhs ^= image
    x = field.mul(linear, root)
    return tuple(sorted((x, x ^ linear)))


def decoder():
    field = Field(3)
    basis = artin_schreier_basis(field)
    support = [[i for i in range(8) if m >> i & 1] for m in range(256)]
    words = [reduce(xor, row, 0) for row in support]
    cubes = [reduce(xor, (field.power(x, 3) for x in row), 0) for row in support]
    table = {(s, u): decode_pair(field, basis, s, u) for s in range(1, 8) for u in range(8)}
    stats = Counter()
    for a, b in product(range(256), repeat=2):
        s, u = words[a], cubes[a] ^ words[b]
        na, nb = a.bit_count(), b.bit_count()
        if na % 2:
            answer = a >> s & 1
        elif not s:
            answer = b >> u & 1
        else:
            pair = table[s, u]
            answer = bool(pair) and (a >> pair[0] & 1)
            stats["false pair"] += bool(pair) and not answer
            stats["pair and occupied backup lost"] += na == 2 and nb > 0 and not answer
        credited = na == 1 or (not na and nb == 1) or (na == 2 and not nb)
        assert not credited or answer
        if na == 2 and not nb:
            assert tuple(support[a]) == table[s, u]
            stats["wrong without cubic"] += table[s, 0] != tuple(support[a])
        stats["lost by parity flip"] += na == 1 and not (b >> u & 1)
        stats["zero singleton"] += a == 1 or (not a and b == 1)
        stats["nonempty cancellation"] += bool(a) and not s
        stats["credited"] += credited
        stats["actual"] += answer
    assert all(stats.values()) and len(stats) == 8
    print("all 65536 masks", dict(stats))


def field_check():
    field = Field(22)
    alpha = field.generator()
    assert alpha == 2 and field.order == 2*L-1
    basis = artin_schreier_basis(field)
    indices = (0, 1, 2, 3, L//2, L, L+1, field.order-2, field.order-1)
    values = [field.power(alpha, i) for i in indices]+[0]
    for x, y in combinations(values, 2):
        cubic = field.power(x, 3) ^ field.power(y, 3)
        assert decode_pair(field, basis, x ^ y, cubic) == tuple(sorted((x, y)))
    powers = [field.power(alpha, i) for i in range(100)]
    words = [1+(x << 1)+(field.power(x, 3) << 23) for x in powers]
    assert recurrence(words, 45) and not recurrence(words, 44)
    assert recurrence([1]+words, 46) and not recurrence([1]+words, 45)
    print("physical pairs, basis, recurrence orders", len(values)*(len(values)-1)//2,
          len(basis), 45, 46)


def coefficients():
    high = 127+480*(16+7*11)
    norms = Counter(4*x*x+3*y*y for x in range(1, isqrt(high//4)+1)
                    for y in range(1, isqrt((high-4*x*x)//3)+1))
    euler = euler7((high-7)//24)
    powers = [1]
    for _ in range(15):
        powers.append(MUL[2][powers[-1]])
    stats = Counter()
    for delta in (5, 7, 9, 11):
        gap = 20*delta
        filters = {p: expand(euler, gap, powers[p]) for p in (0, 1, 3)}
        for shift in (0, 13):
            for starts in product(range(4), repeat=3):
                actual = [0, 0, 0]
                direct = [0, 0, 0]
                unbounded = [0, 0, 0]
                for r, a in enumerate(starts):
                    width = 8 if r == 0 else 4
                    anchor = 127+480*(shift+a)
                    end = (anchor-7)//24+(width-1)*gap
                    channels = ((0, 0), (1, 1), (2, 3)) if not r else ((2, 1),)
                    for channel, exponent in channels:
                        offset = 4 if r == 2 else 0
                        phase = powers[offset]
                        tail = powers[(offset+width*exponent) % 15]
                        value = MUL[phase][filters[exponent][end]]
                        unbounded[channel] ^= value
                        if end >= width*gap:
                            value ^= MUL[tail][filters[exponent][end-width*gap]]
                        actual[channel] ^= value
                        for j in range(width):
                            label = anchor+480*delta*(width-1-j)
                            if norms[label] % 2:
                                direct[channel] ^= powers[(offset+j*exponent) % 15]
                assert direct == actual
                stats["groups"] += 1
                stats["omitted tail"] += actual != unbounded
                if not shift:
                    assert actual == unbounded
    assert stats["omitted tail"]
    print("Euler channels", dict(stats))


def integration():
    field = Field(22)
    basis = artin_schreier_basis(field)
    tags = [field.power(2, j) for j in range(15)]
    reverse = {value: j for j, value in enumerate(tags)}
    starts = [n for n in range(127, 127+40*3840, 3840) if n % 7][:32]
    assert len(starts) == 32
    high = starts[-1]+14*5*26880
    euler = euler7((high-7)//24)
    norms = positive(high)

    def read(row, phase):
        total = 0
        for label in row:
            total = field.mul(phase, total) ^ euler[(label-7)//24]
        return total

    def locate(parity, linear, mixed):
        if parity:
            return (0, reverse[linear]) if linear in reverse else None
        if not linear:
            return (1, reverse[mixed]) if reverse.get(mixed, 14) < 14 else None
        pair = decode_pair(field, basis, linear, mixed)
        if pair and all(tag in reverse for tag in pair):
            return 0, reverse[pair[0]]
        return None

    assert locate(1, 0, 0) is None and locate(0, 0, tags[-1]) is None
    for j in range(15):
        assert locate(1, tags[j], 0) == (0, j)
        if j < 14:
            assert locate(0, 0, tags[j]) == (1, j)
    for i, j in combinations(range(15), 2):
        mixed = field.power(tags[i], 3) ^ field.power(tags[j], 3)
        assert locate(0, tags[i] ^ tags[j], mixed) in ((0, i), (0, j))

    stats = Counter()
    for delta, h in product((1, 3, 5), range(32)):
        rows = [[starts[(h+r) % 32]+26880*delta*i for i in range(n)]
                for r, n in enumerate((15, 7, 7))]
        first, second, third = rows
        received = (read(first, 1), read(first, 2),
                    read(first, 8) ^ read(second, 2) ^ field.mul(tags[7], read(third, 2)))
        codebooks = [first[::-1], second[::-1]+third[::-1]]
        left, right = [[tags[j] for j, value in enumerate(group) if norms[value] % 2]
                       for group in codebooks]
        expected = (len(left) % 2, reduce(xor, left, 0),
                    reduce(xor, [field.power(x, 3) for x in left]+right, 0))
        assert received == expected
        chosen = locate(*received)
        credited = len(left) == 1 or (not left and len(right) == 1) or (len(left) == 2 and not right)
        if chosen is not None:
            group, j = chosen
            value = codebooks[group][j]
            assert not credited or norms[value] % 2
            stats["proposals"] += 1
            stats["prime proposals"] += int(fmpz(value).is_prime())
            stats["marked composites proposed"] += bool(norms[value] % 2 and not fmpz(value).is_prime())
        if credited:
            assert chosen is not None
        stats["credited"] += credited
        stats["words"] += 1
    print("integrated", dict(stats))


def calendar(n, width):
    total = n+2*width
    print("raw positions, uniform input bytes", total, (4*K_BITS-32+7)//8)
    for linear, io in ((F(".001"), 80), (0, 16)):
        budget = (365-75)*86400-10800-io-F(total, 1000)
        budget -= 2*(546_863_877*F(".0066899224")+761_534_917*linear)
        print("free seconds, days per geometric term, hours per scalar",
              int(budget), float(budget/(5*86400)), float(budget/(89*3600)))


if __name__ == "__main__":
    compare()
    optimize(2*L)
    preferred = optimize(2*L-1)
    calendar(2*L-1, preferred)
    laws()
    decoder()
    field_check()
    coefficients()
    integration()
