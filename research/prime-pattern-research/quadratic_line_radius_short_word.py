"""Short weighted bilateral queries and finite conditional discovery prices."""

from collections import Counter
from fractions import Fraction
from functools import reduce
from math import ceil, comb, isqrt, log, log1p
from operator import xor

from flint import arb, ctx

from quadratic_line_radius import ALLOWANCE, H, K_BITS, LOW, W, graph, to_ball
from quadratic_line_radius_bilateral import address, positive_parity
from quadratic_line_radius_moments import LEVEL, PAIR, budgets


# Monic primitive polynomials in binary. Check each full period below.
MODULI = {1: 3, 2: 7, 3: 11, 4: 19, 5: 37, 6: 67, 7: 131, 8: 285, 17: 131081}
LIMIT = 1 << 17
DEBIT = ALLOWANCE/W


def signed(n):
    return range(-(n//2), (n+1)//2)


def collisions(n, period):
    q, extra = divmod(n, period)
    return period*comb(q, 2)+q*extra


def tags(degree):
    size = 1 << degree
    poly = MODULI[degree]
    seen = bytearray(size)
    powers = []
    x = 1
    for _ in range(size-1):
        assert x and not seen[x]
        seen[x] = 1
        powers.append(x)
        x <<= 1
        if x >= size:
            x ^= poly
    assert x == 1 and all(seen[1:])
    return powers


def recover(indices, flags, powers, stats):
    """Only read the flagged positions through a weighted child sum."""
    degree = len(powers).bit_length()

    def query(branch):
        return reduce(xor, (powers[i % len(powers)] for i in branch if i in flags), 0)

    word = query(indices)
    count = len(flags)
    repeats = count-len({i % len(powers) for i in flags})
    assert bool(word) >= count-comb(count, 2)-repeats
    if not word:
        stats["nonempty zero"] += bool(flags)
        stats["equal pair"] += count == 2
        return
    stats["nonzero"] += 1
    while len(indices) > degree:
        even = query(indices[::2])
        indices = indices[::2] if even else indices[1::2]
        if even:
            word = even
        stats["children"] += 1
    pivots = {}
    for j, i in enumerate(indices):
        value, mask = powers[i % len(powers)], 1 << j
        while value.bit_length() in pivots:
            v, m = pivots[value.bit_length()]
            value ^= v
            mask ^= m
        assert value
        pivots[value.bit_length()] = value, mask
    mask = 0
    while word:
        v, m = pivots[word.bit_length()]
        word ^= v
        mask ^= m
    actual = {i for j, i in enumerate(indices) if mask >> j & 1}
    assert actual and actual == flags.intersection(indices)


def product(step, c, limit, powers, logs):
    """Jacobi factors over a small binary extension, in normalized degrees."""
    b = 1+4*c
    assert abs(b) < 2*step
    coeff = [powers[c % len(powers)]]+[0]*limit
    for start, tag in ((4*step, 0), (2*step+b, step), (2*step-b, -step)):
        for shift in range(start, limit+1, 4*step):
            for j in range(limit, shift-1, -1):
                value = coeff[j-shift]
                if value:
                    exponent = logs[value]
                    coeff[j] ^= powers[(exponent+tag) % len(powers)]
    return coeff


def coefficient_checks(powers, stats):
    logs = [0]*(len(powers)+1)
    for exponent, value in enumerate(powers):
        logs[value] = exponent
    for a in (9, 11):
        x = 1 << a
        for u in range(1, 12, 2):
            delta = x*u*u
            last = isqrt(((x-1)**2-9)//delta)
            n = (last+1)//2
            if not n:
                continue
            flags = {t for t in range(1, 2*n, 2) if positive_parity((x-1)**2-delta*t*t)}
            limit = address(2*n-1)
            for depth in range(6):
                step = 2**depth
                for c in signed(step):
                    first = address(1+4*c)
                    if first > limit:
                        continue
                    terms = product(step, c, (limit-first)//step, powers, logs)
                    packed = {first+step*j: v for j, v in enumerate(terms) if v}
                    direct = {address(1+4*i): powers[i % len(powers)]
                              for i in signed(n) if (i-c) % step == 0}
                    assert direct == packed
                    from_points = 0
                    wrong = 0
                    for t in flags:
                        i = (t-1)//4 if t % 4 == 1 else -(t+1)//4
                        if (i-c) % step == 0:
                            from_points ^= powers[i % len(powers)]
                            wrong ^= powers[abs(i) % len(powers)]
                    assert from_points == reduce(xor, (packed.get(address(t), 0) for t in flags), 0)
                    stats["products"] += 1
                    stats["coefficients"] += len(terms)
                    stats["wrong sign"] += wrong != from_points


def controls():
    stats = Counter()
    for degree in MODULI:
        powers = tags(degree)
        period = len(powers)
        for n in (32_768, 65_536, 69_141):
            sizes = Counter(powers[i % period] for i in signed(n))
            assert sum(comb(size, 2) for size in sizes.values()) == collisions(n, period)
            for index in (0, n//2, n-1):
                i = signed(n)[index]
                recover(signed(n), {i}, powers, stats)
            stats["full tags"] += n
        for n in range(1, 11):
            indices = signed(n)
            assert sorted(abs(1+4*i) for i in indices) == list(range(1, 2*n, 2))
            for mask in range(1 << n):
                flags = {i for j, i in enumerate(indices) if mask >> j & 1}
                recover(indices, flags, powers, stats)
                stats["masks"] += 1
        coefficient_checks(powers, stats)
    assert stats["equal pair"] and stats["wrong sign"]
    print("Signed tags, products and terminal decoding", dict(stats))


def endpoints():
    checked = 0
    for k in (18, 24, 30):
        x = 2 << (2*k)
        a = x-1
        for wheel in (1, 7):
            for n in range(1, 40):
                bits = k-wheel.bit_length()-2*(n-1).bit_length()-10
                if bits < 0:
                    continue
                first = (isqrt(x//(2*n*wheel)**2)+1) | 1
                for u in {first, first+2*((1 << bits)-1)}:
                    delta = x*(wheel*u)**2
                    assert (4*n-1)**2*delta < 4*a*a < (4*n)**2*delta
                    assert 2*n*(a*a-delta*(2*n-1)**2) > a*a
                    assert (a*a-delta-1)//(8*delta) < (n*n+1)//2
                    checked += 1
    graph()
    graph(17)
    bits = K_BITS-H-2*17-10
    assert bits == 82_292_714 and bits-2*LEVEL-150 == 564
    log_two = arb(2).log()
    normal = arb(".31161166")*(LEVEL-40)*log_two/arb("7.696031554")
    assert 2/normal**2+arb(2)**-564 < to_ball(PAIR)
    print("Small radius endpoints, minimum seed bits", checked, bits)


def hit(n, period):
    return n*LOW-PAIR*(comb(n, 2)+collisions(n, period))


def floor(n, period, draws):
    return 1-(1-to_ball(hit(n, period)))**draws-to_ball(DEBIT*n*draws)


def first_fixed(n, period):
    probability = hit(n, period)
    if probability <= DEBIT*n:
        return None
    # For these cases we reach half before the loss of monotonicity.
    lo, hi = 0, ceil(-log(2)/log1p(-float(probability)))+100
    assert floor(n, period, hi) > .5
    while hi-lo > 1:
        mid = (lo+hi)//2
        if floor(n, period, mid) >= .5:
            hi = mid
        else:
            lo = mid
    assert floor(n, period, lo) < .5 < floor(n, period, hi)
    return hi


def best_width(period, draws, capped):
    # Discrete concavity in n allows a comparison with just the next value.
    lo, hi = 1, min(LIMIT, W//draws) if capped else LIMIT
    while lo < hi:
        mid = (lo+hi)//2
        if floor(mid+1, period, draws) > floor(mid, period, draws):
            lo = mid+1
        else:
            hi = mid
    return lo


def optimum(degree, capped):
    period = 2**degree-1
    lo, hi = 128, 1024
    while hi-lo > 1:
        mid = (lo+hi)//2
        n = best_width(period, mid, capped)
        if floor(n, period, mid) >= .5:
            hi = mid
        else:
            lo = mid
    n = best_width(period, hi, capped)
    before = best_width(period, lo, capped)
    lower = floor(n, period, hi)
    upper = floor(before, period, lo)
    assert upper < .5 < lower
    # Verify an upper bound even for fractional widths at the previous cap.
    if capped:
        assert 280 <= lo <= 610 and before == W//lo
        width = Fraction(W, lo)
        curvature = PAIR*(1+Fraction(1, period))/2
        relaxed = (LOW+PAIR)*width-curvature*width**2
        assert (LOW+PAIR-2*curvature*width)*Fraction(3, 10) > DEBIT
        assert 1-(1-to_ball(relaxed))**lo-to_ball(ALLOWANCE) < .5
    else:
        assert hi < 400
    extra = ((n-1)//degree).bit_length()
    assert (n+(1 << extra)-1) >> extra <= degree
    print("cap" if capped else "free", degree, n, hi, extra, n*hi,
          upper.str(10), lower.str(10), budgets(n, hi, extra))


def main():
    ctx.threads = 1
    ctx.prec = 160
    endpoints()
    controls()
    for degree in MODULI:
        period = (1 << degree)-1
        fixed = [first_fixed(n, period) for n in (32_768, 65_536, 69_141)]
        print("Fixed widths", degree, fixed)
        for capped in (False, True):
            optimum(degree, capped)


if __name__ == "__main__":
    main()
