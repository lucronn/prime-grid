"""Frobenius information per stage, for mixed Euler endpoints on the shift-four grid."""

from collections import Counter
from decimal import Decimal
from itertools import permutations, product
from math import gcd, lcm, prod

from gfn_abelian_endpoints import fields, orientation, small_primes
from gfn_discovery_keys_check import LIMIT, axis


PANELS = ((16, (2, 2)), (40, (5,)), (50, (5,)), (80, (2, 5)), (100, (5,)), (25, (5, 5)))
WIDTHS = (1, 4, 8, 16, 32, 40)
PRICE = Decimal("0.00648008869930816857")


def prime_power(prime, degree):
    value = 1
    while value*prime <= degree:
        value *= prime
    return value


def residual(order, degrees):
    period = prod(lcm(*range(1, degree+1)) for degree in degrees)
    return order//gcd(order, period)


def compare_stages():
    """Check the exponent of S_D and the achievable quotient at each depth."""
    cycles = 0
    for degree in range(1, 9):
        period = 1
        for permutation in permutations(range(degree)):
            order = 1
            seen = set()
            for start in range(degree):
                if start in seen:
                    continue
                current, length = start, 0
                while current not in seen:
                    seen.add(current)
                    length += 1
                    current = permutation[current]
                order = lcm(order, length)
            period = lcm(period, order)
            cycles += 1
        assert period == lcm(*range(1, degree+1))
    count = 0
    for order in range(1, 257):
        for degrees in product(range(1, 9), repeat=2):
            # Power maps a -> m*a on C_t. Intersect their images, then iterate.
            remaining = set(range(order))
            for degree in degrees:
                before = remaining
                remaining = before.intersection(*({m*x % order for x in before}
                                                   for m in range(1, degree+1)))
            assert len(remaining) == residual(order, degrees)
            count += 1
    assert residual(35, (7,)) == 1 and 7 < 35
    assert residual(25, (5,)) == 5 and residual(25, (5, 5)) == 1
    print("Permutations and ordered pairs of stages", cycles, count)


def dictionary(d, p, alpha, x, y):
    """All short signed products agree after reduction to one common order."""
    count = 0
    for order in range(1, d+1):
        if d % order:
            continue
        for a, b in product(range(-2, 3), repeat=2):
            if not 1 <= abs(a)+abs(b) <= 2:
                continue
            unit = pow(3, a, p)*pow(alpha, b, p) % p
            direct = pow(unit, (p-1)//order, p)
            r, s = a*(d//order), b*(d//order)
            width = abs(r)+abs(s)
            assert direct == pow(x, r, p)*pow(y, s, p) % p
            numerator = pow(x, width+r, p)*pow(y, width+s, p) % p
            assert numerator == direct*pow(x*y, width, p) % p
            assert 0 <= 2*width+r+s <= 3*width
            count += 1
    return count


def signed_branch(a, b, p):
    """First departure from the generic path, with division poles explicit."""
    if a == b:
        return "equal"
    if b == 0:
        return "first pole"
    ratio = a*pow(b, -1, p) % p
    if ratio == 2:
        return "double"
    if ratio == 0:
        return "second pole"
    assert ratio*pow(ratio, -1, p) % p == 1
    return "generic"


def signed_grid():
    p, side = 193, 96
    xs = [x for x in range(1, p) if pow(x, side, p) == 1]
    g = next(t for t in range(2, p) if t not in xs)
    ys = [g*x % p for x in xs]
    assert len(xs) == len(set(ys)) == side and set(xs).isdisjoint(ys)
    powers = (0, 1, 2, 3, 4, 6, 8)

    def factors(points, scale):
        inverse = pow(scale, -1, p)
        normalized = [x*inverse % p for x in points]
        table = {0: [1]*side}
        for d in powers[1:]:
            table[d] = [(pow(x, d, p)-pow(x, -d, p)) % p for x in normalized]
        return table

    left, right = factors(xs, 1), factors(ys, g)
    checked = sharp = 0
    for i, j in product(powers, repeat=2):
        if not 0 < i+j <= 8:
            continue
        zeros = sum(a*b % p == 0 for a, b in product(left[i], right[j]))
        cap = 2*(i+j)*side
        assert zeros == cap-4*i*j and cap//2 < zeros <= cap
        assert (zeros == cap) == (i*j == 0)
        checked += 1
        sharp += zeros == cap

    branches = Counter()
    missed = 0
    for a, b in product(left[1], right[1]):
        branch = signed_branch(a, b, p)
        branches[branch] += 1
        # At the second division the registers r and 1/r have numerators
        # A² and B² over AB. Multiplication preserves all poles via (AB)².
        denominator = (a*b)**2 % p
        assert a*a*b*b % p == denominator
        exceptional = (a-b)*(a-2*b) % p == 0
        assert (branch != "generic") == (exceptional or denominator == 0)
        missed += branch != "generic" and not exceptional
    assert branches == {"equal": 190, "double": 32, "first pole": 188,
                        "second pole": 188, "generic": 8618}
    assert missed == branches["first pole"]+branches["second pole"] > 0
    assert side**2-branches["generic"] <= (3+1)*2*(1 << 3)*side
    print("Signed products, sharp, adaptive branches, missed poles", checked, sharp, dict(branches), missed)


def field_comparison(h, degrees):
    """Use all compatible primitive orientations above a fixed order-eight mark."""
    d = 8*h
    side = residual(h, degrees)
    known = d//side
    factors = [p for p in small_primes(d) if d % p == 0]
    known_factors = [p for p in factors if known % p == 0]
    offsets = range(1, d, known)
    full = set(product(offsets, repeat=2))
    counts = Counter()
    primes = matches = monomials = 0
    for k, p in fields(d, 65536):
        primes += 1
        x = pow(3, k, p)
        mark = pow(x, side, p)
        if any(pow(mark, known//ell, p) == 1 for ell in known_factors):
            continue
        u = pow(x, h, p)
        assert pow(u, 4, p) == p-1
        alpha = (1+u+pow(u, 3, p)) % p
        y = pow(alpha, k, p)
        if pow(y, side, p) != mark:
            continue
        matches += 1
        monomials += dictionary(d, p, alpha, x, y)
        z = orientation(d, k, p, factors, 2)
        for exponent in range(1, d):
            if gcd(d, exponent) != 1 or pow(z, exponent*side, p) != mark:
                continue
            generator = pow(z, exponent, p)
            assert pow(generator, h, p) == u
            labels = {pow(generator, power, p): power for power in offsets}
            counts[labels[x], labels[y]] += 1
        if len(counts) == side**2:
            break
    print("Field h, stages, residual side, last k, primes, matches, orientations, cells",
          h, degrees, side, k, primes, matches, sum(counts.values()), len(counts))
    assert set(counts) == full
    return monomials


def axes():
    x = axis(237377, 247389, "c98cbd4f9399fef0f03897715e61960b2a0b8e19a1595a6b38704109ad450067")
    y = axis(219468, 228725, "e7f94c6abccefc732f30178f96856263cd828d8bf22699f39e92eee942f4a9d9")
    return x, y


def maximum(left, right, degree):
    """Allow duplicate and screened-out rows through the actual last product."""
    weights = {p: prime_power(p, degree) for row in (left | right).values() for p in row}

    def score(support):
        return prod(weights[p] for p in support)

    a = sorted(((score(v), x) for x, v in left.items()), reverse=True)
    b = sorted(((score(v), y) for y, v in right.items()), reverse=True)
    maximum = 0
    for w, x in a:
        if w*b[0][0] <= maximum:
            break
        for v, y in b:
            if w*v <= maximum:
                break
            if x*y > LIMIT:
                continue
            val = score(left[x].keys() | right[y].keys())
            if val > maximum:
                maximum, best = val, (x, y)
    return prime_power(2, degree)*maximum, best


def large_degree_control(left, right, weight):
    # Every eight-prime odd support has weight <= D^8. Check every larger
    # pair without the score ranking and use repeated division of each integer.
    degree = 1 << 40
    assert weight > degree**9
    counts = Counter()
    best = 0
    for x, a in left.items():
        if len(a) < 4:
            continue
        for y, b in right.items():
            if len(a)+len(b) < 9 or x*y > LIMIT:
                continue
            support = a.keys() | b.keys()
            if len(support) < 9:
                continue
            counts[len(support)] += 1
            row = degree
            for p in support:
                power_limit = degree
                while power_limit >= p:
                    power_limit //= p
                    row *= p
            best = max(best, row)
    assert weight == best
    print("Large support raw counts through the endpoint", dict(counts))


def physical():
    left, right = axes()
    limits = []
    for width in WIDTHS:
        weight, pair = maximum(left, right, 1 << width)
        ratio = weight*(1 << 23)*((1 << 40)+1)
        saved = (ratio-1).bit_length()
        dense = (407*ratio-1).bit_length()
        limits.append(saved)
        print("Log-degree, maximizing pair, weight bits, joint and dense bounds",
              width, pair, weight.bit_length(), saved, dense)
    assert limits == [65, 80, 122, 206, 366, 447]
    signed = [(c, (c*ratio-1).bit_length(), (c*407*ratio-1).bit_length()) for c in (2, 3)]
    assert signed == [(2, 448, 457), (3, 449, 458)]
    print("Signed one-layer bounds and old total-degree controls", signed)
    large_degree_control(left, right, weight)

    # Passing this axis test is necessary to avoid the high multiplicity bound.
    def escaping(keys):
        return [k for k, row in keys.items() if all(p**(4*v+1) <= 1 << 40
                                                     for p, v in row.items())]

    x, y = escaping(left), escaping(right)
    exempt = len(x)*len(y)
    assert (len(x), len(y), exempt) == (760, 724, 550240)
    assert sum(i*j <= LIMIT for i in x for j in y) == 533916
    stages = 2096950
    depth = 8*((1 << 23)-4*stages)-41
    assert depth == 6423
    print("Escaping axis sizes, unrestricted pair cap, private levels", len(x), len(y), exempt, depth)
    for half, quota in ((1476520, 1562424), (1491971, 1578221)):
        print("Half, one-layer sensitivity days, two generic depth sensitivities in years",
              half, quota*limits[-1]*PRICE/86400,
              (half-exempt)*depth*PRICE/31557600,
              (half-exempt)*(depth-9)*PRICE/31557600)
        print("Signed sensitivity days and two private depth sensitivities in years",
              quota*signed[0][1]*PRICE/86400,
              (half-exempt)*(depth-1)*PRICE/31557600,
              (half-exempt)*(depth-10)*PRICE/31557600)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact controls")
    compare_stages()
    checks = sum(field_comparison(h, stages) for h, stages in PANELS)
    assert [z for z in range(1, 17) if z == pow(z, -1, 17)] == [1, 16]
    print("Signed dictionary comparisons", checks)
    signed_grid()
    physical()
