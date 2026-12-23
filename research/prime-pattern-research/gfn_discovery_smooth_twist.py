"""Price long real odd transforms with mixed prime-power digit weights."""

from bisect import bisect_left
from decimal import Decimal as D
from functools import cache
from itertools import combinations
from math import gcd, log2, prod

from flint import arb, ctx, fmpz

from gfn_discovery_odd_189_cost import cost, reference
from gfn_discovery_parity_depth import FULL, RATES, YEAR, late_bill
from structure import strong_prime_check


FACTORS = (2, 5, 7, 11, 13, 17)
ODD = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31)
HEIGHT = 333_192_839
LOW = 332_192_807
D_RAD = prod(FACTORS)
K = 19
WIDTH = 2675
CAP = 1_103_626_241
FLOOR = 810_024_961
HALF = (FULL+1)//2
ADOPTED = D("98766.185452")
PRIMARY = 1_619_814
RETRIES = 3_226_561


@cache
def bounds(k):
    with ctx.workprec(96+(HEIGHT >> (k+1))):
        endpoints = [int((arb(2)**(arb(b)/(2 << k))).ceil().unique_fmpz()) for b in (LOW, HEIGHT)]
    assert endpoints[0] < endpoints[1]
    return endpoints


def axis(group, k):
    """Inclusive lower and exclusive upper integer bases, with positive exponents."""
    low, high = bounds(k)
    powers = []
    for p in group:
        row = [1]
        while row[-1] < high:
            row.append(p*row[-1])
        powers.append(row)
    xs, ys, zs = powers
    result = []
    for i, x in enumerate(xs[1:], 1):
        if x*ys[1]*zs[1] >= high:
            break
        for j, y in enumerate(ys[1:], 1):
            xy = x*y
            if xy*zs[1] >= high:
                break
            first = bisect_left(zs, -(-low//xy), 1)
            stop = bisect_left(zs, -(-high//xy), 1)
            for t in range(first, stop):
                if gcd(i, j, t) == 1:
                    assert low <= xy*zs[t] < high
                    result.append((xy*zs[t], (i, j, t)))
    return sorted(result)


def partitions(k=K):
    sizes = []
    for tail in combinations(FACTORS[1:], 2):
        a = (2, *tail)
        b = tuple(p for p in FACTORS if p not in a)
        sides = (len(axis(a, k)), len(axis(b, k)))
        print("k, axes, sizes", k, a, b, sides)
        sizes.append((-min(sides), a, b))
    return min(sizes)


def bank(r, s):
    """All primes congruent to -1 mod r and 1 mod 2h."""
    binary = 2 << s
    first = 1+binary*((-2*pow(binary, -1, r)) % r)
    candidates = range(first, CAP+1, binary*r)
    primes = [p for p in candidates if p > max(FACTORS) and fmpz(p).is_prime()]
    assert primes == [p for p in candidates if p > max(FACTORS) and strong_prime_check(p)]
    assert all(p % r == r-1 and (p-1) % binary == 0 for p in primes)
    return primes[::-1]


def required(m, radical=D_RAD):
    """Sharp integer threshold for the stated uniform sufficient guard."""
    with ctx.workprec(1024):
        scale = arb(2)**(arb(2*HEIGHT)/m)
        bound = 100*81*m*radical**2*scale/(99*256)
        return 1+int(bound.floor().unique_fmpz())


def channels(p):
    """Rader length p-1, with rational cyclotomic blocks and two DC channels."""
    divisors = sum((p-1) % j == 0 for j in range(1, p))
    return 1+2*(p-1)-divisors


def maps(group):
    r = prod(group)
    counts = [channels(p) for p in group]
    free = [3 if p == 3 else 2 for p in group]
    sequence = sum((n-u)*(r//p) for n, u, p in zip(counts, free, group, strict=True))
    tensor = prod(counts)-prod(free)
    return sequence, tensor


def arithmetic():
    mixed, plain = RATES
    steps = PRIMARY*330_727_760+D("1.05")*RETRIES*(1 << 20)
    return (steps*mixed+PRIMARY*2_097_151*plain)/(1000*YEAR)


def compare(r, s, fields, terms, wide, k=K):
    count = cost(r, s, fields, wide, "split")
    count += (6*terms+wide*r)*fields*(1 << s)
    baseline = reference(wide)
    # Hold depth fixed, rounding to the same physical progression limit.
    extra = late_bill(HALF << (21-k))-late_bill(HALF)
    change = arithmetic()*D(count-baseline)/baseline + extra
    room = -change*baseline/(arithmetic()*(r << s)*fields)
    return count, round(float(change), 4), round(float(room), 6)


def plans():
    for n in range(len(ODD)):
        for others in combinations(ODD[1:], n):
            group = (3, *others)
            r = prod(group)
            for s in range(14):
                m = r << s
                if not 1_300_000 <= m <= 3_200_000:
                    continue
                primes = bank(r, s)
                minimum = required(m)
                q = 1
                for f, p in enumerate(primes, 1):
                    q *= p
                    if q >= minimum:
                        break
                if q >= minimum:
                    assert q//primes[f-1] < minimum
                    yield group, s, primes[:f], log2(q/minimum), len(primes)


def inventory():
    feasible = list(plans())
    print("Balanced cost, arithmetic, k=19 extra late years", ADOPTED, arithmetic(),
          late_bill(4*HALF)-late_bill(HALF))
    print("Guarded layouts, all fields above binary floor", len(feasible),
          sum(min(ps) >= FLOOR for _, _, ps, _, _ in feasible))
    for group, s, ps, margin, size in feasible:
        if prod(group) == 255255 and s == 3:
            print("First case", group, s, len(ps), size, margin, ps, maps(group))
            for terms in maps(group):
                print("Terms, prices", terms, [compare(prod(group), s, len(ps), terms, w)
                                              for w in (1, 2)])
    for lower in (0, FLOOR):
        for idx, design in enumerate(("separate", "tensor")):
            for w in (1, 2):
                results = []
                for group, s, ps, margin, size in feasible:
                    if min(ps) < lower:
                        continue
                    r = prod(group)
                    terms = maps(group)[idx]
                    count, change, room = compare(r, s, len(ps), terms, w)
                    results.append((change, r, s, len(ps), terms, room, count,
                                    round(margin, 4), min(ps), size))
                print("Floor, design, wide, improvements", lower, design, w,
                      sum(x[0] < 0 for x in results))
                for row in sorted(results)[:3]:
                    print("Price gap, r,s,f, constants, room/word, count, bits, min q, stock", *row)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the field and axis checks")
    print("Best partition (negative minimum count)", partitions())
    inventory()
