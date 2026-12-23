"""Upper bounds for the pairs of exponent directions sharing a divisor of all minors."""

from itertools import combinations, combinations_with_replacement, product
from math import gcd, prod

from flint import arb, ctx, fmpz_mat

from gfn_discovery_smooth_twist import HEIGHT, K
from structure import primes_through, progression_primes


WEIGHT_UNIT = 1 << 40
SUM_UNIT = 1 << 72
START = 1 << 12
STOP = 1 << 18


def weights():
    return [WEIGHT_UNIT]+[int((WEIGHT_UNIT*arb(p).log()/arb(2).log()).floor().unique_fmpz())
                          for p in (3, 5, 7)]


def totients(limit):
    phi = list(range(limit+1))
    for p in primes_through(limit):
        for d in range(p, limit+1, p):
            phi[d] -= phi[d]//p
    return phi


def caps(ceiling, w, b, d, phi):
    """Outward rounding, then exploit integer population sizes."""
    two = ceiling**2//(w[0]*w[1]*b**2*d)
    three = ceiling**3//(prod(w[:3])*b**3*d**2)
    four = ceiling**4//(prod(w)*b**4*d**3)
    rank = max(1+two, 2+three, 3+four)
    # The coefficient of the sum of the three odd weights is positive.
    numerator = ceiling-b*w[0]+b*(d-1)*(sum(w[1:])+3)
    simplex = phi*numerator**3//(6*prod(w[1:])*(b*d)**3)
    return rank, min(rank, simplex)


def synthetic():
    """Directly count every class on a shorter strip, including composite moduli."""
    ceiling = 24*WEIGHT_UNIT
    w = weights()
    maximum = ceiling**2//(w[0]*w[1])
    phi = totients(maximum)
    # Positive exponents in [22.25,24). Compare 2^89 with the fourth power.
    rows = []
    for a, b, c in product(range(1, 16), range(1, 11), range(1, 9)):
        odd = 3**a*5**b*7**c
        for u in range(1, 25-odd.bit_length()):
            if (odd << u)**4 >= 1 << 89 and gcd(u, a, b, c) == 1:
                rows.append((u, a, b, c))
    assert len(rows) > 100
    tested = 0
    ranks = set()
    for f in rows:
        classes = [[] for _ in range(maximum+1)]
        for h in rows:
            delta = gcd(*(f[i]*h[j]-f[j]*h[i] for i, j in combinations(range(4), 2)))
            assert (delta == 0) == (f == h) and delta <= maximum
            if delta:
                for d in range(2, delta+1):
                    if delta % d == 0:
                        classes[d].append(h)
        for d in range(2, maximum+1):
            if not classes[d]:
                continue
            group = classes[d]+[f]
            rank = fmpz_mat([list(row) for row in group]).rank()
            ranks.add(rank)
            assert len(group) <= rank-1+ceiling**rank//(d**(rank-1)*prod(w[:rank]))
            assert len(group) <= caps(ceiling, w, 1, d, phi[d])[1]
            tested += 1
    print("Short strip vectors, parallel classes, ranks", len(rows), tested, sorted(ranks))


def tail(step, first, midpoint):
    """Bound the sum of 1/k² over multiples of step from first onward."""
    m = (first+step-1)//step
    if midpoint:
        return -(-2*SUM_UNIT//(step**2*(2*m-1)))
    return -(-SUM_UNIT*(m+1)//(step*m)**2)


def direct(levels):
    ceiling = HEIGHT*(WEIGHT_UNIT >> K)
    w = weights()
    maximum = ceiling**2//(w[0]*w[1])
    phi = totients(maximum)
    small = [0]*STOP
    for q in progression_primes(1 << (K+1), (STOP << (K+1))-1):
        k = q >> (K+1)
        if k >= START:
            small[k] = -(-SUM_UNIT//(k*k))
    assert maximum < STOP and sum(v > 0 for v in small) == 20_311
    sums = [0]+[sum(small[j::j]) for j in range(1, maximum+1)]

    # All k, prime prefix with rank alone, then both caps with two tail treatments.
    charges = [sum(levels.values())*(SUM_UNIT//4)]*4
    for g, b in combinations_with_replacement(sorted(levels), 2):
        for d in range(2, maximum//(g*b)+1):
            step = b*d
            rb, mb = caps(ceiling, w, b, d, phi[d])
            rg, mg = (rb, mb) if g == b else caps(ceiling, w, g, d, phi[d])
            weight = (1 if g == b else 2)*g*b*phi[d]
            pairs = levels[g]*levels[b]
            rank = weight*min(pairs, levels[g]*rb, levels[b]*rg)
            both = weight*min(pairs, levels[g]*mb, levels[b]*mg)
            observed = sums[step]+tail(step, STOP, False)
            charges[0] += both*tail(step, START, False)
            charges[1] += rank*observed
            charges[2] += both*observed
            charges[3] += both*(sums[step]+tail(step, STOP, True))
    print("Max divisor, variance caps all, rank, both, midpoint", maximum,
          [value/SUM_UNIT for value in charges])
    assert charges[3] < charges[2] < min(charges[:2])
    return arb(charges[3])/SUM_UNIT


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable short strip and pair checks")
    with ctx.workprec(128):
        synthetic()
        print(direct({1: 4_668_125, 2: 316_591, 4: 20_461, 8: 1_280, 16: 69}))
