"""Finite certificates for the expected joint support on the one-layer block."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, gcd

from probe import LO, HI, check_constants
from quadratic_single_bounds import B, LIVE, N, U_BITS, V_BITS, prime_segments
from structure import primes_through

WEIGHT = Q(6, 5)
LOG_D = Q(3*N, 4)+60_000
LOG_Y = Q(26*N, 1000)


def markov_factor():
    for method, limit in (("Markov", 2101), ("cyclic", 1261), ("partition", 988)):
        worst = (Q(1), 0)
        for n in range(1, 173):
            total = Q(1)
            fractions = {}
            weights = {}
            for j in range(1, 3*n//8+1):
                good = 1-Q(8*j, 3*n)
                if method != "Markov":
                    for groups in range(2, 9):
                        repeats = (groups*j+n-1)//n
                        bad = (8*repeats-1)//3
                        good = max(good, 1-Q(bad, groups))
                fractions[j] = good
                weights[j] = comb(n, j)*WEIGHT**j
                total += good*weights[j]
            if method == "partition":
                for j in range(n//3+1, 3*n//8+1):
                    other = n-2*j
                    deficit = max(0, 1-2*fractions[j]-fractions[other])
                    total += deficit*min(weights[j]/2, weights[other])
            ratio = 2**n/total
            worst = max(worst, (ratio, n))
            if ratio <= 1:
                break
        assert ratio <= 1 and worst[0] < Q(limit, 100)
        print("Method, certificate, maximum, location, last ratio", method, n,
              float(worst[0]), worst[1], float(ratio))


def exp_interval(x):
    assert 0 <= x < 2
    partial = sum(x**j/factorial(j) for j in range(25))
    return partial, partial+2*x**25/factorial(25)


def class_products():
    scale = 10**12
    counts = {1: 0, 7: 0}
    sums = {1: 0, 7: 0}
    for primes in prime_segments(25):
        for residue in (1, 7):
            p = primes[primes % 8 == residue]
            counts[residue] += len(p)
            # Terms at larger p round down to zero. Limit the cube to avoid overflow.
            small = p[p <= 10_000]
            sums[residue] += int((2*scale//p).sum()+(2*scale//(3*small**3)).sum())
    assert counts == {1: 515_714, 7: 516_013}
    err = Q(1, 2)*(Q(1, 7**5)+Q(1, 4*7**4))+Q(2*counts[7], scale)
    assert err < Q(84, 10**6)
    for a in (1, 7):
        low = Q(sums[a], scale)
        high = low+err
        loss = Q(49, 48)*Q(11, 10**7)*25*HI*high
        lower = exp_interval(low-loss)[0]
        upper = exp_interval(high)[1]
        print("Class, primes, log numerator, shifted lower, upper", a, counts[a], sums[a],
              float(lower), float(upper))
        if a == 1:
            assert lower > Q(2347, 1000)
        else:
            assert lower > Q(332, 100) and upper < Q(3321, 1000)


def euler():
    check_constants()
    # Dirichlet series at one, with a bounded periodic tail and a derivative allowance.
    chars = ((1, -1, -1, 1), (1, -1, 1, -1), (1, 1, -1, -1))
    limits = ((623, 624), (785, 786), (1110, 1111))
    maximum_shift = Q(11, 10**7)
    for signs, (lo, hi) in zip(chars, limits):
        scale = 10**12
        head = sum(signs[(j % 8)//2]*scale//j for j in range(1, 100001, 2))
        err = Q(2, 100000)+Q(50000, scale)+4*maximum_shift
        assert Q(lo, 1000) < Q(head, scale)-err and Q(head, scale)+err < Q(hi, 1000)
    # A small partial sum is enough to lower-bound zeta_odd(2+2t).
    odd_zeta = sum(Q(1, j*j) for j in range(1, 2048, 2))
    assert odd_zeta*(1-2*maximum_shift*11*HI) > Q(1233, 1000)
    low = Q(3, 5)/(LOG_D*HI)
    high = Q(3, 5)/(LOG_D*LO)
    assert 0 < low < high < maximum_shift
    one = (1+high)**2/(2*low)*Q(624*786*1111, 1000**3)
    one /= (Q(1233, 1000)*Q(2347, 1000))**2
    assert one < 2165**2
    high = 3/(LOG_Y*LO)
    low = Q(3, 2)/(LOG_Y*HI)
    assert high < maximum_shift
    seven_low = Q(623000, 786*1111)/(2*high*Q(3321, 1000)**2)
    seven_high = Q(624000, 785*1110)*(1+high)**2/(2*low*Q(332, 100)**2)
    assert seven_low > 179**2 and seven_high < 255**2
    # The local power and exact-first-power corrections are bounded by 8/B.
    assert Q(8, B) < Q(1, 10**6)
    denominator = (1-Q(8, B))*179-255/exp_interval(Q(3, 2))[0]
    numerator_fifth = (exp_interval(Q(3, 5))[1]/(1-Q(8, B)))**5 * 2165**6
    assert denominator > 122 and numerator_fifth < 18_400**5
    print("Q1 upper, Q7 lower/upper, Selberg lower, weighted numerator upper",
          float(one)**.5, float(seven_low)**.5, float(seven_high)**.5,
          float(denominator), float(numerator_fifth)**.2)


def margins():
    # Count all lattice-root branches before the repeated-root and sieve multipliers.
    data = Q(849*N, 1000)
    level = LOG_D+2*LOG_Y
    assert U_BITS+V_BITS > data and level < N and 1+N*HI < 2**27
    saving = 3_870_000
    assert data-level-35 > saving+2
    assert data-Q(2*N, 3)-115 > saving+2
    assert (data-level)/2-50 > saving+2
    assert WEIGHT**1000 < 2**264 and 12**1000 < 2**3585
    weighted = Q(264, 1000)*LOG_D/25
    selberg = Q(3585, 1000)*2*LOG_Y/25
    wheel = 128*25+8
    assert saving-weighted-selberg-wheel > 1_300_000
    # Conditioning on roughness of A and then (A,b)=1.
    assert Q(1, B)+Q(N, 100)*(Q(1, 2**100)+Q(1, 2**120)) < Q(3, 10**8)
    assert Q(3**129, factorial(129)) < Q(1, 2**400)
    assert Q(4, 10**8) > 1/((1-Q(1, 2**100))*(1-Q(3, 10**8)))-1
    # The second moment controls all starts beyond the longer square cutoff.
    assert 512*B < 513*(B-256)
    assert N*HI < sum(Q(20**i, factorial(i)) for i in range(28))
    assert 12*LO+513*20 < 16000*LO
    assert 21*LIVE*(Q(5, 2**19200)+Q(1, 2**20000)) < Q(1, 2**18000)
    expected = Q(988, 200)*Q(18_400, 122)*(1+Q(1, 10**6))+Q(1, 2**1000)
    assert expected < 746 and LIVE*expected < 10**10
    # The previous middle-square estimate covers every large square up to X^.8.
    assert 21*LIVE*(Q(5, 2**96)+Q(1, 2**149)) < Q(1, 2**60)
    assert data-(Q(2, 5)+Q(1, 3)+Q(2, 25))*N > 5_000_000
    print("Level bits, discrepancy margin, per slot, expected block", float(level),
          int(saving-weighted-selberg-wheel), float(expected), float(LIVE*expected))
    # Consecutive integer pairs give two lower bounds on Pr(at least one prime).
    for j, left, right in ((2, Q(3, 2), Q(20, 11)), (3, Q(20, 11), Q(11, 5))):
        for mean in (left, right):
            assert (2*j*mean-Q(11, 10)*mean**2)/(j*(j+1)) >= Q(47, 80)
    assert (LIVE+7)//8 == 1_666_508
    for bits in (37, 38, 45):
        failure = LIVE*expected/2**bits
        success = Q(47, 80)-failure-Q(1, 5000)-Q(1, 2**100)
        assert success > Q(1, 2)
        print("Cap bits, loss, success floor, seconds per point if generated once", bits,
              float(failure), float(success), 233.276*86400/2**bits)


def lattice_controls():
    tests = roots = 0
    for u, v in ((11, 19), (19, 24), (29, 31)):
        for d in range(3, 161, 2):
            for slope in range(1, d):
                if (slope*slope-2) % d:
                    continue
                shortest = min(max(Q(min(slope*j % d, -slope*j % d), u), Q(j, v))
                               for j in range(d+1) if j)
                shortest = min(shortest, Q(d, u))
                primitive = sum(gcd(x, y) == 1 and (x-slope*y) % d == 0
                                for x in range(-u, u+1) for y in range(-v, v+1))
                assert primitive <= 2+Q(12*u*v, d)
                roots += 1
                hits = Counter((x-slope*y) % d for x in range(u) for y in range(v))
                for offset in range(d):
                    assert abs(hits[offset]-Q(u*v, d)) <= 1+4/shortest
                    tests += 1
    print("Small primitive boxes and affine translations", roots, tests)


def local_controls():
    for p in (7, 23, 31):
        root = next(x for x in range(p*p) if (x*x-2) % (p*p) == 0)
        hits = 0
        for a, b in product(range(p*p), repeat=2):
            norm = a*a-2*b*b
            eligible = norm % p == 0 and norm % (p*p) != 0
            value = 0
            for r in (root, -root):
                difference = a-r*b
                value += (difference % p == 0)-(difference % (p*p) == 0)
                if b % p == 0:
                    value -= (difference % p == 0)-(difference % (p*p) == 0)
            assert value == eligible
            hits += eligible
        assert hits == 2*p*(p-1)**2
    primes = [p for p in primes_through(80) if p % 8 == 7]
    for cut in (20, 100, 300, 5000):
        density = {1: Q(1)}
        g = {1: Q(1)}
        mu = {1: 1}
        for p in primes:
            delta = Q(2*(p-1)**2, p**3)
            for d in list(density):
                if p*d <= cut:
                    density[p*d] = delta*density[d]
                    g[p*d] = delta/(1-delta)*g[d]
                    mu[p*d] = -mu[d]
        total = sum(g.values())
        weights = {d: mu[d]*sum(g[e] for e in g if e % d == 0)/(total*density[d]) for d in g}
        assert max(map(abs, weights.values())) == weights[1] == 1
        assert sum(weights[d]*weights[e]*density[d]*density[e]/density[gcd(d,e)]
                   for d, e in product(weights, repeat=2)) == 1/total
    print("First-power residue pairs, Selberg levels", sum(p**4 for p in (7, 23, 31)), 4)


if __name__ == "__main__":
    markov_factor()
    euler()
    margins()
    lattice_controls()
    local_controls()
    class_products()
