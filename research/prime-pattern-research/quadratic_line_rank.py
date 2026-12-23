"""Private prime-ideal rows, scalar cancellation and the next wheel octave."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil, comb, factorial, gcd, isqrt, log, log1p, prod
from time import process_time

import numpy as np
from flint import arb, ctx

from cycle_bit import SQUARE_SECONDS
from quadratic_line_ideal import class_fifteen
from quadratic_line_masks import budget, lines
from quadratic_line_start import K_BITS, data
from quadratic_line_stride import sample
from quadratic_line_supply import errors
from quadratic_line_window import GCD_CLASSES, GCD_MASS, RAW, WINDOW
from structure import primes_through

N_PRIMES = 455_472
CLASSES = 3_957_718
MASS = Q("2.005")
BLOCK = 97*2**25//100
CAP = 2**22
TOTAL = BLOCK+97*2**24//100+2*(97*2**23//100)


def private():
    additional = 4*(N_PRIMES-5)
    total_classes = GCD_CLASSES+5+additional
    low = Q("0.12651")-MASS**6/factorial(6)
    high = Q("0.12654")+MASS**5/factorial(5)
    exceptional = 2*Q("0.00003714")+Q("0.0601")+Q(5+additional, WINDOW)
    errors_total = errors(CLASSES, 5)+total_classes*(1+errors(CLASSES, 4))
    fraction = low-high*exceptional-Q(errors_total, 2**117)
    assert fraction > Q("0.0006")
    # The largest possible two-part among the nonzero ranks through B is 2^24.
    density = Q("0.12652981")+Q(errors(CLASSES, 10), 2**227)
    assert density < Q("0.12653")
    gap = 1-(1+(BLOCK-1)*density)/CAP
    endpoint = 16*comb(N_PRIMES, 2)*(Q(1, WINDOW**2)+Q(1, 2**227))
    joint = fraction*(gap-endpoint)
    assert joint > Q("0.0000105")
    # Compare a uniform lift of one row to a uniform raw start for the first B+1 ranks.
    length = BLOCK+1
    terms = CLASSES*length
    mean = length*(MASS+Q(CLASSES, RAW))
    var = length*(MASS+MASS**2+Q(CLASSES+CLASSES**2, RAW))
    transfer = 9*(terms**2+2*mean*terms)/2**117
    slack = 135_000_000-(TOTAL+1)*(MASS+Q(CLASSES, RAW))-1
    failure = (var+transfer)/slack**2
    assert slack > 0 and failure < joint
    ranks = comb(N_PRIMES, 5)
    print("Private fraction, capacity slack probability, endpoint loss, joint floor",
          *map(float, (fraction, gap, endpoint, joint)))
    print("Moment error, strike slack, loss, net existence",
          *map(float, (transfer, slack, failure, joint-failure)))
    print("Norm and root ranks", ranks, ranks*4**5)


def rank(columns):
    basis = {}
    for vector in columns:
        while vector:
            bit = vector.bit_length()-1
            if bit not in basis:
                basis[bit] = vector
                break
            vector ^= basis[bit]
    return len(basis)


def tiny_rank():
    cases = pairs = constant = capacity = 0
    for period in (8, 16):
        half = period//2
        for width in range(1, period+1):
            columns = []
            for step, start in product(range(1, period, 2), range(period)):
                query = sample(period, start, step, width)
                col = sum(1 << i for i in query)
                assert col.bit_count() % 2 == width % 2
                columns.append(col)
                nxt = sample(period, start+step, step, width)
                assert col ^ sum(1 << i for i in nxt) == (1 << start) ^ (1 << ((start+step*width) % period))
                pairs += 1
            assert rank(columns) == period-(width & -width)+1
            constant += width % 2
            cases += 1
        flags = set(range(half))
        for cap in range(1, half+1):
            columns = []
            for start in range(period):
                window = set(sample(period, start, 1, half))
                active = flags & window
                if len(active) <= cap:
                    columns.append(sum(1 << i for i in active))
            assert rank(columns) == min(half, 2*cap)
            capacity += 1
    print("Ranks, adjacent pairs, full-rank constant XOR, capacity cases", cases, pairs, constant, capacity)


def scalar_checks():
    primes = (79, 97, 113, 127, 191)
    checks = Counter()
    for exps in product(range(3), repeat=len(primes)):
        n = prod(p**e for p, e in zip(primes, exps))
        exact = exps.count(1)
        for j in range(6):
            actual = 0
            for group in combinations(primes, j):
                q = prod(group)
                actual += n % q == 0 and gcd(n//q, q) == 1
            assert actual == comb(exact, j)
            checks["planted degrees"] += 1
    for r in range(512):
        assert comb(r, 5) % 2 == ((r & 5) == 5)
        assert sum(comb(r, j) for j in range(6)) % 2 == (comb(r-1, 5) % 2 if r else 1)
    for (bits, sign), (_, rows) in zip(product((12, 14, 16, 18), (-1, 1)), lines()):
        k = 1 << bits
        a, den, radius = data(k)
        prefix = (1 << (bits-7))+1
        roots = {}
        for p in primes:
            if a*den % p == 0:
                continue
            roots[p] = []
            for i in range(p):
                c = sign-k-16*(prefix+2*i)
                if (a*a-2*(radius-c*c)**2) % p == 0:
                    roots[p].append(i)
            assert len(roots[p]) == 4
        for p, q in combinations(roots, 2):
            residues = {i+p*((j-i)*pow(p, -1, q) % q) for i, j in product(roots[p], roots[q])}
            assert len(residues) == 16
            for i in residues:
                c = sign-k-16*(prefix+2*i)
                assert (a*a-2*(radius-c*c)**2) % (p*q) == 0
                checks["CRT roots"] += 1
        exact = []
        for i, (n, keep, label) in enumerate(rows):
            if not keep:
                exact.append(None)
                continue
            count = sum(n % p == 0 and n % (p*p) != 0 for p in roots)
            assert count == sum(i % p in classes and n % (p*p) != 0 for p, classes in roots.items())
            assert count == 0 or not label
            exact.append(count)
            checks["kept"] += 1
            checks["nonempty"] += bool(count)
        for start, stride in product((0, 1, len(rows)-1), (1, 3, 7, 9)):
            total = direct = 0
            for i in sample(len(rows), start, stride, len(rows)):
                if exact[i] is None:
                    continue
                total ^= int(exact[i] == 0)
                n = rows[i][0]
                for mask in range(1 << len(roots)):
                    q = prod(p for bit, p in enumerate(roots) if mask >> bit & 1)
                    direct ^= int(n % q == 0 and gcd(n//q, q) == 1)
                assert direct == total
                checks["prefixes"] += 1
    print("Scalar controls", dict(checks))


def octave():
    lo = WINDOW
    flags = np.ones(lo//16, dtype=bool)
    for p in primes_through(isqrt(2*lo))[1:]:
        flags[(-(lo+1)*pow(16, -1, p)) % p::p] = False
    one = lo+1+16*np.flatnonzero(flags)
    fifteen = class_fifteen(27)
    assert len(fifteen) == N_PRIMES
    for ps in (fifteen, one):
        k = np.ones_like(ps)
        for digit in bin(K_BITS)[2:]:
            k = k*k*(int(digit)+1) % ps
        exceptional = ps[((2*k*k-1) % ps == 0) | ((2*(k+1)**2-1) % ps == 0)]
        print("Class, count, AD factors", int(ps[0] % 16), len(ps), list(map(int, exceptional)))
        assert len(exceptional) == 0
    return fifteen, one


def ball(r):
    return arb(r.numerator)/r.denominator


def charged_tree(rho, mass, classes, percent, strike_cap):
    lengths = [percent*2**power//100 for power in (25, 24, 23, 23)]
    size = sum(lengths)
    variance = size*(mass+mass**2+Q(classes+classes**2, RAW))
    gap = strike_cap-(mass+Q(classes, RAW))*size
    assert gap > 0
    strikes = variance/(variance+gap**2)
    losses = []
    for n, bits in zip(lengths, (22, 21, 20, 20)):
        var = n*rho*(1-rho)
        room = 2**bits-n*rho
        assert room > 0
        losses.append(var/(var+room**2))
    chances = []
    for mean in (Q("1.11"), Q("1.30")):
        z = [n*mean/WINDOW for n in lengths]
        fail = prod(1-y+y*y+loss for y, loss in zip(z, losses))
        chances.append(1-fail-strikes)
    print("Percent, strike loss, worst capacity loss, success, days/call", percent,
          *map(float, (strikes, max(losses), min(chances), budget(size)/23)))
    return min(chances)


def mixed_upper(added, low, high):
    for small, large in product(range(22), repeat=2):
        b = [sum((-1)**i*comb(small, i) for i in range(r+1)) for r in (10, 9, 8)]
        assert b[0]-large*b[1]+comb(large, 2)*b[2] >= int(small+large == 0)
    costs = sum(comb(added, j)*errors(CLASSES, 10-j) for j in range(3))
    old_low = Q("0.12651")-MASS**10/factorial(10)
    old_high = Q("0.12654")+MASS**9/factorial(9)
    return Q("0.12652981")-low*old_low+high**2*old_high/2+Q(costs, RAW)


def price(series):
    scale = 2**59
    count = sum(len(ps) for ps in series)
    rounded = sum(int((4*scale//ps).sum()) for ps in series)
    lower = Q(rounded, scale)
    upper = Q(rounded+count, scale)*WINDOW/(WINDOW-4)
    assert 0 < lower < upper < Q("0.05")
    gain = ball(lower).union(ball(upper)).exp()
    active = CLASSES+4*count
    upper_mass = MASS+upper
    lower_wheel = arb("0.12651")/gain-ball(upper_mass**12/factorial(12))
    upper_wheel = arb("0.12654")/gain+ball(upper_mass**11/factorial(11))
    endpoint = Q(errors(active, 11)+GCD_CLASSES*(1+errors(active, 10)), RAW)
    accepted = lower_wheel-upper_wheel*ball(GCD_MASS)-ball(endpoint)
    assert accepted > arb("0.113") and upper_wheel < arb("0.125")
    rho = Q("0.124235") if len(series) == 1 else Q("0.121920")
    floor = Q("0.1166727") if len(series) == 1 else Q("0.1144895")
    upper_endpoint = Q(errors(active, 10), RAW)
    assert upper_wheel+ball(upper_endpoint) < ball(rho)
    assert accepted > ball(floor)
    print("Gain interval, density floor, wheel cap", float(gain.lower()), float(gain.upper()),
          float(accepted.lower()), float(upper_wheel.upper()))
    path = (4*K_BITS-1)*SQUARE_SECONDS+Q(2316, 1000)
    for r, g in ((1.39403560e-7, float(gain.lower())), (1.52554494e-7, float(gain.upper()))):
        rate = r*g
        tests = ceil(log(.5)/log1p(-rate))
        assert tests < int(float(accepted.lower())*WINDOW)
        years = ((tests+1)*path+75*86400+Q(WINDOW, 1000))/(365*86400)
        deficit = WINDOW*floor-tests
        variance = WINDOW*rho*(1-rho)
        loss = variance/(variance+deficit**2)
        print("Scenario rate, tests, years, supply loss, iid raw draws on average at most",
              rate, tests, float(years), float(loss), ceil(tests/floor))
    if len(series) == 1:
        for degree in (5, 6):
            chance = BLOCK*(upper**degree/factorial(degree)+Q(comb(count, degree)*4**degree, RAW))
            print("Degree, block loss cap", degree, float(chance))
    assert 27*count < 2*K_BITS
    print("Full norm bits cap", 27*count)
    charged_tree(rho, upper_mass, active, 97, 135_000_000)
    charged_tree(rho, upper_mass, active, 100, 145_000_000)
    better = mixed_upper(4*count, lower, upper)
    assert 0 < better < rho
    print("Mixed upper", float(better))
    assert charged_tree(better, upper_mass, active, 100, 145_000_000) > Q(1, 2)


if __name__ == "__main__":
    ctx.threads = 1
    begin = process_time()
    private()
    tiny_rank()
    scalar_checks()
    first, second = octave()
    price((first,))
    price((first, second))
    print("CPU excluding imports", process_time()-begin)
