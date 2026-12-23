"""Price a common signed list with full smooth tags and coupled rational parities."""

from collections import Counter, defaultdict
from decimal import Decimal
from fractions import Fraction
from itertools import product
from math import ceil, gcd, isqrt, prod

import numpy as np
from flint import arb, ctx, fmpz, fmpz_mat
from gmpy2 import is_prime

from gfn_gaussian_check import HIGH, LOW, M
from gfn_gaussian_conjugate import root
from gfn_gaussian_pivots import JOBS, generators, product_prices
from gfn_gaussian_smooth_gate import CUTOFFS, MIN_PRIMES, sample, spectra
from gfn_gaussian_sparse import COUNTS, N, census, multiplicities, raw_inventory
from gfn_gaussian_sweep import LIMIT, positions

DRAWS = 8192
DELETE = 288
SCALE = 1_000_000
TAIL = HIGH//(LIMIT+1)
DIVISORS = (3, 5, 7, 2, 4, 6, 8, 10, 12, 14)
PHI = tuple(int(fmpz(t).euler_phi()) for t in DIVISORS)
WIDTHS = (10, 14, 18, 22, 26, 32, 40, 50, 64, 80, 100, 150)


def check_characters():
    physical = forced = 0
    for q in positions():
        j = root(q)
        for a, b in ((2, 1), (3, 2), (4, 1), (5, 2), (6, 1)):
            p = a*a+b*b
            left = pow(a+b*j, (q-1)//2, q)
            right = pow(a-b*j, (q-1)//2, q)
            assert left*right % q == pow(p, (q-1)//2, q)
            if (q-1) % p == 0:
                assert left == right
                forced += 1
            physical += 1
    assert forced
    differences = joint = 0
    for u in (8, 12, 16):
        # Split pair x,y, inert r. Change both the fixed sum and inert parity.
        for parity in range(2):
            images = np.array([(x, (parity-x+2*t) % u, parity+2*s)
                               for x, t, s in product(range(u), range(u//2), range(u//2))])
            for a, b, c in product(range(-2, 3), repeat=3):
                d = gcd(u, a-b, 2*b, 2*c)
                hist = np.bincount((images @ [a, b, c]) % u, minlength=u)
                assert set(hist[hist > 0]) == {len(images)*d//u}
                for t in range(1, u+1):
                    if u % t:
                        continue
                    m = t//gcd(t, 2)
                    same = a % m == b % m == c % m == 0 and (a-b) % t == 0
                    assert (d % t == 0) == same
                differences += 1
            # Each row has one or two simultaneous targets on the two projections.
            x, y = images[:, 0], images[:, 1]
            for first, second in product(range(u), repeat=2):
                keep0 = (x != 0) & (y != 0)
                keep1 = (x != first) & (y != second)
                n = len(images)
                both = np.count_nonzero(keep0 & keep1)
                upper = (n-np.count_nonzero(~keep0)-np.count_nonzero(~keep1)
                         +n*(int(first == 0)+int(second == 0))//u+4*n//u**2)
                assert both <= upper
                joint += 1
    print("Physical, forced, difference and pair checks", physical, forced, differences, joint)


def relative_excess():
    # Round 1/u² upwards, include all integer k above the exact check.
    denom = 10**18
    stop = 1 << 17
    total = count = 0
    for k in range(4096, stop):
        q = 1+4*M*k
        if is_prime(q):
            assert fmpz(q).is_prime()
            total += 1+(denom-1)//(4*k)**2
            count += 1
    with ctx.workprec(128):
        upper = arb(total)/denom+1/(arb(16)*(stop-1))
        crude = 1/arb(16*4095)
        assert (arb("-.8")+2*crude).exp() < arb(".45")
        u = arb(16384)
        assert (28+8/u)/(1-2/u)**2 < arb("28.008")
        assert (arb("28.008")*crude).exp()-1 < arb(".000428")
        excess = (arb("28.008")*upper).exp()-1
        print("Early primes, inverse square upper, relative excess", count, float(upper), float(excess))
        return Fraction(5, 100000) if excess < arb(".00005") else Fraction(428, 1000000)


def parity_limits():
    # Product of the odd primes whose exponent in n is odd.
    kernel = np.ones(LIMIT+1, dtype=np.int64)
    for p in range(3, LIMIT+1, 2):
        if not fmpz(p).is_prime():
            continue
        power = p
        while power <= LIMIT:
            kernel[power::power] *= p
            power *= p
            kernel[power::power] //= p
            power *= p
    limits = []
    for s in range(1, 8):
        max_norm = int(fmpz(LIMIT).root(s))
        buckets = defaultdict(list)
        for x in range(1, isqrt(max_norm)+1):
            for y in range(isqrt(max_norm-x*x)+1):
                if x % 3 or y % 3:
                    norm = x*x+y*y
                    base = norm**s
                    buckets[kernel[norm]].extend(base << e for e in range(s) if base << e <= LIMIT)
        best = np.zeros(LIMIT+1, dtype=np.int64)
        for values in buckets.values():
            values.sort()
            start = 0
            for end, b in enumerate(values):
                while HIGH*values[start] < LOW*b:
                    start += 1
                best[b] = max(best[b], end-start+1)
        limits.append(np.maximum.accumulate(best))
    print("Even divisor class caps, tail", [int(a[-1]) for a in limits],
          [int(a[TAIL]) for a in limits])
    assert [a[-1] for a in limits] == [131, 7, 5, 2, 2, 2, 2]
    assert [a[TAIL] for a in limits] == [6, 2, 2, 1, 1, 1, 1]
    return limits


def inert_tail():
    cofactors = [x*x+y*y for x in range(1, isqrt(TAIL)+1)
                 for y in range(isqrt(TAIL-x*x)+1) if x % 3 or y % 3]
    tail = [p*p for p in range(3, isqrt(HIGH)+1, 4) if p*p > LIMIT and fmpz(p).is_prime()]
    return sum(LOW <= p*n <= HIGH for p in tail for n in cofactors)


def inventory(excess):
    norms = np.array([p for p in generators(LIMIT) if p > 449], dtype=np.int64)
    rows = census(norms, raw_inventory(norms))[:, 2]
    split = np.array([isqrt(int(p))**2 != p for p in norms])
    x = rows[split]
    tail_count = inert_tail()
    free = COUNTS[2]-int(x.sum())+tail_count
    print("Inert explicit, inert tail, total free", rows[~split].sum(), tail_count, free)
    variance = Fraction(2475*int(x.sum()), 10000)+excess*Fraction(45**2*int(x @ (x-1)), 10000)
    print("Variance", float(variance))
    limits = multiplicities((3, 5, 7))+parity_limits()

    def signature(stop):
        return tuple(phi*(int(a[stop])-1) for phi, a in zip(PHI, limits, strict=True))

    groups = defaultdict(Counter)
    for c, p in zip(x, norms[split], strict=True):
        if c:
            groups[signature(HIGH//p)][int(c)] += 1
    tail = signature(TAIL)
    groups[tail][53] += 0
    print("Penalty profiles, distinct cells", len(groups), sum(map(len, groups.values())))
    return groups, tail, free, variance


def all_orders():
    indices = sample(DRAWS, 20261221603)
    direct = [Counter() for _ in CUTOFFS]
    for k in indices[:64]:
        factors = fmpz(4*k).factor()
        for bound, hist in zip(CUTOFFS, direct, strict=True):
            hist[prod(int(p)**e for p, e in factors if p <= bound)] += 1
    assert direct == spectra(indices[:64], 1 << 62)
    return spectra(indices, 1 << 62)


def sampling_risks(profiles):
    with ctx.workprec(128):
        risk = 2*len(CUTOFFS)*profiles*arb(-2*DELETE**2/DRAWS).exp()
        log_risk = arb(N*len(CUTOFFS)).log()+5101*arb(2).log()-2*arb(MIN_PRIMES)/10**12
        print("DKW risk and subset log risk", float(risk), float(log_risk))
        assert risk < arb(".0001") and log_risk < -5000


def activation(hist, groups, tail):
    g = np.array(list(hist), dtype=np.int64)
    weights = np.array(list(hist.values()), dtype=np.int64)
    assert weights.sum() == DRAWS and (g % 4 == 0).all() and g.max() < 1 << 62
    multiples = np.array([g % t == 0 for t in DIVISORS], dtype=np.int64)
    rows = []
    for profile, counts in groups.items():
        penalties = g-1+np.array(profile) @ multiples
        order = np.argsort(penalties)
        # A penalty as large as 10^10 already gives zero after flooring
        # the micro-unit score, even at the largest raw count of 5,101.
        ordered = np.minimum(penalties[order], 10**10)
        kept = np.maximum(0, np.cumsum(weights[order])-DELETE)
        amounts = np.diff(kept, prepend=0)
        c = np.array(list(counts), dtype=np.int64)
        assert c.max() <= 5101 and amounts.sum() == DRAWS-DELETE

        def lower(x):
            numerator = x[:, None]*SCALE
            terms = numerator//(x[:, None]+100*ordered)
            return (terms @ amounts)//DRAWS

        at_mean = lower(45*c)
        at_cap = lower(100*c)
        assert np.all(at_cap >= at_mean)
        if profile == tail:
            tail_score = int(at_cap[list(counts).index(53)])
        rows.extend(zip(c, counts.values(), at_mean, at_cap, strict=True))
    return np.asarray(rows, dtype=np.int64).T, tail_score


def row_charges(rows, v, width):
    c, _, at_mean, at_cap = rows
    # Round the positive secant slope upwards in thousandths.
    slope = np.maximum(0, 1000-1000*v*(at_cap-at_mean)//(550000*c))
    bonus = (width//2)*slope**2
    cap_value = c*SCALE-v*at_cap
    mean_value = 450000*c-v*at_mean
    return np.maximum(0, np.minimum(cap_value, mean_value+bonus))


def small_dual():
    checks = 0
    for c, penalty in product(range(1, 21), (3, 7, 11, 39, 139)):
        mu = Fraction(45*c, 100)
        mean = int(SCALE*mu/(mu+penalty))
        cap = SCALE*c//(c+penalty)
        row = np.array([c, 1, mean, cap], dtype=np.int64)
        for v, width in product((1, 8, 21, 60, 180), (10, 22, 64)):
            charge = Fraction(int(row_charges(row, v, width)), SCALE)
            for n in range(c+1):
                dev = max(Fraction(0), n-mu)
                cost = n-v*Fraction(n, n+penalty)
                assert cost <= charge+dev**2/(2*width)
                checks += 1
    cells = ((3, 3), (4, 9), (5, 17))
    panel = np.array([(c, 1, SCALE*45*c//(45*c+100*k), SCALE*c//(c+k))
                      for c, k in cells], dtype=np.int64).T
    inventories = 0
    for v, width in ((6, 10), (15, 14), (20, 22)):
        charge = Fraction(int(row_charges(panel, v, width).sum()), SCALE)
        for live in product(*(range(c+1) for c, _ in cells)):
            loss = sum(max(0, 100*x-45*c)**2 for x, (c, _) in zip(live, cells, strict=True))
            for chosen in product(*(range(x+1) for x in live)):
                rank = sum(Fraction(n, n+k) for n, (_, k) in zip(chosen, cells, strict=True))
                assert sum(chosen)-v*rank <= charge+Fraction(loss, 20000*width)
                inventories += 1
    print("Scalar secant and inventory checks", checks, inventories)


def mixed_controls():
    determinants = targets = 0
    for a, b, c, d in product(range(-2, 3), repeat=4):
        if a*d == b*c:
            continue
        for h, k in ((1, 1), (1, 3), (2, 5), (8, 1)):
            matrix = fmpz_mat([[8*h*a, 8*h*b], [8*k*c, 8*k*d]])
            assert abs(matrix.det()) == 64*h*k*abs(a*d-b*c)
            determinants += 1
    for q in (97, 193, 257, 769):
        j = root(q)
        for m in (8, 16, 32, 64):
            if (q-1) % (4*m):
                continue
            for sign in (-1, 1):
                inputs = [x for x in range(1, q) if pow(x, m, q) == (sign*j) % q]
                assert len(inputs) == m
                for e in range(1, m+1):
                    image = {pow(x, e, q) for x in inputs}
                    assert len(image) == m//gcd(m, e)
                    if m % e == 0:
                        assert all((pow(pow(x, e, q), m//e, q) == (sign*j) % q)
                                   == (x in inputs) for x in range(1, q))
                    targets += 1
    print("Mixed determinant and target controls", determinants, targets)


def split_price(rank):
    # Every pivot here is split. Lose at most one bit per dyadic cut.
    gates = 16707*rank//(1000*SCALE)
    roots = []
    for budget in (17689, 15827):
        cut = next(b for b in range(23) if (16707-1000*b)*rank <= 1000*SCALE*budget)
        roots.append(1 << cut)
    print("Split gates, necessary root counts", gates, *roots)
    return gates


def price(rows, tail_score, free, variance, risk):
    start = ceil(Fraction(53*SCALE, tail_score))
    # Any positive dual choice works. Search a sparse grid above the tail price.
    grid = [start]
    while grid[-1] < 5000:
        grid.append(grid[-1]+max(1, grid[-1]//32))
    _, weights, _, _ = rows
    best = (0, 0, 0)
    for width in WIDTHS:
        residual = ceil(variance*SCALE*100/(2*width*risk))
        for v in grid:
            debit = int(row_charges(rows, v, width) @ weights)
            available = (JOBS-free)*SCALE-debit-residual
            rank = available//v-JOBS
            best = max(best, (rank, v, width))
    rank, v, width = best
    gates = max(16*rank//SCALE, (16707*rank-707*589*SCALE)//(1000*SCALE))
    return gates, rank, v, width


def main():
    check_characters()
    small_dual()
    mixed_controls()
    excess = relative_excess()
    groups, tail, free, variance = inventory(excess)
    sampling_risks(len(groups))
    for bound, hist in zip(CUTOFFS, all_orders(), strict=True):
        rows, tail_score = activation(hist, groups, tail)
        for risk in (49, 9):
            gates, rank, v, width = price(rows, tail_score, free, variance, risk)
            print("B, risk, gates, rank, v, width, tail score", bound, risk, gates,
                  rank/SCALE, v, width, tail_score)
            split_gates = split_price(rank)
            if risk == 49 and bound in (2, 31, 509, 1021):
                product_prices(Decimal(split_gates))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable parity checks")
    main()
