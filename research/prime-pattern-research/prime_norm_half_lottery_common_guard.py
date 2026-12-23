"""A shared inert-prime guard on complete progressions of signed coefficients."""

from collections import Counter
from fractions import Fraction as Fr
from itertools import combinations, product
from math import gcd, isqrt, prod
from random import Random

from flint import arb, ctx, fmpz

from pell import floor_sum
from prime_norm_half_lottery_inert import bit
from prime_norm_half_lottery_lines import interval, second
from prime_norm_half_lottery_parities import first
from prime_norm_half_lottery_tails import CAP, SCALE, folded_product, per_bit, tail
from structure import primes_through


SCREEN = 2**22+1
F_BITS = 332192781
D = 110731001
START = 166097000
SLOPE = 166096976
ROWS = 3200000
STEP_BITS = D-4
LIMIT = F_BITS-START-STEP_BITS-2
FIRST = 401408
LAST = 401409
SIXTEENTHS = (64, *range(96, 129), *range(192, 257))
UNIT = 256


def ceildiv(n, d):
    return (n+d-1)//d


def largest_turn(rate):
    return (2*LAST-FIRST)*rate//16


def auxiliary(j):
    a = 6*j+5
    while not fmpz(a).is_prime():
        a += 6
    assert all(a % p for p in range(2, isqrt(a)+1))
    return a


def progression(limit, residue):
    """Sieve numbers 6i+residue using only a byte per such number."""
    assert residue in (1, 5)
    size = (limit-residue)//6+1
    flags = bytearray([1])*size
    if residue == 1:
        flags[0] = 0
    for p in primes_through(isqrt(limit))[2:]:
        lower = ceildiv(p*p-residue, 6)
        i = lower+(-residue*pow(6, -1, p)-lower) % p
        if i < size:
            flags[i::p] = bytes((size-1-i)//p+1)
    return flags


def bits(x):
    """Logarithm bracketing in 1/256-bit units using integer powers."""
    return (x**UNIT).bit_length()


def census(residue, endpoints):
    limit = max(endpoints)
    flags = progression(limit, residue)
    cuts = set(endpoints)
    for k in range(2, limit.bit_length()):
        q = 1 << k
        cuts.update(range(q, min(2*q, limit+1), max(1, q//1024)))
        cuts.add(min(2*q-1, limit))
    out = {}
    left = count = lower = upper = integer = 0
    for end in sorted(cuts):
        stop = max(0, (end-residue)//6+1)
        new = flags.count(1, left, stop)
        if new:
            lower += new*(bits(6*left+residue)-1)
            upper += new*bits(6*(stop-1)+residue)
            integer += new*(6*(stop-1)+residue).bit_length()
        count += new
        left = stop
        if end in endpoints:
            out[end] = (count, lower, upper, integer)
    assert count == flags.count(1)
    return out


def guard_power(p, x):
    value = p
    exponent = 1
    while value <= x:
        value *= p
        exponent += 1
    return exponent


def geometry(rate):
    j = largest_turn(rate)
    a = auxiliary(j)
    x = a+6*j
    y = max(2**23, ceildiv(x, 7))
    assert 6*j < a <= x < 2*a and 7*y >= x and a > y
    assert 2*ROWS < y and j < y
    return j, a, x, y


def pricing():
    cases = {rate: geometry(rate) for rate in SIXTEENTHS}
    stops = {SCREEN, *(x for _, _, x, _ in cases.values()),
             *(y for _, _, _, y in cases.values())}
    split = census(1, {SCREEN})[SCREEN]
    inert = census(5, stops)
    assert split[3] == 3088055 and inert[SCREEN][3] == 3092248
    small = [p for p in primes_through(isqrt(max(stops))) if p >= 5 and p % 3 == 2]
    print("wheel split/inert census", split, inert[SCREEN], "available bits", LIMIT)
    records = {}
    for rate, (j, a, x, y) in cases.items():
        base = inert[x]
        low = inert[y]
        guards = base[0]-1
        lifts = guards-low[0]
        assert lifts < 2**22 and x < 2**27
        extras = [(p, guard_power(p, x)-2) for p in small if p*p <= x]
        frac = sum(bits(p)*amount for p, amount in extras)
        coarse = sum(p.bit_length()*amount for p, amount in extras)
        fine_lower = sum((bits(p)-1)*amount for p, amount in extras)
        for mode in ("static", "lifted", "filtered"):
            if mode == "static":
                added = base
                deleted = 2
            elif mode == "lifted":
                added = low
                deleted = 1
            else:
                added = (0, 0, 0, 0)
                deleted = 1
            lower = split[1]+base[1]+added[1]-deleted*bits(a)
            upper = split[2]+base[2]+added[2]-deleted*(bits(a)-1)
            whole = split[3]+base[3]+added[3]-deleted*a.bit_length()
            if mode != "filtered":
                lower += fine_lower
                upper += frac
                whole += coarse
            log_low, log_high = lower//UNIT, ceildiv(upper, UNIT)
            assert log_low <= log_high <= whole
            lift_bits = ceildiv(base[2]-low[1]-bits(a)+1, UNIT) if mode == "lifted" else 0
            assert log_high+lift_bits < F_BITS-200
            records[mode, rate] = (log_low, log_high, whole, lift_bits, guards, lifts)
    for mode in ("static", "lifted", "filtered"):
        choices = [rate for rate in cases if records[mode, rate][1] <= LIMIT]
        best = max(choices)
        print(mode, "best rate", best, "/16", "saving against 12222F", 12222*best/16)
        for r in sorted({64, 96, 128, 192, 208, 224, best, best+1, 256} & cases.keys()):
            print(mode, r, cases[r], records[mode, r])
        assert records[mode, best+1][1] > LIMIT
    return records


def count_less(n, p, slope, start, bound):
    return floor_sum(n, p, slope, start)-floor_sum(n, p, slope, start-bound)


def unoccupied(p, n, lines):
    """Bisect using counts with multiplicity, including coincident and constant lines."""
    left, right = 0, p
    previous = 0
    assert n*len(lines) < p
    while right-left > 1:
        middle = (left+right)//2
        count = sum(count_less(n, p, slope, origin, middle) for origin, slope in lines)
        if count-previous < middle-left:
            right = middle
        else:
            left, previous = middle, count
    return left


def forbidden(t, p, n, origin, slope):
    if slope % p == 0:
        return t % p == origin % p
    return (t-origin)*pow(slope, -1, p) % p < n


def lift_checks():
    rng = Random(200)
    counts = Counter()
    for p in (5, 7, 11, 17, 29, 53, 101):
        for n in range(1, (p+1)//2):
            for i in range(8):
                lines = [(rng.randrange(p), rng.randrange(p)) for _ in range(2)]
                if i == 0:
                    lines[1] = lines[0]
                if i == 1:
                    lines[0] = (lines[0][0], 0)
                excluded = {(a+b*j) % p for a, b in lines for j in range(n)}
                clear = unoccupied(p, n, lines)
                assert clear not in excluded
                for t in range(p):
                    assert any(forbidden(t, p, n, *line) for line in lines) == (t in excluded)
                    counts["membership"] += 1
                counts["bisections"] += 1
    print("lifts", dict(counts))


def toy_geometry(turns, small, packets):
    """Return one toy guard over all positions, using a lifted period."""
    a = auxiliary(turns)
    x = a+6*turns
    guards = [p for p in primes_through(x) if p >= 5 and p % 3 == 2 and p != a]
    small_product = prod(p**guard_power(p, x) for p in guards if p <= small)
    large = [p for p in guards if p > small]
    g = small_product*prod(large)
    start = (16*a-31)*pow(96, -1, g) % g
    n = 2
    targets = [start+g*(base+i*slope) for base, slope in packets for i in range(n)]
    coeff = (96*start+31-16*a)//g
    residue = 0
    modulus = 1
    for p in large:
        assert p > x/7
        j = (p-a)//6
        inv = pow(96*j, -1, p)
        lines = [((-(16*pow(g//p, -1, p)+coeff+96*base)*inv) % p,
                  -96*slope*inv % p) for base, slope in packets]
        t = unoccupied(p, n, lines)
        for value in targets:
            assert (96*(value+j*(1+g*t))+31) % (p*p) != 0
        residue += (t-residue)*pow(modulus, -1, p) % p*modulus
        modulus *= p
    return a, guards, g, targets, 1+g*residue, g*modulus


def signed_controls():
    counts = Counter()
    for turns, small in ((1, 5), (2, 5), (3, 7), (20, 41), (32, 61)):
        for packets in ([(0, 1)], [(0, 1), (1, 3)], [(7, 1), (13, 17)]):
            a, guards, g, targets, q, mod = toy_geometry(turns, small, packets)
            for s, j in product(targets, range(-turns, turns+1)):
                label = 96*(s+j*q)+31
                assert gcd(96*s+31, g) == 1 and a not in guards
                if not j:
                    assert (a+6*j) % a == 0
                    continue
                assert (a+6*j) % a
                inert = [p for p in guards if (a+6*j) % p == 0]
                assert any(valuation(label, p) % 2 for p in inert)
                counts["turns"] += 1
                counts["odd cube"] += int(any(valuation(label, p) == 3 for p in inert))
                counts["wrong sign fails"] += int(any((96*(s-j*q)+31) % p for p in inert))
            if turns != 1:
                continue
            # Translate all targets high enough for a realistic two-sided fold.
            for extra in (0, 1):
                q0 = q+(ceildiv(2*max(targets)-min(targets)+1, mod)+extra)*mod
                shifted = [s+mod*(q0//mod) for s in targets]
                limit = max(shifted)
                assert 2*limit-min(shifted) < 2*q0
                check_product(limit, shifted, q0, 1, False, counts)
    # With one common squarefree wheel, test a fixed filtered period and bad controls.
    wheel = 5*17
    a = 11
    start = (-1-31)*pow(96, -1, wheel) % wheel
    for offset in range(20):
        q = -pow(16*a, -1, wheel) % wheel+(20+offset)*wheel
        targets = [start+wheel*i for i in range(17+offset, 21+offset)]
        limit = max(targets)
        assert 2*limit-min(targets) < 2*q
        check_product(limit, targets, q, wheel, True, counts)
    # Plant an odd lower turn of label 25 times a prime, with the upper turn empty.
    phase = -pow(16*a, -1, wheel) % wheel
    y = (start-phase) % wheel
    while (96*y+31) % 25 or not fmpz((96*y+31)//25).is_prime():
        y += wheel
        assert y < 50000
    q = phase+(y//wheel+1)*wheel
    if (96*(y+2*q)+31) % 17**2 == 0:
        q += wheel
    assert (96*y+31) % 125 and q > y
    check_product(y+q, [y+q], q, wheel, True, counts)
    print("planted turn, target, period", y, y+q, q)
    print("signed", dict(counts))
    assert counts["odd cube"] and counts["no filter differs"] and counts["wrong filter differs"]
    assert (5**3+5**2) % 5**2 == 0 and valuation(5**3+5**2, 5) == 2
    assert gcd(16*5, 5) > 1 and all((16*5*t+1) % 5 for t in range(5))


def valuation(value, p):
    assert value
    exponent = 0
    while value % p == 0:
        exponent += 1
        value //= p
    return exponent


def check_product(limit, targets, period, wheel, filtered, counts):
    left = [first(u) for u in interval(3, -1, -2*limit)]
    right = [second(t) for t in interval(8, 3, -limit)]
    selected = [first(u) for u in interval(3, -1, -2*limit) if gcd(6*u-1, wheel) == 1]
    wrong = [first(u) for u in interval(3, -1, -2*limit) if gcd(6*u+1, wheel) == 1]
    ordinary = Counter(a+b for a in left for b in right)
    kept = Counter(a+b for a in selected for b in right)
    direct = folded_product(selected, right, period)
    control = folded_product(left, right, period)
    other = folded_product(wrong, right, period)
    for s in targets:
        assert kept[s] == ordinary[s]
        assert sum(kept[x] for x in range(s % period, 2*limit+1, period)) == ordinary[s]
        truth = ordinary[s] % 2
        assert bit(direct, s % period) == truth
        counts["filtered" if filtered else "unfiltered"] += 1
        counts["no filter differs"] += bit(control, s % period) != truth
        counts["wrong filter differs"] += bit(other, s % period) != truth


def probability_checks():
    stats = Counter()
    for count, starts, slopes in ((5, 17, 9), (6, 31, 15), (7, 23, 7)):
        wheel = prod(primes_through(count)[2:])
        step = 96*wheel
        base = 31
        labels = lambda a, u, i: base+step*(a+i*(2*u+1))
        for i, j in combinations(range(count), 2):
            full = sum(fmpz(labels(a, u, i)).is_prime()*fmpz(labels(a, u, j)).is_prime()
                       for a, u in product(range(starts), range(slopes)))
            pairs = 0
            for z in range(starts+i*(2*slopes-1)):
                if not fmpz(base+step*z).is_prime():
                    continue
                accepted = [u for u in range(slopes) if 0 <= z-i*(2*u+1) < starts]
                if accepted:
                    assert accepted == list(range(accepted[0], accepted[-1]+1))
                pairs += sum(fmpz(base+step*(z+(j-i)*(2*u+1))).is_prime() for u in accepted)
            assert full == pairs and all(step % p == 0 for p in primes_through(j-i)
                                         if (j-i) % p == 0)
            stats["pair groups"] += 1
    assert 96*5 % 7 != 0
    for t in range(1, 9):
        for x, y in product(range(t+1), range(31)):
            exact = Fr(x, x+y) if x else Fr(0)
            assert exact >= Fr(x, t)-Fr(y, t+1)
            stats["integer choice"] += 1
    print("probability", dict(stats))


def occupancy(upper):
    mu = Fr(".4371606")
    return 1-(1-mu+Fr(upper)/2)**2-Fr(".00115922")


def threshold_prices():
    # For the unmodified panels, charge rivals without assuming independent addresses.
    for deep, nu in ((True, ".198234"), (False, ".195308")):
        base = occupancy(nu)-Fr(".000000835")
        for method in ("Jensen", "integer"):
            def score(n, k, c):
                p = per_bit(c, "complete prefix")
                if p >= SCALE:
                    return Fr(0)
                good = Fr(tail(n, k, SCALE-p, SCALE), SCALE**n)
                rivals = Fr(CAP*tail(n, k, p, SCALE), SCALE**n)
                pay = good**2/(good+rivals) if method == "Jensen" else good-rivals/2
                return base*pay-Fr(".002002")-Fr(1, 2**60)-Fr(1, 2**103)

            best = (12223,)
            for n in range(1, 65):
                for k in range(1, n+1):
                    low, high = 0, min(10000, (best[0]-1)//n-1)
                    if score(n, k, high) <= Fr(1, 2):
                        continue
                    while high > low+1:
                        mid = (low+high)//2
                        if score(n, k, mid) > Fr(1, 2):
                            high = mid
                        else:
                            low = mid
                    best = min(best, (n*(high+1), n, k, high))
            width, n, k, c = best
            print("old geometry", deep, method, best, float(score(n, k, c)))


def physical():
    ctx.prec = 150
    assert 2*ROWS < 2**(START-SLOPE)
    assert SLOPE-166096420-30 > 200 and START-D > 0
    assert 96*FIRST > 9*2**22 and 96*LAST < 2**26
    assert 3*D-332192840 == 163
    assert 2*ROWS*2**(3-163)*2**60 < 1
    ratio_min = arb(1)/arb(".110454")
    log_y = arb(2**27).log()
    ratio_max = arb("1.782")*log_y*(1+1/(2*log_y**2))/3
    assert ratio_max < 12
    bounds = []
    for ratio in (ratio_min, ratio_max):
        p = arb("1.30288e-8")*ratio
        upper = arb("1.30289e-8")*ratio
        local = ROWS*p-ROWS*(ROWS-1)*(upper**2+arb(2)**-200)/2
        assert 0 < local < 1
        bounds.append(local)
    z = 83000000
    loss = (3*ratio_max/(z*arb(2).log())/SCREEN+arb(2)**-126)*2*ROWS
    assert START-2*z-128 > 200 and loss < arb(".000001")
    for base in bounds:
        floor = 1-(1-base)**2-loss-arb(".002002")-arb(2)**-60
        print("wheel ratio and local", float(ratio_min), float(ratio_max),
              "local lower", float(base), "composite loss, floor", float(loss), float(floor))
        assert floor > arb(".5")
    failed = 2**22*(arb(2*ROWS)/2**23+arb(2)**-36)**256
    assert failed < arb(2)**-60
    data = ceildiv(2*(START+SLOPE), 8)
    print("lift failure", float(failed), "input bytes", data)
    for linear, raw in ((1, 80), (0, 16)):
        cost = 10800+4*2*ROWS/1000+24/1000+raw*ceildiv(data+2048, 41524201)
        cost += 2*(553654609*.0066899224+996578221*linear/1000)
        print("seconds left", (365-75)*86400-cost)


if __name__ == "__main__":
    physical()
    lift_checks()
    signed_controls()
    probability_checks()
    pricing()
    threshold_prices()

