"""First odd grid and budgeted retries under the verified moment bounds."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch import band_slots
from quadratic_line_radius_strip_singular_grid_cmspinoddeislocal import (
    D_BITS, K, SLICES, TINY, crossing, late_upper, miss_upper, multiplicities,
    multipliers, pair_coefficient, scalar, up,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole import (
    TARGET, coefficients, descend, envelope, factor,
)

SCALE = 1 << 64
READ_LOSS = F(2, 1000)
WIDTHS = [(s, b) for b in range(1, 9) for s in range(max(7, b+2), min(20, 24-b)+1)]


def centered_slots(s, b, row, phase):
    """Upper on the two signs after intersecting both real intervals."""
    bands, q = 1 << b, 1 << s
    den = 4*bands*SLICES
    low = q*(bands*SLICES + 3*(row*SLICES + phase))
    high = low+3*q
    inner = max(0, 2*low**2-(den*q)**2)
    outer = min(high**2, 2*high**2-(den*q)**2//8)
    cells = up(isqrt(outer-1)+1, den)-isqrt(inner)//den
    assert cells >= 0
    return 2*up(2*cells, 3)


@lru_cache(None)
def phase_sums(centered, s, b):
    count = centered_slots if centered else band_slots
    totals = [sum(count(s, b, row, phase) for row in range(1 << b))
              for phase in range(SLICES)]
    return sum(totals), sum(t*t for t in totals)


@dataclass(frozen=True)
class Bounds:
    first: F
    pair: F
    false: F
    late: F
    error: F
    mixed: F

    def endpoints(self):
        """Worst boundary of the two stop probabilities, including the retry kink."""
        single = self.first-self.pair
        bad = self.false+self.error
        gap = single-self.false-2*self.error
        good = single-min(self.false, self.mixed)-self.error
        if good <= 0:
            return []
        assert single+self.false < 1 and self.late <= self.false
        values = {good-gap, bad}
        fatal = self.late+self.error
        if good-gap < fatal < bad:
            values.add(fatal)
        return [(gap+u, u, min(u, fatal)) for u in sorted(values)]


def bounds(centered, s, b, sharp=True, joint=True):
    bands, size = 1 << b, 1 << (s+b)
    if centered:
        first, false, error = (bands*x for x in scalar(s))
        late = bands*late_upper(s)
    else:
        least, most, _ = envelope()
        first = (1-TINY)*2*size*least/((2*K+1)*F(693147181, 10**9))
        base = 2*size*most/((2*K-448)*F(693147180, 10**9))
        false = base*multipliers()[1] + F(bands, 1 << 40)
        late = base*(F(65537, 65536)**2-1) + F(bands, 1 << 40)
        error = F(bands, 1 << 90)
    total, square = phase_sums(centered, s, b)
    coeff = pair_coefficient()/SLICES
    mean = F(10064, 10000) if sharp else multipliers()[2]
    pair = coeff*(mean*square+26*(4*bands-1)*total)+TINY
    mixed = false
    if joint:
        assert sharp
        mixed = coeff*(mean*F(62974, 10**6)*square+F(338, 100)*4*bands*total)+F(1, 1 << 60)
    return Bounds(first, pair, false, late, error, mixed)


def first_stop(data, separate=False):
    if separate:
        loss = data.false+data.error
        return crossing(data.first-data.pair-loss, loss, TARGET)
    endpoints = data.endpoints()
    if not endpoints:
        return None
    pairs = [(g, u) for g, u, _ in (endpoints[0], endpoints[-1])]
    crossings = [crossing(g, u, TARGET) for g, u in pairs]
    if None in crossings:
        return None
    n = max(answer[0] for answer in crossings)
    value = min(g/(g+u)*(1-miss_upper(g+u, n)) for g, u in pairs)
    return n, value-READ_LOSS


def down(prob):
    return prob.numerator*SCALE//prob.denominator


def up_prob(prob):
    return up(prob.numerator*SCALE, prob.denominator)


def fixed_point(vertices):
    result = []
    for good, wrong, fatal in vertices:
        g, u, r = down(good), up_prob(wrong), up_prob(fatal)
        assert 0 <= r <= u and g+u <= SCALE
        result.append((g, SCALE-g-u, u-r))
    return result


def budget(options, cap=4096):
    """Maximize over available widths after minimizing over moment endpoints."""
    value = [0]
    policy = []
    for calls in range(1, cap+1):
        best = value[-1]
        choice = None
        for s, b, depth, vertices in options:
            if calls <= depth:
                continue
            retry = value[calls-depth-1]
            candidate = min(g + (quiet*value[-1]+discard*retry)//SCALE
                            for g, quiet, discard in vertices)
            if candidate > best:
                best = candidate
                choice = s, b
        value.append(best)
        policy.append(choice)
        if best >= up_prob(TARGET):
            return calls, F(best, SCALE)-READ_LOSS, policy
    return None


def prices(centered):
    print("Centered", centered, "widths", len(WIDTHS))
    for sharp, joint, separate in ((False, False, True), (False, False, False),
                                    (True, False, False), (True, True, False)):
        prices = []
        options = []
        for s, b in WIDTHS:
            depth = s+b+2-int(centered)
            data = bounds(centered, s, b, sharp, joint)
            result = first_stop(data, separate)
            if result:
                n, floor = result
                prices.append((n+depth, -floor, s, b, n))
            if joint and data.endpoints():
                options.append((s, b, depth, fixed_point(data.endpoints())))
        calls, negative, s, b, n = min(prices)
        print("First", sharp, joint, separate, calls, s, b, n, float(-negative))
    plans = []
    for option in options:
        result = budget([option])
        if result:
            calls, floor, _ = result
            plans.append((calls, -floor, *option[:2]))
    calls, negative, s, b = min(plans)
    print("Retry fixed", calls, s, b, float(-negative))
    data = bounds(centered, s, b)
    print("Fixed moments", {k: float(v) for k, v in vars(data).items()})
    print("Fixed stop vertices", [tuple(map(float, v)) for v in data.endpoints()])
    calls, floor, policy = budget(options)
    print("Retry flexible", calls, float(floor), Counter(policy))
    used = [x for x in policy if x is not None]
    short = min(s+b+2-int(centered) for s, b in used)
    screens = calls//(short+1)
    coins = (calls-short)*(2*K-D_BITS-2-min(s+b for s, b in used))
    charge = screens*6542*F(52, 10**6)
    print("Max screens, seconds, coins", screens, float(charge), coins)
    print("Seconds/call", [float((days*86400-charge)/calls)
                           for days in (F(18070372, 100000), F(20384772, 100000))])


def check_inequalities():
    cases = 0
    for z, f in product(range(25), repeat=2):
        odd = (z+f) % 2
        for bad in range(odd+1):
            good = odd-bad
            if bad > f or good > z:
                continue
            assert good-bad >= z-z*(z-1)-f
            assert good >= z-z*(z-1)-min(f, z*f)
            cases += 1

    def success(g, u, n):
        return g*(1-(1-g-u)**n)/(g+u)

    tests = 0
    for gap, low, high in ((1, 0, 8), (1, 2, 12), (7, 3, 11), (12, 1, 9)):
        for n in (1, 2, 3, 8, 17, 48, 96):
            answers = [success(F(gap+i, 32), F(i, 32), n) for i in range(low, high+1)]
            assert min(answers) == min(answers[0], answers[-1])
            tests += len(answers)
    # Exact enumeration of all paths under one dyadic three-outcome law.
    g, u, r = F(1, 4), F(1, 4), F(1, 16)
    depth = 2
    options = [(1, 1, depth, fixed_point([(g, u, r)]))]
    calls, floor, _ = budget(options)
    for n in (calls-1, calls):
        won = F(0)
        active = [(n, F(1))]
        while active:
            left, mass = active.pop()
            if left > depth:
                won += mass*g
                active.append((left-1, mass*(1-g-u)))
                active.append((left-depth-1, mass*(u-r)))
        assert (won < TARGET) == (n < calls)
    assert won == floor+READ_LOSS
    print("Pointwise cases, finite horizons, toy budget, floor", cases, tests, calls, float(floor))


def prime(n):
    return n > 1 and all(n % p for p in range(2, isqrt(n)+1))


def tiny(k, d, s, b):
    top, modulus, q, bands = 1 << k, 1 << d, 1 << s, 1 << b
    stride, step = top//q, 3*top//(4*bands)
    assert stride % modulus == 0 and step % (3*modulus) == 0
    series = factor(top//2-1)
    rows = {y: coefficients(series, y)[0] for y in range(top//4, top, 2) if y % 3}
    centered_primes = Counter()
    stats = [Counter(), Counter()]
    for base in range(top//4, top//4+step, 2):
        if base % 3 == 0:
            continue
        phase = (base-top//4)*SLICES//step
        for start in range(1, stride, 4):
            if (2*base*base-start*start+1) % (2*modulus) != modulus:
                continue
            weights = [{}, {}]
            marked_primes = [set(), set()]
            for j in range(bands):
                y = base+step*j
                population = [0, 0]
                for i in range(-2*q, 2*q):
                    x = start+i*stride
                    n = 2*y*y-x*x
                    if n <= 0 or x % 3 == 0:
                        continue
                    weight = rows[y][(x-1)//4]
                    assert weight % 2 == multiplicities(x, y, n)[0]
                    is_prime = prime(n)
                    assert not is_prime or weight % 2
                    centered = abs(x) < y and top*top//8 <= n < top*top
                    if centered and is_prime:
                        centered_primes[n] += 1
                    for mode in range(1+int(centered)):
                        tag = j+bands*(i % ((4 >> mode)*q))
                        assert tag not in weights[mode]
                        weights[mode][tag] = weight
                        population[mode] += 1
                        if is_prime:
                            marked_primes[mode].add(tag)
                assert population[0] <= band_slots(s, b, j, phase)
                assert population[1] <= centered_slots(s, b, j, phase)
            for mode, counts in enumerate(weights):
                z = len(marked_primes[mode])
                f = sum(v % 2 for v in counts.values())-z
                assert f >= 0
                odd = (z+f) % 2
                bad = 0
                if odd:
                    tag = descend(counts, s+b+2-mode)
                    bad = int(tag not in marked_primes[mode])
                assert odd-2*bad >= z-z*(z-1)-f
                stats[mode].update(grids=1, slots=len(counts), primes=z, false=f, odd=odd,
                                   wrong=bad, cancelled=int(z % 2 == f % 2 == 1))
    expected = {n for n in range(modulus-1, top*top, 2*modulus)
                if n >= top*top//8 and n % 3 == 1 and prime(n)}
    assert centered_primes == Counter({n: 1 for n in expected})
    assert all(row["grids"] == top**2//(4*modulus*q*bands) for row in stats)
    print("Tiny", k, d, s, b, *map(dict, stats))


if __name__ == "__main__":
    check_inequalities()
    for args in ((7, 4, 3, 1), (8, 3, 4, 2), (9, 5, 4, 2)):
        tiny(*args)
    prices(False)
    prices(True)
