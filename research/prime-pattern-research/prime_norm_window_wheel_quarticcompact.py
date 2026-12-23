"""Compact quotient states in a physical quartic Euler square chain."""

from collections import Counter
from decimal import Decimal as D, localcontext
from itertools import product
from json import loads
from math import gcd, isqrt
from random import Random
from statistics import mean

import numpy as np
from flint import fmpz_mat, fmpz_poly

import prime_norm_window_wheel_quarticdevicecost as measured
from prime_norm_window_wheel_quarticrecheck import widths
from prime_norm_window_wheel_quartictriple import CHARGES, END, ROWS, calendar, q, reserve


HEIGHT = 76
MAX_GAP = 20
X = fmpz_poly([0, 1])


def polynomial(v, t):
    return fmpz_poly([1, 0, v, t, 1])


def unit_checks():
    stats = Counter()
    for v, t in product((1, 3, 5, 7), (-1, 1)):
        f = polynomial(v, t)
        for row in product(range(8), repeat=4):
            z = fmpz_poly(list(row))
            value = (z**14-1)%f
            certified = all(value[i]%4 == 0 for i in range(4)) and value(1)%8 == 0
            if f.resultant(z)%2:
                assert certified and f.resultant(value)%512 == 0
                stats["units"] += 1
                stats["exact nine"] += bool(f.resultant(value)%1024)
            else:
                assert not certified
                stats["nonunits"] += 1
    print("local controls", dict(stats))


def power_norms():
    rng = Random(20261220389)
    checks = 0
    for v, t in product(ROWS, (-1, 1)):
        f = polynomial(v, t)
        for s in (1, 3, 5):
            a = 12+s
            x = 2**a
            modulus = int(f(x))
            factors = [fmpz_poly([rng.randint(-7, 7) for _ in range(4)]) for _ in range(4)]
            u, w, p, r = factors
            w *= X**rng.choice((0, 2))
            r *= X**rng.choice((0, 2))
            diff = u**(2**s)*r-w**(2**s)*p
            rem = diff%f
            columns = [(X**j*rem)%f for j in range(4)]
            det = fmpz_mat([[int(c[i]) for c in columns] for i in range(4)]).det()
            assert det == f.resultant(diff)
            assert (diff(x)-rem(x))%modulus == 0
            # Force a modular equality without forcing polynomial equality.
            alias = rem-(rem(x)%modulus)
            assert alias(x)%modulus == 0 and f.resultant(alias)%modulus == 0
            checks += 1
    print("multiplication determinants, forced modular equalities", checks)


def discriminant(v):
    return 16*v**4-4*v**3-128*v*v+144*v+229


def squarefree(n, primes):
    original = n
    core = 1
    for p in primes:
        if p*p > n:
            break
        if n%p:
            continue
        while n%(p*p) == 0:
            n //= p*p
        if n%p == 0:
            n //= p
            core *= p
    core *= n
    assert core*isqrt(original//core)**2 == original
    return core


def bounds():
    assert max(v*v+3 for v in ROWS) < 2**16
    assert 4*(1+(2**MAX_GAP+1)*HEIGHT) < 4*q.START-1
    assert 4*(1+(2**(MAX_GAP+1)+1)*HEIGHT) >= 4*q.START-1
    assert 5*2**9 <= HEIGHT*56 < 5*2**10
    assert 2**6*3 > 2*HEIGHT and 2**5*5 > 2*HEIGHT
    assert 3**5 < 2**8 and 6**5 < 2**13 and 3**2 > 2**3 and 6**2 > 2**5
    assert 4*(5*(HEIGHT+1)+8*2**25) < 5*(4*q.START-1)
    assert 4*(5*(HEIGHT+1)+13*2**24) < 5*(4*q.START-1)
    primes = q.primes_to(isqrt(max(map(discriminant, ROWS)))+1)
    gaps = {}
    source = Counter()
    for v in ROWS:
        disc = discriminant(v)
        for t in (-1, 1):
            f = polynomial(v, t)
            assert f.resultant(f.derivative()) == disc
            if v < 0:
                assert f(-1) < 0 and f(1) < 0 and f(0) == 1
        core = squarefree(disc, primes)
        assert core > 1
        # disc <= 2^(8+24*height) for a generator. Power both sides to avoid logs.
        via_disc = next((s for s in range(5, 11)
                         if core**(2**s) > 2**(8*2**s+24*HEIGHT)), 11)
        real = 8 if v < 0 else 11
        assert 27**(2**8) > 2**(8*HEIGHT+2*2**8)
        gaps[v] = min(10, via_disc, real)
        source[via_disc, v < 0] += 1
    print("gap and counts", dict(Counter(gaps.values())))
    print("discriminant and real splits", sorted(source.items()))
    print("weakest rows", [v for v in ROWS if gaps[v] == max(gaps.values())])
    return gaps


def small_discriminant(gaps):
    # Primitive polynomial L T^4 + A T^3 + B T^2 + C T + E.
    assert 3**512 > 2**(512+269)
    assert 23**256 > 10**256*2**(4*HEIGHT)
    cores = {1: 257, 5: 7249, 7: 32009, 11: 4393}
    for v, core in cores.items():
        assert core*isqrt(discriminant(v)//core)**2 == discriminant(v)
    for gap, numerator, denominator in ((9, 3, 2), (8, 23, 10)):
        bound = numerator//denominator
        side = 4*numerator//denominator
        middle = 6*numerator//denominator
        matches = Counter()
        survivors = Counter()
        for leading, constant in product(range(1, bound+1), repeat=2):
            z = leading*constant
            for a, b, c in product(range(-side, side+1), range(-middle, middle+1),
                                   range(-side, side+1)):
                if gcd(leading, a, b, c, constant) != 1:
                    continue
                if b < 0 and b*b > 4*z:
                    continue
                # The discriminant equals that of the pair-product resolvent.
                u = a*c-4*z
                w = 4*b*z-constant*a*a-leading*c*c
                disc = b*b*u*u-4*u**3+4*b**3*w-27*w*w-18*b*u*w
                if disc <= 0 or disc*denominator**6 > 256*numerator**6:
                    continue
                for v, core in cores.items():
                    if gap == 9 and v != 1:
                        continue
                    if core*isqrt(disc//core)**2 != disc:
                        continue
                    poly = fmpz_poly([constant, c, b, a, leading])
                    assert int(poly.resultant(poly.derivative())) == leading*disc
                    matches[v] += 1
                    top = numerator**2+z*denominator**2
                    bottom = numerator*denominator
                    value = top**3-b*top**2*bottom+u*top*bottom**2+w*bottom**3
                    if value >= 0:
                        survivors[v] += 1
        print("resolvent gap, before and after", gap, dict(matches), dict(survivors))
        for v in cores:
            if (gap == 8 or v == 1) and not survivors[v]:
                gaps[v] = min(gaps[v], gap)
    print("refined gaps", dict(Counter(gaps.values())))


def packing(gaps):
    for gap in sorted(set(gaps.values()) | {10}):
        active = {0: 0}
        limit = (1 << MAX_GAP)-1
        forbidden = limit ^ ((1 << (gap-1))-1)
        for length in range(1, 121):
            new = {}
            for mask, score in active.items():
                shift = (mask << 1) & limit
                new[shift] = max(new.get(shift, 0), score)
                if not mask & forbidden:
                    new[shift+1] = max(new.get(shift+1, 0), score+1)
            active = new
            blocks, tail = divmod(length, MAX_GAP+gap)
            assert max(active.values()) == gap*blocks+min(gap, tail)
        print("gap, finite states, pure density", gap, len(active), gap/(MAX_GAP+gap))


def exponents():
    stats = Counter()
    for v, a in product(ROWS, (10, 11, 17, 26)):
        t = q.high_sign(v, a%2)
        x = 2**a
        l = x*x
        exponent = 1
        cuts = 0
        for j in range(1, 4*a):
            assert (2*exponent)%l != 0
            exponent *= 2
            bit = 2*a-j
            if bit == a:
                exponent += t
                cuts += 1
            if bit >= 0 and (abs(v) >> bit)&1:
                exponent += 1 if v > 0 else -1
                cuts += 1
            stats["inputs"] += 1
        assert exponent == l*(l+t*x+v)//2 and cuts == 1+abs(v).bit_count() <= 8
        stats["chains"] += 1
    print("signed exponents", dict(stats))


def lower_edge():
    for t in (-1, 1):
        f = polynomial(1, t)
        inv = -X**3-t*X**2-X
        assert X*inv%f == 1
        p = X**128%f
        r = inv**128%f
        assert p*r%f == 1 and (r*X**256-p)%f == 0
        bits = tuple(max(abs(int(c)).bit_length() for c in poly.coeffs()) for poly in (p, r))
        assert max(bits) <= 64
        print("lower alias, t and coefficient bits", t, bits)


def grid(gaps):
    panel = widths()
    assert sum(panel.values()) == 109970845
    counts = Counter()
    for v, size in panel.items():
        counts[gaps[v]] += size
    print("raw labels by gap", dict(counts))
    a = 40*2**21
    assert q.START <= a <= END
    primes = q.primes_to(2**17)
    eligible = [v for v in ROWS if a < q.START+panel[v]]
    survivors = []
    for v in eligible:
        t = q.high_sign(v, a%2)
        inverse = -X**3-t*X**2-v*X
        assert X*inverse-1 == -polynomial(v, t)
        for p in primes:
            r = pow(2, a, p)
            if (r**4+t*r**3+v*r*r+1)%p == 0:
                break
        else:
            survivors.append(v)
    assert survivors and 2**40 < 2**64
    print("alias a, eligible, TF17 survivors", a, len(eligible), survivors)


def exceptional_sources(gaps):
    # A rectangular superset. Include reducible and imprimitive polynomials.
    assert 21**128 > 4**128*2**(4*HEIGHT)
    bound = 256*21**6//4**6
    primes = q.primes_to(isqrt(max(map(discriminant, ROWS)))+1)
    cores = {v: squarefree(discriminant(v), primes) for v in ROWS}
    wanted = sorted({c for c in cores.values() if c <= bound})
    lookup = np.zeros(bound+1, dtype=np.int16)
    for index, core in enumerate(wanted, 1):
        for multiplier in range(1, isqrt(bound//core)+1):
            assert not lookup[core*multiplier**2]
            lookup[core*multiplier**2] = index
    counts = np.zeros(len(wanted)+1, dtype=np.int64)
    total = 0
    a, b, c = np.ogrid[-21:22, -31:32, -21:22]
    for leading, constant in product(range(1, 6), range(-5, 6)):
        if not constant:
            continue
        z = leading*constant
        u = a*c-4*z
        w = 4*b*z-constant*a*a-leading*c*c
        disc = b*b*u*u-4*u**3+4*b**3*w-27*w*w-18*b*u*w
        inv_i = 12*z-3*a*c+b*b
        inv_j = 72*z*b+9*a*b*c-27*leading*c*c-27*constant*a*a-2*b**3
        assert np.array_equal(27*disc, 4*inv_i**3-inv_j**2)
        total += disc.size
        matches = lookup[disc[(disc > 0) & (disc <= bound)]]
        counts += np.bincount(matches, minlength=len(counts))
    by_core = dict(zip(wanted, map(int, counts[1:])))
    candidates = {v: by_core.get(core, 0) for v, core in cores.items()}
    assert all(candidates[v] == 0 for v in ROWS if gaps[v] == 7)
    largest = max(candidates.values())
    print("enumerated, cap, max matches, rows", total, bound, largest,
          [v for v in ROWS if candidates[v] == largest])
    print("nonempty counts", [(v, n) for v, n in candidates.items() if n])
    # Delete sources of distance 7 or 8. Remaining gaps 7 through 20 are forbidden.
    exceptions = 4*(largest+16)
    return D(7)/27+D(9*(7+exceptions))/(4*q.START-1)


def device(rate, winning_rate):
    # Rebuild the frozen schedule from the published depths and allocations.
    samples, fixed, handoff = measured.read()
    primary = mean(samples[1])
    ends = (2, 6, 14, 26, 39, 53, 68, 84, 99, 113, 124)
    slots = (50385, 93278, 173321, 248551, 258571, 268107,
             275748, 281865, 246333, 214503, 82586)
    depths = (52, 56, 59)+(60,)*8
    raw, counts = next((n, c) for mode, bits, n, c in loads(measured.CACHE.read_text())
                       if (mode, bits) == measured.KEY)
    assert raw == 109970845 and sum(counts) == 15993105 and sum(counts[:124]) == 9605893
    plan = []
    for i, (k, end, amount) in enumerate(zip(depths, ends, slots)):
        start = 0 if i == 0 else ends[min(i-1, 2)]
        quota = 92*153*sum(counts[start:end])//(1000*k)
        assert quota == (amount if i < 3 else sum(slots[3:i+1]) if i < 10 else 1952382)
        plan.append((k, end, amount, quota))
    score = measured.verify(counts, plan)[0]
    assert score >= D(".5") and sum(slots) == 2193248
    print("positive T4 square ms, score", 1000*primary, score)
    for ns in (.8, 1):
        elapsed = []
        for ratio in (D(1), rate):
            charges = ratio*primary, fixed, handoff
            years, cpu, gpu, other, squares = calendar(plan, ns, charges)
            assert abs(measured.forward(plan, ns, charges)-years) < D("1e-24")
            assert squares == 730795288547872
            elapsed.append(years)
            print("device phase, elapsed, CPU, GPU, fixed", ns, *(
                round(z, 6) for z in (years, cpu, gpu, other)))
        print("max device saving %, speedup", round(100*(1-elapsed[1]/elapsed[0]), 6),
              round(elapsed[0]/elapsed[1], 6))
    print("last 20 T4 steps ms, fixed days", 20000*primary, fixed/86400)
    mixed = fixed+3*handoff+(2*rate+winning_rate)*primary*(4*q.START-1)
    print("one winner and two full nontrivial paths, days", mixed/86400)
    assert mixed > q.YEAR
    for ratio in (D(1), rate, winning_rate):
        per_slot = ratio*primary*(4*q.START-1)+handoff
        count = int((q.YEAR-fixed)//per_slot)
        chance = 1-(D(".5")-measured.fifo.LOSS)**(D(1)/count)
        print("minimum days, slots, three-slot days, required conditional rate, TF17 lift",
              per_slot/86400, count, (fixed+3*per_slot)/86400, chance,
              chance*(4*q.START+1)/(17*q.EULER))


def pricing(gaps):
    plan = reserve()
    gap = max(gaps.values())
    saving = D(gap)/(gap+MAX_GAP)+D(9*gap)/(4*q.START-1)
    rate = D(1)-saving
    primary, fixed, handoff = CHARGES
    print("compact fraction ceiling", saving, "one CPU test floor years",
          (4*q.START-1)*rate*D(".63234525")/q.YEAR)
    for ns in (.8, 1):
        base = calendar(plan, ns)[0]
        cheap = calendar(plan, ns, (rate*primary, fixed, handoff))[0]
        print("phase, T4 baseline, optimistic floor, max saving %, max speedup", ns,
              round(base, 5), round(cheap, 5), round(100*(1-cheap/base), 6), round(base/cheap, 6))
    print("legacy last 20 squares, us", 20*primary*10**6)
    winning = 1-exceptional_sources(gaps)
    print("minimum fraction retained on a successful path", winning)
    device(rate, winning)


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 52
        unit_checks()
        power_norms()
        gaps = bounds()
        small_discriminant(gaps)
        packing(gaps)
        exponents()
        lower_edge()
        grid(gaps)
        pricing(gaps)
