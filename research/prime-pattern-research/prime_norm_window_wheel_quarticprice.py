"""Certified split fields, exact quartic widths and matched deterministic queues."""

from collections import Counter
from decimal import Decimal as D, localcontext
from itertools import product
from math import gcd, isqrt, prod
from pathlib import Path
from random import Random
from subprocess import run
from time import process_time

from flint import fmpz_mat, nmod_mat, nmod_poly

from prime_norm_window_wheel_exponentfold import PRICE, YEAR
from prime_norm_window_wheel_narrowfold import exact_root, lift, old, primes_to
from prime_norm_window_wheel_quarticrows import (
    END, IDENTITY, START, VALUES, dot, optimize, reduce_poly, row, stop, transform,
)
from prime_norm_window_wheel_signedfold import EULER


VS = [v for v in VALUES if v%3 and v != -1]
WIDTHS = (100, 101, 102)
STAGES = (251, 1 << 14, 1 << 17)
BIN = 4096
LOST = D(".002002")


def odd_part(n):
    return n//(n & -n)


def split_catalog(w, multipliers=VS, *, count=2, attempts=6000, limit=256):
    odd = odd_part(w)
    factors = [p for p in primes_to(2*odd) if (odd*2)%p == 0]
    order = odd << 33
    top = (1 << 64)//order
    active = set(multipliers)
    result = {v: [] for v in active}
    certified = 0
    for j in range(top, top-attempts, -1):
        p = order*j-1
        if pow(2, p-1, p) != 1:
            continue
        root = exact_root(p, order, factors)
        assert (2**33-1)**2 > p
        certified += 1
        for v in list(active):
            polynomial = nmod_poly([1, 0, v%p, 1, 1], p)
            roots = sorted(int(x) for x, _ in polynomial.roots())
            if len(roots) != 4:
                continue
            assert len(set(roots)) == 4
            assert all((x**4+x**3+v*x*x+1) % p == 0 for x in roots)
            result[v].append((p, order, root, roots))
            if len(result[v]) == count:
                active.remove(v)
        if not active or certified == limit:
            break
    ratios = [prod(x[0] for x in fields)/2**(64*count)
              for fields in result.values() if len(fields) == count]
    print("catalog, certified, missing, minimum field ratio", w, certified, sorted(active),
          min(ratios, default=0))
    return result


def twist(p, root, order, n, a, value):
    assert order % (2*n) == 0 and gcd(n, (p-1)//2) == 1
    eta = old.power(root, order//(2*n), p)
    assert old.power(eta, n, p) == (p-1, 0)
    y = value*pow(2, -a, p)%p
    sign = int(pow(y, (p-1)//2, p) != 1)
    real = pow(-y if sign else y, pow(n, -1, (p-1)//2), p)
    h = old.mul((real, 0), eta if sign else old.ONE, p)
    assert old.power(h, n, p) == (y, 0)
    return h, old.mul(eta, eta, p), sign


def mini_channel(p, root, order, n, a, x, digits, e):
    h, zeta, sign = twist(p, root, order, n, a, x)
    powers = [old.power(zeta, i, p) for i in range(n)]
    weights = [old.mul((pow(2, e[i], p), 0), old.power(h, i, p), p) for i in range(n)]
    data = []
    for i, weight in enumerate(weights):
        value = sum(d*x**j for j, d in enumerate(digits[i::n]))%p
        data.append(old.mul(weight, (value, 0), p))
    spec = [old.dot((powers[i*j%n] for j in range(n)), data, p) for i in range(n)]
    assert all(spec[(-j-sign)%n] == (a0, -a1%p) for j, (a0, a1) in enumerate(spec))
    sq = [old.mul(z, z, p) for z in spec]
    outputs = []
    for i, weight in enumerate(weights):
        v = old.dot((powers[-i*j%n] for j in range(n)), sq, p)
        first, second = old.mul(v, old.power(weight, p*p-2, p), p)
        assert second == 0
        outputs.append(first*pow(n*x*x, -1, p)%p)
    return outputs


def miniature(fields, forms, v, t, rng):
    n, a = 4, 29
    e = [(i*a+n-1)//n for i in range(8*n)]
    digits = [rng.randrange(-64, 64) for _ in range(4*n)]
    raw = old.raw(digits, e)
    diagonal = [0]*(8*n)
    for i, d in enumerate(digits):
        if e[2*i] == 2*e[i]:
            diagonal[2*i] = d%2
    truth = [dot(row(w, t, v), raw[i::n]) for w in forms for i in range(n)]
    parity = [dot(row(w, t, v), diagonal[i::n])%2 for w in forms for i in range(n)]
    residues = []
    for p, order, root, values in fields:
        roots = [(x*t)%p for x in values]
        assert all((x**4+t*x**3+v*x*x+1)%p == 0 for x in roots)
        channels = [mini_channel(p, root, order, n, a, x, digits, e) for x in roots]
        vandermonde = nmod_mat([[x**j % p for j in range(4)] for x in roots], p)
        coeffs = vandermonde.inv()*nmod_mat(channels, p)
        direct = [dot(row(w, t, v), raw[i::n])%p for w in IDENTITY for i in range(n)]
        assert [int(x) for x in coeffs.entries()] == direct
        change = nmod_mat([[x%p for x in w] for w in forms], p)
        residues.append([int(x) for x in (change*coeffs).entries()])
    assert lift(residues, [field[0] for field in fields], parity) == truth


def prepare():
    rng = Random(20261220357)
    widths = {v: [] for v in VS}
    plans = {v: optimize(v) for v in VS}
    stats = Counter()
    for w in WIDTHS:
        n = w << 14
        catalog = split_catalog(w)
        for v in VS:
            costs, base = plans[v]
            fields = catalog[v]
            capacity = prod(f[0] for f in fields) if len(fields) == 2 else 0
            end = stop(w, costs[1 if w == 102 else 3], capacity)
            widths[v].append(end-START)
            if end == START:
                continue
            for t in (-1, 1):
                forms = IDENTITY if w == 102 else transform(base, t)
                matrix = fmpz_mat(forms)
                assert abs(matrix.det()) == 1
                inverse = matrix.inv()
                assert max(sum(abs(inverse[i,j]) for j in range(4)) for i in range(4)) <= 4
                assert max(map(abs, reduce_poly([0]*6+[1], t, v))) <= 4096
                miniature(fields, forms, v, t, rng)
                stats["miniature"] += 1
                for p, order, root, values in fields:
                    for value, a in product(values, (START, end-1)):
                        twist(p, root, order, n, a, value*t%p)
                        stats["twists"] += 1
        print("width, raw, active multipliers", w, sum(x[-1] for x in widths.values()),
              sum(x[-1] > 0 for x in widths.values()))
    for v in VS:
        widths[v] += [stop(w, plans[v][0][3])-START for w in (100, 101)]
    lost = [sum(max(0, x[j]-x[2]) for x in widths.values()) for j in (0, 1)]
    print("control deficits", lost, "checks", dict(stats))
    assert not any(lost)
    assert 49 <= START//(102 << 14) and (END-1)//(100 << 14) <= 51
    assert 6*(4*2**128+2**63)+2**85+2**51 < 2**(85+49)
    assert 63*2**85+2**44+2**52 < 2**(44+49)
    return widths


def composition():
    # Newton sums of Y^4 + Y^2 + Y + 1 for the final odd-power check.
    traces = [4, 0, -2, -3]
    for j in range(4, 18):
        traces.append(-traces[j-2]-traces[j-3]-traces[j-4])
    print("Newton traces", [traces[j] for j in (8, 11, 13, 17)])
    assert all(traces[j] for j in (11, 13, 17))
    assert abs(traces[8])**19 > 4**19*65**4
    for q in (5, -5):
        for b in range(-30, 31):
            if b%5 or b%2 == 0 or abs(25-2*b)**5 >= 4**5*65:
                continue
            assert b == 15
            assert all(q**5-5*q**3*b+5*q*b*b+5*q*q*c-5*b*c-5*q for c in range(-6, 7))
    assert all((4*65**0.1 < 7, 4*9**0.2 < 7, 4*65**(1/22) < 5,
                2*65**(1/11) < 3, 4*65**(3/22)/3 < 3))
    for v in VS:
        disc = 16*v**4-4*v**3-128*v*v+144*v+229
        assert disc > 0 and disc%8 == 1
        for d in (1, 3, 5, 17, 51, 101):
            assert d*isqrt(disc//d)**2 != disc


def high_sign(v, parity):
    return (1 if v%3 == 2 else -1)*(-1)**parity


def division_checks():
    from prime_norm_window_wheel_signedfold import divide

    stats = Counter()
    for a, v, base in product((20, 21), VS, (3, 6)):
        x = 1 << a
        t = high_sign(v, a%2)
        modulus = x**4+t*x**3+v*x*x+1
        assert modulus%24 == 17
        # Force both signs of each remainder and both possible trit directions.
        for offset, sign in product(range(base), (-1, 1)):
            value = sign*(x**4//2+offset)
            quotient = divide(value, base, modulus)
            assert 100*abs(quotient) < 51*x**4
            assert (base*quotient-value)%modulus == 0
            stats["ties"] += 2*(value%base) == base
            stats["divisions"] += 1
        for endpoint in (-x*x, -x*x+modulus, -x*x-modulus):
            assert (100*abs(endpoint) < 51*x**4) == (endpoint == -x*x)
    print("division checks", dict(stats))


def verify_probes(offsets, probes, multipliers=VS):
    primes = primes_to(STAGES[-1])[2:]
    stages = [0]*len(STAGES)
    for index, offset in enumerate(offsets):
        a = START+offset
        powers = [(p, pow(2, a, p)) for p in primes]
        for v in multipliers:
            t = high_sign(v, a%2)
            first = next((p for p, x in powers
                          if (x**4+t*x**3+v*x*x+1)%p == 0), STAGES[-1]+1)
            for i, stage in enumerate(STAGES):
                assert probes[stage, v][index] == (first > stage)
                stages[i] += first > stage
    print("direct flags, survivors, final-band removals", len(offsets)*len(multipliers),
          stages, stages[1]-stages[2])
    assert stages[1]-stages[2] >= 2


def census(widths):
    rng = Random(20261220357)
    offsets = [0, END-START-1]+rng.sample(range(1, END-START-1), 22)
    rows = [" ".join(map(str, [v]+widths[v])) for v in VS]
    rows.append(" ".join(map(str, offsets)))
    executable = Path("/tmp") / Path(__file__).stem
    result = run([str(executable)], input="\n".join(rows)+"\n",
                 capture_output=True, text=True, timeout=20, check=True)
    assert not result.stderr
    probes, bins = {}, {}
    for line in result.stdout.splitlines():
        words = line.split()
        if words[0] == "probe":
            stage, i, *flags = map(int, words[1:])
            assert len(flags) == len(offsets)
            probes[stage, VS[i]] = flags
            continue
        stage, i, plan, *values = map(int, words)
        v = VS[i]
        length = widths[v][plan]
        assert len(values) == 2*((length+BIN-1)//BIN)
        assert all(0 <= val <= BIN//2 for val in values)
        bins[stage, plan, v] = list(zip(values[::2], values[1::2]))
    verify_probes(offsets, probes)
    for plan in range(5):
        totals = []
        for stage in STAGES if plan < 3 else STAGES[:1]:
            total = 0
            for v in VS:
                key = stage, plan, v
                length = widths[v][plan]
                if length == 0:
                    bins[key] = []
                    continue
                for j, pair in enumerate(bins[key]):
                    eligible = min(BIN, length-j*BIN)
                    assert pair[0] <= (eligible+1)//2 and pair[1] <= eligible//2
                    total += sum(pair)
                    if stage != 251:
                        earlier = bins[STAGES[STAGES.index(stage)-1], plan, v][j]
                        assert all(x <= y for x, y in zip(pair, earlier))
                    if plan < 2:
                        control = bins[stage, 2, v][j]
                        assert all(x <= y for x, y in zip(pair, control))
                        if (j+1)*BIN <= length or length == widths[v][2]:
                            assert pair == control
            totals.append(total)
        print("plan, counts through each stage", plan, totals)
        if plan >= 3:
            assert totals[0] == (10714295, 19202593)[plan-3]
    return bins


def breakdown(bins, plan, stage):
    groups = [[0, 0, 0] for _ in range((END-START)//BIN)]
    for v in VS:
        pop = abs(v).bit_count()
        for j, pair in enumerate(bins[stage, plan, v]):
            for parity, count in enumerate(pair):
                plus = int(high_sign(v, parity) > 0)+(pop if v > 0 else 0)
                groups[j][0] += count
                groups[j][1] += count*plus
                groups[j][2] += count*(1+pop-plus)
    return groups


def last(j):
    return START+(j+1)*BIN-1


def horizon(groups, factor):
    miss = D(1)
    cutoff = None
    for j, (count, _, _) in enumerate(groups):
        prev = miss
        miss *= (1-factor*17*EULER/(4*last(j)+1))**count
        if cutoff is None and miss <= D(".5")-LOST:
            cutoff = j
            print("first passing bin, endpoint, before, after",
                  j, last(j), f"{1-prev-LOST:.12f}", f"{1-miss-LOST:.12f}")
    print("density, exhausted odds", factor, f"{1-miss-LOST:.12f}")
    if cutoff is None:
        return max(j for j, row in enumerate(groups) if row[0])
    return cutoff


def calendar(groups, cutoff, w, depth):
    selected = groups[:cutoff+1]
    launches, products, divisions = map(sum, zip(*selected))
    squares = sum(row[0]*(4*last(j)-1) for j, row in enumerate(selected))
    squares += 4*last(cutoff)-1
    raw = len(VS)*(END-START)
    setup = D(1000)+D(raw)/1000+D(4**depth)/4_000_000
    transfer = D(8*(raw+launches))/320_000_000_000
    corrections = D(".002")*products+D(".010")*divisions
    replay = D(".015")*(1+max(abs(v).bit_count() for v in VS))
    fixed = setup+transfer+75*86400+launches+1+corrections+replay
    unit = PRICE*128/(144*92)
    time = fixed+squares*w*unit
    control = fixed+squares*102*unit
    radix = {100: 24, 101: 114, 102: 33}
    direct = fixed+squares*unit*w*radix[w]/radix[102]
    print("width, depth, launches, products, divisions, squares", w, depth,
          launches, products, divisions, squares)
    print("years, matched 102, pct saving, speedup, radix years",
          *(f"{x:.6f}" for x in
            (time/YEAR, control/YEAR, 100*(1-time/control), control/time, direct/YEAR)))
    print("break-even us, pass us", f"{(control-time)*10**6/squares:.6f}",
          f"{32*(w << 16)/320000:.6f}")
    return time


def price(bins):
    for plan, w in enumerate(WIDTHS):
        print("pricing", w)
        final = breakdown(bins, plan, STAGES[-1])
        cutoff = horizon(final, D(1))
        horizon(final, D(".5"))
        earlier = breakdown(bins, plan, STAGES[1])
        old_time = calendar(earlier, cutoff, w, 14)
        new_time = calendar(final, cutoff, w, 17)
        print("TF17 vs TF14, years saved, pct, speedup",
              *(f"{x:.6f}" for x in ((old_time-new_time)/YEAR,
                100*(1-new_time/old_time), old_time/new_time)))


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 44
        start = process_time()
        composition()
        division_checks()
        counts = census(prepare())
        price(counts)
        print("Python process CPU, excluding child", round(process_time()-start, 3))

