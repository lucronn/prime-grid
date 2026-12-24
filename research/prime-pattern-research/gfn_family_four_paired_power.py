"""Test shared Euler prefixes, integral two-sign continuations and their precision."""

from collections import Counter
from math import gcd, prod
from statistics import median
from time import perf_counter, process_time

from flint import arb, ctx, fmpz
from gmpy2 import mpz, powmod
import numpy as np

import gfn_family_four_dual_norm as grid
from gfn_family_four_guard_check import center


M = grid.M
N = M//2
Q = prod(grid.FIXED+grid.VARIABLE)
SIGNS = (-1, 1)


def components(x, y, m):
    """Return the two quadratic generators and their ordinary norms."""
    for _ in range(m.bit_length()-1):
        x, y = x*x+2*y*y, 2*x*y
    output = []
    for sign in SIGNS:
        u = x*x+2*y*y+1+sign*2*y
        v = 2*x*y+sign*x
        p = u*u-2*v*v
        assert p % (8*m) == 1 and p % 3
        output.append((u, v, p))
    return output


def floor_log(value, multiple):
    return int((multiple*arb(value).log()/arb(2).log()).floor().unique_fmpz())


def head_size(m, height, high):
    return floor_log(height//high, m)-3


def compare_heads():
    """Time the same common exponent, including the product and both projections."""
    x, y = 924000, 5000
    assert grid.fits(x, y) and x*x-2*y*y >= grid.H_MIN
    for m in (16, 32, 64, 128):
        p, q = (mpz(row[2]) for row in components(x, y, m))
        exponents = [(mod-1)//2 for mod in (p, q)]
        bits = min(e.bit_length() for e in exponents)
        length = head_size(m, grid.H_MIN, grid.HIGH)
        k = bits-length
        head = min(exponents) >> k
        assert head.bit_length() == length

        def direct():
            return powmod(3, head, p), powmod(3, head, q)

        def joint():
            value = powmod(3, head, p*q)
            return value % p, value % q

        expected = direct()
        assert joint() == expected
        for mod, exponent, prefix in zip((p, q), exponents, expected, strict=True):
            tail = exponent-(head << k)
            assert 0 <= tail < (1 << (k+1))
            state = prefix*3**(tail >> k) % mod
            for j in reversed(range(k)):
                state = state*state*(3 if (tail >> j) & 1 else 1) % mod
            assert state == powmod(3, exponent, mod)

        samples = {direct: [], joint: []}
        repeats = max(1, (64//m)**3)
        for trial in range(6):
            for arm in ((direct, joint) if trial % 2 else (joint, direct)):
                cpu, wall = process_time(), perf_counter()
                for _ in range(repeats):
                    observed = arm()
                samples[arm].append(((process_time()-cpu)/repeats, (perf_counter()-wall)/repeats))
                assert observed == expected
        for i, clock in enumerate(("CPU", "wall")):
            left = [pair[i] for pair in samples[direct]]
            right = [pair[i] for pair in samples[joint]]
            wins = sum(b < a for a, b in zip(left, right, strict=True))
            print("Head", m, bits, length, repeats, clock, "median ms, joint/direct, wins",
                  round(median(left)*1000, 6), round(median(right)*1000, 6),
                  round(median(right)/median(left), 6), wins)


def shift(values, j):
    return [-x for x in values[-j:]] + values[:-j]


def root_action(values):
    j = len(values)//4
    return [x-y for x, y in zip(shift(values, j), shift(values, 3*j), strict=True)]


def square(u, v, square_constant=2):
    """Schoolbook square with S²=2 or T²=1 and J^n=-1."""
    n = len(u)
    a, b = [0]*n, [0]*n
    for i in range(n):
        for j in range(n):
            k = (i+j) % n
            sign = 1 if i+j < n else -1
            a[k] += sign*(u[i]*u[j]+square_constant*v[i]*v[j])
            b[k] += sign*2*u[i]*v[j]
    return a, b


def multiply(a, b, minus, plus):
    if minus == plus:
        factor = -3 if minus else 1
        return [factor*x for x in a], [factor*y for y in b]
    d = minus-plus
    return ([-x-2*d*y for x, y in zip(a, root_action(b), strict=True)],
            [-y-d*x for y, x in zip(b, root_action(a), strict=True)])


def carry(u, v, a, b):
    """One simultaneous nearest-quotient correction with radix a+bS."""
    den = a*a-2*b*b
    left, right = [], []
    for x, y in zip(u, v, strict=True):
        left.append((a*x-2*b*y+den//2)//den)
        right.append((a*y-b*x+den//2)//den)
    out_u, out_v = shift(left, 1), shift(right, 1)
    for i in range(len(u)):
        out_u[i] += u[i]-a*left[i]-2*b*right[i]
        out_v[i] += v[i]-b*left[i]-a*right[i]
    return out_u, out_v


def project(u, v, a, b):
    """Evaluate a polynomial at the quadratic radix over the integers."""
    left = right = 0
    for x, y in zip(reversed(u), reversed(v), strict=True):
        left, right = a*left+2*b*right+x, b*left+a*right+y
    return left, right


def agrees(value, generator, target):
    u, v, p = generator
    x, y = value
    x -= target
    return (x*u-2*y*v) % p == 0 and (y*u-x*v) % p == 0


def replay(x, y, m, stats):
    generators = components(x, y, m)
    exponents = [(p-1)//2 for _, _, p in generators]
    a, b = grid.eighth(x, y)
    n = m//2
    u, v = [1]+[0]*(n-1), [0]*n
    targets = [1, 1]
    for c, d, p in generators:
        stats["prime"] += int(fmpz(p).is_prime())
        stats["noncyclic"] += gcd(c, d) > 1
    for j in reversed(range(max(e.bit_length() for e in exponents))):
        bits = [(e >> j) & 1 for e in exponents]
        for i, (_, _, p) in enumerate(generators):
            targets[i] = targets[i]**2*(-3 if bits[i] else 1) % p
        raw = square(u, v)
        if bits[0] != bits[1]:
            fault = project(*multiply(*raw, *reversed(bits)), a, b)
            assert all(not agrees(fault, gen, target)
                       for gen, target in zip(generators, targets, strict=True))
            stats["swapped"] += 1
        u, v = multiply(*raw, *bits)
        for _ in range(2):
            u, v = carry(u, v, a, b)
        assert max(map(abs, u+v)) <= a+2*b
        value = project(u, v, a, b)
        assert all(agrees(value, gen, target)
                   for gen, target in zip(generators, targets, strict=True))
        stats["projections"] += 2
    for (_, _, p), e, state in zip(generators, exponents, targets, strict=True):
        assert e % 2 == 0 and state == pow(3, e, p)
        stats["endpoints"] += 1


def replay_panel():
    cases = [(6, 1, 8), (6, 13, 8), (6, 14, 8), (14, 6, 8), (14, 7, 8),
             (22, 9, 8), (8, 2, 16), (48, 2, 16), (12, 12, 32)]
    fresh = [(x, 1, m) for x in range(30, 38, 2) for m in (8, 16, 32)]
    for label, rows in (("pilot", cases), ("fresh", fresh)):
        stats = Counter()
        for row in rows:
            replay(*row, stats)
        print("Paired", label, dict(stats))


def lower_masses(trials, peak):
    """Downward dyadic masses for a fair sum, truncated after 16 standard deviations."""
    half = trials//2
    lower = peak
    result = {2*half-trials: lower}
    for i in range(half+1, half+8193):
        lower = lower*(trials+1-i)//i
        delta = 2*i-trials
        result[delta] = result[-delta] = lower
    return sorted(result.items())


def lower_tail(masses, d):
    """One-sided lower numerator for U+2V >= d, linear in the two support sizes."""
    i = len(masses)
    total = tail = 0
    for v, weight in masses:
        while i and masses[i-1][0]+2*v >= d:
            i -= 1
            tail += masses[i][1]
        total += tail*weight
    return total


def joint_guard():
    """A necessary half-width on a two-plane midpoint input, with parity free."""
    scale, peak, _ = center()
    m = N//2
    assert m == 1 << 20
    # For even m the two central masses with m-1 trials equal the m-trial mass.
    odd = lower_masses(m, peak)
    even = lower_masses(m-1, peak)
    budget = arb(2)/10**11

    def estimate(d):
        # The global flip costs a factor two, cancelling the two tail signs.
        marginal = arb(m)*(lower_tail(odd, d)+lower_tail(even, d))/scale**2
        t = arb(d)/(5*m)
        joint = 4*(-2*t*d+5*m*t*t+17*m*t**4/2).exp()
        debit = (N*(N-1)//2)*joint/2
        return marginal-debit, debit

    lo, hi = 18000, 21000
    while hi-lo > 1:
        mid = (lo+hi)//2
        if estimate(mid)[0] > budget:
            lo = mid
        else:
            hi = mid
    bound, debit = estimate(lo)
    assert bound > budget and estimate(hi)[0] < budget
    assert N*(3*grid.UPPER+3)*2**100 < grid.H_MIN**8
    print("Two-plane threshold, lower, debit, next lower", lo, bound.str(12),
          debit.str(9), estimate(hi)[0].str(12))
    return lo


def guard_fits(a, b, d):
    """The lower bound includes a 2^-100 predecessor allowance in units of A²+2B²."""
    return ((d << 99)-1)*(a*a+2*b*b) < Q << 100


def alternate_guard():
    """Sufficient centered interval for the T²=1 basis, with known parity."""
    draws = 1 << 16
    attempts = (1 << 20)+683
    mean = arb(4)/draws+arb(1)/(4*draws**2)
    moment = (arb(1)/4+arb(1)/(4*draws**2))**2+arb(2)/draws
    variance = 4*N*moment
    cap = 2*(1+mean)
    budget = arb(2)/10**11

    def loss(width):
        margin = width-4-2*N*mean
        return 4*N*attempts*(-margin**2/(2*variance+2*cap*margin/3)).exp()

    low, high = 7000, 9000
    while high-low > 1:
        mid = (low+high)//2
        if loss(mid) < budget:
            high = mid
        else:
            low = mid
    assert loss(high) < budget < loss(low)
    bound = arb(grid.UPPER)/grid.H_MIN**8
    assert 3*Q*bound**3/(1-bound) < arb(2)**-100
    assert arb(2)**-19+arb(2)**-100 < arb(1)/(2*draws)
    print("Alternative sufficient width, loss, previous loss", high, loss(high).str(12), loss(low).str(12))
    return high


def orbit_guard(split):
    """One joint tail on each output. The normalized orbit has three matchings."""
    draws = 65536
    states = (1 << 20)+683
    half = arb(1)/(2*draws)
    change = (1+2*half)/draws+arb(1)/draws**2
    mean = half**2+change
    second = (arb(1)/4+half**2)**2+2*change
    cross = half**2+2*change
    ratio = arb(3).sqrt()
    if split:
        variance = (N//8)*4*(8*second+32*(cross+mean**2))
        cap = 8*ratio*(1+mean)
    else:
        variance = (N//8)*4*(8*second+184*cross)
        cap = 16*ratio*(1+mean)

    def loss(width):
        margin = width-16*ratio-2*N*ratio*mean
        return 4*N*states*(-margin**2/(2*variance+2*cap*margin/3)).exp()

    low, high = 7000, 10000
    budget = arb(2)/10**11
    while high-low > 1:
        mid = (low+high)//2
        if loss(mid) < budget:
            high = mid
        else:
            low = mid
    assert loss(high) < budget < loss(low)
    print("Orbit sufficient width, loss, previous loss", high, loss(high).str(12), loss(low).str(12))
    return high


def gaussian_guard():
    """Tilt ambiguous coordinates once and bound the resulting bilinear moments."""
    t = arb(144)/10000
    p = arb(1)/65536
    k = 2*arb(3).sqrt()
    tilt = 2/(1+(-t*k).exp())
    block = t*t/(1-3*t*t/4)+8*k*t*(p*tilt)**2/(1-t*k/4)
    log_union = arb(4*N*((1 << 20)+683)).log()+8*k*t+2*N*p*(tilt-1)+(N//8)*block
    budget = arb(2)/10**11
    threshold = (log_union-budget.log())/t
    width = int(threshold.ceil().unique_fmpz())
    risk = (log_union-t*width).exp()
    assert risk < budget < (log_union-t*(width-1)).exp()
    print("Gaussian threshold, width, loss", threshold.str(17), width, risk.str(12))
    return width


def orbit_check():
    """Check all coefficient matchings with distinct test values on both input planes."""
    rng = np.random.default_rng(20261223309)
    checks = Counter()
    for j in (1, 2, 4, 8, 16):
        n = 4*j
        a, b = 23, 7
        c, d = a*a+2*b*b, 2*a*b
        u, v = rng.integers(-100, 101, size=(2, n)).tolist()
        expected = square(*pair_action(u, v, a, b), 1)
        for target, values in enumerate(expected):
            for k, exact in enumerate(values):
                result = 0
                used = set()
                for first in range(j):
                    second = (k-first) % j
                    if first > second:
                        continue
                    assert first not in used and second not in used
                    used.update((first, second))
                    weight = 1 if first == second else 2
                    edges = set()
                    for shift_by, plane, factor in ((0, target, c), (j, 1-target, d),
                                                    (3*j, 1-target, -d)):
                        for left in range(first, n, j):
                            right = (k-shift_by-left) % n
                            assert right % j == second
                            wrap = -1 if (left+right+shift_by)//n % 2 else 1
                            for side in (0, 1):
                                edges.add((side, left, side ^ plane, right))
                                x = (u, v)[side][left]
                                y = (u, v)[side ^ plane][right]
                                result += weight*wrap*factor*x*y
                    assert len(edges) == 24
                    if weight == 2:
                        parity = ((k-first-second)//j+target) % 2
                        classes = Counter()
                        for side, left, other, right in edges:
                            color = side ^ ((left//j) % 2)
                            assert color ^ parity == other ^ ((right//j) % 2)
                            classes[color] += 1
                        assert classes == {0: 12, 1: 12}
                        assert set(Counter((s, x) for s, x, _, _ in edges).values()) == {3}
                        assert set(Counter((s, x) for _, _, s, x in edges).values()) == {3}
                    checks["fixed" if weight == 1 else "paired"] += 1
                assert result == exact and len(used) == j
                checks["outputs"] += 1
    print("Orbit replay", dict(checks))


def orbit_fits(a, b, width):
    credit = 995*Q-1000*N*(4*(a+2*b)+2)
    squared = (a*a+2*b*b)**2+8*a*a*b*b
    return credit > 0 and (1000*width)**2*squared < credit**2


def alternate_fits(a, b, width):
    radius = a+2*b
    peak = width*(a*a+2*b*b+4*a*b)+N*(4*radius+2)
    return 1000*peak < 995*Q


def pair_action(u, v, a, b):
    """Multiply by a+bWT with T²=1."""
    return ([a*x+b*y for x, y in zip(u, root_action(v), strict=True)],
            [a*y+b*x for y, x in zip(v, root_action(u), strict=True)])


def alternate_carry(u, v, a, b, draws):
    """Apply the two-term reciprocal with exact floors and reused 16-bit midpoints."""
    den = a*a-2*b*b
    x, y = pair_action(u, v, a, -b)
    s, t = pair_action(shift(x, 1), shift(y, 1), a, -b)

    def rounded(first, second, table):
        return [((den*r+w)*131072+mid*den**2)//(den**2*131072)
                for r, w, mid in zip(first, second, table, strict=True)]

    left, right = rounded(x, s, draws[0]), rounded(y, t, draws[1])
    p, q = pair_action(left, right, a, b)
    return ([z-w+r for z, w, r in zip(u, p, shift(left, 1), strict=True)],
            [z-w+r for z, w, r in zip(v, q, shift(right, 1), strict=True)])


def alternate_value(u, v, a, b, sign):
    # T = -sign in the sign quotient.
    digits = [x-sign*y for x, y in zip(u, v, strict=True)]
    return project(digits, [0]*len(u), a, b)


def lane_checks():
    """Check conjugacy of carry actions and both square channels at split field roots."""
    rng = np.random.default_rng(20261223310)
    a, b = grid.eighth(924000, 5000)
    projections = maps = 0
    for n in (4, 8, 16):
        j = n//4
        for column in range(2*n):
            basis = [int(i == column) for i in range(2*n)]
            u, v = basis[:n], basis[n:]
            for sign in SIGNS:
                # Swap the two planes on odd quarters.
                p, q = pair_action(u, v, a, sign*b)
                for side in (0, 1):
                    old = [(u, v)[side ^ ((i//j) % 2)][i] for i in range(n)]
                    new = [(p, q)[side ^ ((i//j) % 2)][i] for i in range(n)]
                    assert new == [a*x+sign*b*y for x, y in zip(old, root_action(old), strict=True)]
                    maps += n
        u, v = rng.integers(-10**8, 10**8, size=(2, n)).tolist()
        first, second = square(u, v, 1)
        for q in grid.VARIABLE+grid.FIXED:
            assert (q-1) % (2*n) == 0
            z = next(w for w in (pow(r, (q-1)//(2*n), q) for r in range(2, 100))
                     if pow(w, n, q) == q-1)
            for k in range(1, 2*n, 2):
                t = pow(z, k, q)
                for sign in SIGNS:
                    original = result = 0
                    for i in reversed(range(n)):
                        original = (t*original+u[i]+sign*v[i]) % q
                        result = (t*result+first[i]+sign*second[i]) % q
                    assert original*original % q == result
                    projections += 1
    print("Conjugate carry entries, split square evaluations", maps, projections)


def alternate_panel():
    rng = np.random.default_rng(20261223308)
    x, y = 924000, 5000
    a, b = grid.eighth(x, y)
    assert a+2*b <= grid.UPPER
    stats = Counter()
    for m in (8, 16, 32):
        n = m//2
        generators = components(x, y, m)
        exponents = [(p-1)//2 for _, _, p in generators]
        draws = (2*rng.integers(0, 65536, size=(2, n))+1).tolist()
        u, v = [1]+[0]*(n-1), [0]*n
        states = [1, 1]
        for j in reversed(range(max(e.bit_length() for e in exponents))):
            minus, plus = [(e >> j) & 1 for e in exponents]
            for i, (_, _, p) in enumerate(generators):
                states[i] = states[i]**2*(3 if (exponents[i] >> j) & 1 else 1) % p
            one, two = square(u, v, 1)
            assert max(map(abs, one+two))*1000 < 995*Q
            diagonal, cross = 1+minus+plus, minus-plus
            if cross:
                damaged = [diagonal*r-cross*s for r, s in zip(one, two, strict=True)]
                wrong = [diagonal*s-cross*r for r, s in zip(one, two, strict=True)]
                for i, sign in enumerate(SIGNS):
                    value = alternate_value(damaged, wrong, a, b, sign)
                    assert not agrees(value, generators[i], states[i])
                stats["swapped"] += 1
            u = [diagonal*r+cross*s for r, s in zip(one, two, strict=True)]
            v = [diagonal*s+cross*r for r, s in zip(one, two, strict=True)]
            u, v = alternate_carry(u, v, a, b, draws)
            assert max(map(abs, u+v)) <= a+2*b+1
            for i, sign in enumerate(SIGNS):
                value = alternate_value(u, v, a, b, sign)
                assert agrees(value, generators[i], states[i])
                stats["projections"] += 1
        for (_, _, p), e, state in zip(generators, exponents, states, strict=True):
            assert state == pow(3, e, p)
            stats["endpoints"] += 1
    print("Alternative replay", dict(stats))


def prefix_bounds(heights):
    """Certify a circular spacing of log mantissas without constructing the powers."""
    scale = 1 << 64
    coefficient = (2*M*scale)/arb(2).log()
    # Enclose every logarithm before truncating it to a 64-bit fractional code.
    codes = []
    for height in heights.tolist():
        code = int((coefficient*arb(height).log()).floor().unique_fmpz())
        codes.append(code % scale)
    codes.sort()
    edge = min(codes[0], scale-codes[-1])
    gap = min(codes[0]+scale-codes[-1], min(y-x for x, y in zip(codes, codes[1:])))
    assert min(edge, gap) > 4
    # The logarithm of the perturbation of E0 is less than a tick in magnitude.
    limit = 2
    while ((gap-3) << (limit-1))*69 < 100*scale:
        limit += 1
    assert ((gap-3) << (limit-1))*69 >= 100*scale
    lower = head_size(M, grid.H_MIN, grid.HIGH)
    upper = floor_log(grid.HIGH, M)+22
    shortest = floor_log(grid.H_MIN, 2*M)
    longest = floor_log(grid.HIGH, 4*M)
    assert upper < (longest+100)//4
    print("Unique heights, edge, gap, distinct-H prefix at most", len(codes), edge, gap, limit-1)
    print("Target bits min/max, common head lower, same-H literal limit", shortest, longest, lower, upper)
    print("Head fraction lower", (lower-1)/(longest-1))
    return limit-1


def price(label, jobs, pairs, max_prefix):
    """An equal-height comparison at the same hypothetical log failure target."""
    quota = 1_540_626
    saved = jobs//85
    needed = .01*quota-saved
    assert 0 < needed < pairs
    print(label, "jobs, pairs, price for 1% head-only / full, optimistic one-price %", jobs, pairs,
          round(2-needed/(max_prefix*pairs), 7), round(2-needed/pairs, 7),
          round(100*(saved+max_prefix*pairs)/quota, 7))


def census(d, width, joint, split, gaussian):
    records = grid.by_pairs(grid.initial_grid())
    keys = grid.sieve_keys(records, True)
    live = np.ones((2, len(records)), dtype=bool)
    for q in range(8*M+1, 2**36, 8*M):
        if fmpz(q).is_prime():
            grid.apply_prime(live, keys, q)
    assert live.sum(axis=1).tolist() == [356826, 356171]
    sharp = records[:, 2].astype(bool)
    assert int(live[:, sharp].sum()) == 522062
    x, y = records[:, :2].astype(np.int64).T
    heights = np.abs(x*x-2*y*y)
    distinct, ids = np.unique(heights, return_inverse=True)
    limit = prefix_bounds(distinct)
    assert limit < 64
    passed = np.zeros(len(records), dtype=bool)
    sufficient = np.zeros(len(records), dtype=bool)
    orbit = np.zeros(len(records), dtype=bool)
    refined = np.zeros(len(records), dtype=bool)
    combined = np.zeros(len(records), dtype=bool)
    for i in np.flatnonzero(sharp & live.all(axis=0)):
        a, b = grid.eighth(int(x[i]), int(y[i]))
        passed[i] = guard_fits(a, b, d)
        sufficient[i] = alternate_fits(a, b, width)
        orbit[i] = orbit_fits(a, b, joint)
        refined[i] = orbit_fits(a, b, split)
        combined[i] = orbit_fits(a, b, gaussian)
    print("Necessary S, sufficient T, both", int(passed.sum()), int(sufficient.sum()),
          int((passed & sufficient).sum()))

    print("Orbit, overlap, combined, combined outside S", int(orbit.sum()), int((orbit & sufficient).sum()),
          int((orbit | sufficient).sum()), int(((orbit | sufficient) & ~passed).sum()))
    assert np.all(refined[orbit])
    print("Refined, overlap, combined, combined outside S", int(refined.sum()), int((refined & sufficient).sum()),
          int((refined | sufficient).sum()), int(((refined | sufficient) & ~passed).sum()))
    assert np.all(combined[sufficient | refined | passed])
    print("Gaussian pairs and pairs outside S", int(combined.sum()), int((combined & ~passed).sum()))
    # For each H, (m/2)log2 H+22 bits divided by floor(2m log2 H)-1 steps.
    max_prefix = .250001
    assert 23*10**6 < floor_log(grid.H_MIN, 2*M)-1
    for label, mask in (("raw", np.ones_like(live)), ("spectral", live),
                        ("integral", live & sharp), ("guard pairs", live & passed),
                        ("sufficient pairs", live & combined)):
        count = mask.sum(axis=0)
        population = int(count.sum())
        pairs = int((count == 2).sum())
        groups = np.bincount(ids, weights=count).astype(np.int64)
        saved = int(groups.sum()-np.count_nonzero(groups))
        print(label, "signed, pairs, singleton signs, groups, maximum group, repeated jobs",
              population, pairs, population-2*pairs, int(np.count_nonzero(groups)),
              int(groups.max()), saved)
        if label != "raw":
            price(label, population, pairs, max_prefix)
        if label == "integral":
            price("integral with guard", population, int(passed.sum()), max_prefix)
            price("integral with alternative", population, int(combined.sum()), max_prefix)
            gap = saved-pairs
            print("Extra head fraction from repeated heights", gap*max_prefix/population)
        if label in ("spectral", "integral"):
            print(label, "all equal-H groups at one price, saving %",
                  100*(population//85+saved*max_prefix)/1_540_626)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable all replay checks")
    ctx.prec = 160
    grid.certified_bounds()
    replay_panel()
    compare_heads()
    lane_checks()
    alternate_panel()
    orbit_check()
    census(joint_guard(), alternate_guard(), orbit_guard(False), orbit_guard(True), gaussian_guard())
