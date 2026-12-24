"""Dual CM certificates and a geometry test for a dyadic real quadratic norm."""

from array import array
from collections import Counter
from math import gcd, isqrt, prod
from time import perf_counter, process_time

import numpy as np
from flint import arb, ctx, fmpz

from gfn_discovery_parity_check import RATIO
from gfn_discovery_rotated_carry import FIXED, VARIABLE


CURVES = ((0, -1), (4, 2))
M = 1 << 22
H_MIN = 833_544_587_590
HIGH = 951_426
UPPER = isqrt(prod(VARIABLE+FIXED)//RATIO)


def candidate(s, a, b, m, sign):
    """Compute the defining real norm and two independent integral representations."""
    x, y = s*a, s*b
    for _ in range(m.bit_length()-1):
        x, y = x*x+2*y*y, 2*x*y
    constant = x*x+2*y*y+2*sign*y+1
    linear = 2*x*y+sign*x
    p = constant*constant-2*linear*linear
    k, t = (s*s*abs(a*a-2*b*b))**m, 2*sign*y
    assert k == x*x-2*y*y and p == k*k+1+2*t*(1-k)+2*t*t
    assert p == (1+t)**2+(k-t)**2 == (1-k+t)**2+2*x*x
    assert p % (8*m) == 1 and (p-1) % s == 0
    assert p % 3 and (m == 2 or p % 3 == (1 if gcd(s*a, s*b) % 3 == 0 else 2))
    return p, (1+t, 1-k+t), gcd(x, 2*y)


def add(left, right, curve, p):
    """Affine group operations used only by the prover on a known prime."""
    if left is None:
        return right
    if right is None:
        return left
    a, b = curve
    x, y = left
    u, v = right
    if x != u:
        slope = (v-y)*pow(u-x, -1, p) % p
    elif (v+y) % p == 0:
        return None
    else:
        slope = (3*x*x+2*a*x+b)*pow(2*y, -1, p) % p
    z = (slope*slope-a-x-u) % p
    return z, (slope*(x-z)-y) % p


def multiple(k, point, curve, p):
    value = None
    for bit in bin(k)[2:]:
        value = add(value, value, curve, p)
        if bit == "1":
            value = add(value, point, curve, p)
    return value


def affine_independent(point, curve, p, ell):
    """On the known prime, compare the image with every multiple up to sign."""
    x, _ = point
    if x == 0:
        return False
    image = -x if curve == CURVES[0] else -(x*x+4*x+2)*pow(2*x, -1, p)
    return all(multiple(j, point, curve, p)[0] != image % p
               for j in range(1, ell//2+1))


def witness(p, curve, real, ell, power, counts):
    """Project a prime-field point to the ell-primary component, then trim its order."""
    a, b = curve
    order = p+1-2*real
    assert real % 4 == 1 and order % (power*power) == 0 and order % 8 == 0
    unit = order
    while unit % ell == 0:
        unit //= ell
    for x in range(1, 257):
        rhs = x*(x*x+a*x+b) % p
        if pow(rhs, (p-1)//2, p) != 1:
            continue
        y = int(fmpz(rhs).sqrtmod(p))
        point = multiple(unit, (x, y), curve, p)
        last = multiple(power//ell, point, curve, p)
        if last is None:
            continue
        while (smaller := multiple(ell, last, curve, p)) is not None:
            point = multiple(ell, point, curve, p)
            last = smaller
        assert multiple(power, point, curve, p) is None
        if not affine_independent(last, curve, p, ell):
            assert not valid_order(point, curve, p, ell, power)
            counts["dependent rejected"] += 1
            continue
        return point, x
    raise AssertionError("point search exhausted")


def ladder(k, start, curve, p):
    """Verifier using only projective abscissas and a known affine difference."""
    a, b = curve

    def twice(point):
        x, z = point
        return (x*x-b*z*z)**2 % p, 4*x*z*(x*x+a*x*z+b*z*z) % p

    left = (start, 1)
    right = twice(left)
    for bit in bin(k)[3:]:
        x, z = left
        u, v = right
        joined = (x*u-b*z*v)**2 % p, start*(x*v-u*z)**2 % p
        if bit == "0":
            left, right = twice(left), joined
        else:
            left, right = joined, twice(right)
    return left


def valid_order(point, curve, p, ell, power):
    """Check the order and independence in every reduction of the proposed prime."""
    if point is None:
        return False
    a, b = curve
    x, y = point
    if (y*y-x*(x*x+a*x+b)) % p or gcd(2*b*(a*a-4*b)*x, p) != 1:
        return False
    u, v = ladder(power, x, curve, p)
    r, z = ladder(power//ell, x, curve, p)
    if v != 0 or gcd(u*z, p) != 1:
        return False
    if ell == 2:
        return gcd(r, p) == 1

    d = 1 if curve == CURVES[0] else 2
    if pow(-d, (ell-1)//2, ell) != 1:
        return True
    root = int(fmpz(-d % ell).sqrtmod(ell))
    w, t = ladder(root*(power//ell), x, curve, p)
    if d == 1:
        return gcd(w*z+t*r, p) == 1
    return gcd(2*r*z*w+(r*r+4*r*z+2*z*z)*t, p) == 1


def orders(s, a, m, extended):
    """The known prime powers in the certificate. Only s up to 32 in the panels."""
    if not extended:
        return [(s, s**m)]
    result = []
    for ell in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
        exponent = m//2 if ell == 2 and a % 2 == 0 else 0
        while s % ell == 0:
            s //= ell
            exponent += m
        if exponent:
            result.append((ell, ell**exponent))
    assert s == 1
    return result


def panel(extended):
    stats = Counter()
    for m in (2, 4, 8):
        counts = Counter()
        for s in (range(1, 33) if extended else (7, 23, 31)):
            for a in range(1, 13):
                powers = orders(s, a, m, extended)
                f = prod(power for _, power in powers)
                for b in range(1, 10):
                    if extended:
                        if s*a % 2 or gcd(a, b) != 1:
                            continue
                    elif a % 2 or gcd(a, b) % 3 == 0 or (a*a-2*b*b) % s == 0:
                        continue
                    for sign in (-1, 1):
                        p, reals, common = candidate(s, a, b, m, sign)
                        assert common % f == 0
                        if extended:
                            assert common == f
                        if f**8 <= 256*p:
                            continue
                        counts["cases"] += 1
                        prime = bool(fmpz(p).is_prime())
                        expected = 1 if p % 3 == 1 else p-1
                        counts["positive sign"] += expected == 1
                        passed = pow(3, (p-1)//2, p) == expected
                        counts["Euler survivors"] += passed
                        if not prime:
                            continue
                        assert passed
                        counts["primes"] += 1
                        for curve, real in zip(CURVES, reals, strict=True):
                            for ell, power in powers:
                                point, attempts = witness(p, curve, real, ell, power, counts)
                                assert valid_order(point, curve, p, ell, power)
                                smaller = multiple(ell, point, curve, p)
                                assert not valid_order(smaller, curve, p, ell, power)
                                x, y = point
                                assert not valid_order((x, y+1), curve, p, ell, power)
                                counts["point orders"] += 1
                                counts["faults"] += 2
                                stats["largest x"] = max(stats["largest x"], attempts)
                        stats["largest bits"] = max(stats["largest bits"], p.bit_length())
        assert counts["primes"]
        if extended:
            assert counts["dependent rejected"]
        print("Expanded" if extended else "Original", "m", m, dict(counts))
    print("Panel maxima", dict(stats))


def single_curve_controls():
    # Each composite has one valid large-order certificate and satisfies the size gate.
    examples = ((31, ((192076993, -7687, 11532), (118195313, -7687, 7688))),
                (23, ((60432961, -6347, 3174), (6711953, -2115, 1058))))
    for d, (s, factors) in enumerate(examples, 1):
        curve = CURVES[d-1]
        f = s*s
        p = prod(q for q, _, _ in factors)
        assert p % 3 == 2 and f**8 > 256*p and not fmpz(p).is_prime()
        coords = [0, 0]
        for q, x, y in factors:
            assert q % 16 == 1 and fmpz(q).is_prime() and x*x+d*y*y == q
            point, _ = witness(q, curve, x, s, f, Counter())
            scale = (p//q)*pow(p//q, -1, q)
            coords = [(a+b*scale) % p for a, b in zip(coords, point, strict=True)]
        assert valid_order(coords, curve, p, s, f)
        print("Single curve control", d, p, f, coords)


def certified_bounds():
    """Enclose the prize threshold, geometric cutoff and Hasse comparison."""
    ctx.prec = 160
    threshold = arb(10).log()*99_999_999
    eps = arb(2)**-100
    assert 2*M*arb(H_MIN-1).log()+(1+eps).log() < threshold
    assert 2*M*arb(H_MIN).log()+(1-eps).log() > threshold
    assert (HIGH-1)**8 <= UPPER < HIGH**8
    # w = c*s^2. For G/c < w the log margin is at least 2M/w.
    assert arb(2*M)/1151**2 > arb(512).log()
    assert arb(2*M)*(arb(1151)**4/992960**2).log() > arb(512).log()
    print("Minimum H, excluded upper root, maximum radix", H_MIN, HIGH, UPPER)


def eighth(x, y):
    for _ in range(3):
        x, y = x*x+2*y*y, 2*x*y
    return x, y


def fits(x, y):
    """Exact comparison (x+y sqrt(2))^8 <= UPPER for positive coefficients."""
    u, v = eighth(x, y)
    return UPPER >= u and (UPPER-u)**2 >= 2*v*v


def initial_rows(s, height, high, b_max, pilot=False):
    """At fixed s,b the two signs of the norm give two intervals in even a."""
    first = (height-1)//(s*s)+1
    last = min(s*s-1, high*high//(s*s))
    counts = Counter()
    for b in range(1, b_max+1):
        square = 2*b*b
        for bottom, top in ((square+first, square+last), (square-last, square-first)):
            if top < 4:
                continue
            start = isqrt(max(bottom-1, 0))//2*2+2
            stop = isqrt(top)
            if not pilot:
                stop = min(stop, high//s-isqrt(square))
            for a in range(start, stop+1, 2):
                if not (a % 3 or b % 3):
                    continue
                if not pilot and not fits(s*a, s*b):
                    continue
                if (a*a-square) % s == 0:
                    counts["excluded"] += 2
                    continue
                counts["spectral"] += 2
                if not pilot:
                    u, v = eighth(s*a, s*b)
                    counts["integral"] += 2*(u+2*v <= UPPER)
    return counts


def initial_grid():
    pilot = (967, 983, 991, 1031, 1039, 1063, 1087, 1103, 1151)
    assert all(s % 8 == 7 and fmpz(s).is_prime() for s in pilot)
    # Bound a+b sqrt(2) by 30000 and hence the smaller conjugate away from 2.
    assert isqrt(2*10000**2+(992960//min(pilot))**2)+1+14143 < 30000
    assert 913000**2 > 2*max(pilot)*30000
    counts = [initial_rows(s, 913000**2, 992960, 10000, True) for s in pilot]
    print("Pilot by s and totals", [row["spectral"] for row in counts], dict(sum(counts, Counter())))
    by_rows = {}
    for s in range(isqrt(isqrt(H_MIN))+1, largest_s()+1):
        if s % 8 == 7 and fmpz(s).is_prime():
            by_rows[s] = initial_rows(s, H_MIN, HIGH, HIGH//s)
    print("Initial by rows", len(by_rows), dict(sum(by_rows.values(), Counter())))
    return by_rows


def largest_s():
    # Difference between the large and absolute small conjugates is at least 2s.
    return (HIGH*HIGH-H_MIN)//(2*HIGH)


def by_pairs(initial):
    """Solve both endpoint inequalities for s. Store each primitive pair only once."""
    smallest = isqrt(isqrt(H_MIN//4))+1
    largest = largest_s()
    original = Counter()
    totals = Counter()
    records = array("I")
    for a in range(1, HIGH//smallest+1):
        c = 2 if a % 2 == 0 else 1
        # Keep the remainder of HIGH/smallest until after squaring.
        b_max = isqrt((HIGH-smallest*a)**2//(2*smallest*smallest))
        for b in range(1, b_max+1):
            norm = abs(a*a-2*b*b)
            lo = max(isqrt(norm//(c*c)), isqrt((H_MIN-1)//norm))+1
            if lo > largest or not fits(lo*a, lo*b):
                continue
            hi = min(largest, int(HIGH/(a+b*2**.5))+1)
            while not fits(hi*a, hi*b):
                hi -= 1
            assert hi >= lo and (hi == largest or not fits((hi+1)*a, (hi+1)*b))
            u, v = eighth(a, b)
            sharp = isqrt(isqrt(isqrt(UPPER//(u+2*v))))
            ordinary = isqrt(norm)+1
            primitive = gcd(a, b) == 1
            for s in range(lo, hi+1):
                if s >= ordinary:
                    totals["all presentations"] += 2
                    if not s*a % 2:
                        totals["even presentations"] += 2
                    if s in initial and not a % 2 and (a % 3 or b % 3) and norm % s:
                        original[s] += 2
                        totals["original integral"] += 2*(s <= sharp)
                if primitive and not s*a % 2:
                    records.extend((s*a, s*b, int(s <= sharp), int(s >= ordinary)))
    assert original == Counter({s: row["spectral"] for s, row in initial.items()})
    assert totals["original integral"] == sum(row["integral"] for row in initial.values())
    print("Original contributing s, maximum, inventory", len(original), max(original.values()), dict(totals))
    assert records.itemsize == 4
    return np.frombuffer(records, dtype=np.uint32).reshape(-1, 4)


def by_rows():
    """Independent primitive count with s fixed and the larger coordinate bounded."""
    counts = Counter()
    for s in range(isqrt(isqrt(H_MIN//4))+1, largest_s()+1):
        least = (H_MIN+s*s-1)//(s*s)
        # The smaller of a and b sqrt(2) cannot exceed this bound.
        limit = (HIGH**2-H_MIN)//(2*HIGH*s)
        b_limit = isqrt((HIGH**2-H_MIN)**2//(2*(2*HIGH*s)**2))
        for b in range(1, HIGH//s+1):
            square = 2*b*b
            max_a = HIGH//s-isqrt(square)
            if b > b_limit:
                max_a = min(max_a, limit)
            if max_a < 1:
                break
            for low, high in ((square+least, square+4*s*s-1), (square-4*s*s+1, square-least)):
                if high < 1 or low > max_a**2:
                    continue
                for a in range(isqrt(max(0, low-1))+1, min(max_a, isqrt(high))+1):
                    if s*a % 2 or gcd(a, b) != 1:
                        continue
                    norm = abs(a*a-square)
                    if a % 2 and norm >= s*s:
                        continue
                    if not fits(s*a, s*b):
                        continue
                    u, v = eighth(s*a, s*b)
                    counts[(u+2*v <= UPPER, norm < s*s)] += 2
    return counts


def rate_check(start, end, extra):
    """Full-population conditional survival for two flags frozen after 32 bits."""
    ratios = []
    for name, first, last in (("all", start, end), ("extra two", start[:, extra], end[:, extra]),
                              ("ordinary", start[:, ~extra], end[:, ~extra]),
                              ("minus", start[0], end[0]), ("plus", start[1], end[1])):
        n, k = int(first.sum()), int(last.sum())
        ratios.append(k/n)
        print(name, n, k, "retention, lift %", round(k/n, 9), round(100*(k/n/ratios[0]-1), 6))
    return ratios[1] >= 1.01*ratios[0], ratios[3] >= 1.01*ratios[0]


def check_samples(q, samples, indices, live, actual):
    """Direct real quadratic norm on a fixed subset, without any modular roots."""
    for j, (x, y) in enumerate(samples):
        for _ in range(M.bit_length()-1):
            x, y = (x*x+2*y*y) % q, 2*x*y % q
        for i, sign in enumerate((-1, 1)):
            u = x*x+2*y*y+2*sign*y+1
            v = 2*x*y+sign*x
            if (u*u-2*v*v) % q == 0:
                live[i, j] = False
    assert np.array_equal(live, actual[:, indices])


def modular_product(a, b, q):
    """For q below 2^36, split b so each summand fits in 63 bits."""
    if q < 2**32:
        return a*b % q
    high = a*(b >> 27) % q
    return (a*(b & ((1 << 27)-1))+(high << 27)) % q


def powers(base, exponent, q):
    value = base
    for bit in bin(exponent)[3:]:
        value = modular_product(value, value, q)
        if bit == "1":
            value = modular_product(value, base, q)
    return value


def sieve_keys(records, grouped):
    x, y = records[:, :2].T
    if not grouped:
        return x.astype(np.uint64), y.astype(np.uint64), None, None, None
    g = np.gcd(x, y)
    scalars, scalar_id = np.unique(g, return_inverse=True)
    packed = ((x//g).astype(np.uint64) << 32) | (y//g)
    pairs, pair_id = np.unique(packed, return_inverse=True)
    return pairs >> 32, pairs & 0xffffffff, scalars.astype(np.uint64), scalar_id, pair_id


def apply_prime(live, keys, q):
    x, y, scalars, scalar_id, pair_id = keys
    r = int(fmpz(2).sqrtmod(q))
    z = (r+int(fmpz(q-2).sqrtmod(q)))*((q+1)//2) % q
    assert pow(z, 4, q) == q-1 and (z+pow(z, -1, q)) % q == r
    roots = (z, (r-z) % q)
    if scalars is None:
        # The same two eighth roots serve all rows. Keep each chunk in cache.
        for start in range(0, len(x), 16384):
            rows = slice(start, start+16384)
            for sign, t in enumerate((r, q-r)):
                value = powers((x[rows]+y[rows]*t) % q, M, q)
                for root in roots:
                    live[sign, rows] &= value != root
                    live[1-sign, rows] &= value != q-root
        return
    inverse = powers(scalars, q-1-M, q)
    for sign, t in enumerate((r, q-r)):
        value = powers((x+y*t) % q, M, q)[pair_id]
        for root in roots:
            target = modular_product(inverse, np.uint64(root), q)[scalar_id]
            live[sign] &= value != target
            live[1-sign] &= value != q-target


def benchmark(records, primes, reference):
    """Charge both arms for fresh keys, eighth roots, allocation and every join."""
    times = {False: [], True: []}
    for trial in range(7):
        for grouped in ((True, False) if trial % 2 else (False, True)):
            cpu = process_time()
            wall = perf_counter()
            keys = sieve_keys(records, grouped)
            live = np.ones_like(reference)
            for q in primes:
                apply_prime(live, keys, q)
            del keys
            sample = process_time()-cpu, perf_counter()-wall
            assert np.array_equal(live, reference)
            if trial:
                times[grouped].append(sample)
            del live
    for clock, index in (("CPU", 0), ("wall", 1)):
        direct, shared = (np.array(times[arm])[:, index] for arm in (False, True))
        print(clock, "direct and grouped medians, ratio, worst pair, wins",
              *[round(v, 6) for v in (np.median(direct), np.median(shared),
                                      np.median(direct)/np.median(shared), min(direct/shared))],
              int((direct > shared).sum()))


def grouped_screen(records, reference):
    """Check subsequent windows and independently validate a fixed subset."""
    keys = sieve_keys(records, True)
    left, _, scalars, _, _ = keys
    print("Unsigned rows, scalars, pairs, direct powers, grouped powers",
          len(records), len(scalars), len(left), 2*len(records), len(scalars)+2*len(left))
    live = np.ones_like(reference)
    sample_id = np.linspace(0, len(records)-1, 257, dtype=int)
    samples = records[sample_id, :2].tolist()
    sample_live = np.ones((2, len(samples)), dtype=bool)
    admitted = [True, True]
    bottom = 1
    for bits in (32, 34, 36):
        before = live.copy()
        primes = 0
        for q in range(bottom, 2**bits, 8*M):
            if not fmpz(q).is_prime():
                continue
            primes += 1
            apply_prime(live, keys, q)
            check_samples(q, samples, sample_id, sample_live, live)
        print("Window ending, progression primes, integral survivors", bits, primes,
              int(live[:, records[:, 2] == 1].sum()))
        if bits == 32:
            assert np.array_equal(live, reference)
        else:
            passed = rate_check(before, live, records[:, 3] == 0)
            admitted = [old and new for old, new in zip(admitted, passed, strict=True)]
        bottom = 2**bits+1
    print("Flags passing both windows", admitted)
    return live


def screen(records):
    """Use the two real embeddings modulo each small progression prime."""
    integral = records[:, 2].astype(bool)
    ordinary = records[:, 3].astype(bool)
    counts = Counter()
    for sharp in (False, True):
        for base in (False, True):
            counts[sharp, base] = 2*int(np.count_nonzero((integral == sharp) & (ordinary == base)))
    print("By integral fit and original size test", dict(counts))
    assert counts == by_rows()
    progression = [q for q in range(8*M+1, 2**32, 8*M) if fmpz(q).is_prime()]
    live = np.ones((2, len(records)), dtype=bool)
    start_cpu = process_time()
    for q in progression:
        root = int(fmpz(2).sqrtmod(q))
        assert root*root % q == 2
        for start in range(0, len(records), 16384):
            stop = min(len(records), start+16384)
            x, y = records[start:stop, :2].astype(np.uint64).T
            for r in (root, q-root):
                value = (x+y*r) % q
                for _ in range(M.bit_length()-1):
                    value = value*value % q
                middle = value*r % q
                outer = value*value % q + 1
                live[0, start:stop] &= (outer+q-middle) % q != 0
                live[1, start:stop] &= (outer+middle) % q != 0
    print("Progression primes, direct CPU", len(progression), round(process_time()-start_cpu, 5))
    benchmark(records, progression, live)
    final = grouped_screen(records, live)
    pools = {}
    for label, mask in (("full", np.ones(len(records), dtype=bool)), ("integral", integral),
                        ("ordinary", ordinary), ("ordinary integral", ordinary & integral)):
        before = 2*int(mask.sum())
        minus, plus = map(int, live[:, mask].sum(axis=1))
        pools[label] = minus+plus
        print(label, "starting, minus, plus, total", before, minus, plus, minus+plus)
    pools["full 36"] = int(final.sum())
    pools["integral 36"] = int(final[:, integral].sum())
    return pools


def sensitivity(pools):
    """Grant equal per-job prices and scale only the hypothetical log failure rate."""
    baseline = 1_540_626
    quota = (baseline*85+85)//86
    hazard = arb(2).log()*86/(85*baseline)
    assert (quota-1)*hazard < arb(2).log() < quota*hazard
    print("50% proxy quota, fewer jobs %, allowable markup %",
          quota, 100*(baseline-quota)/baseline, 100*(baseline-quota)/quota)
    for label, count in pools.items():
        probability = 1-(-count*hazard).exp()
        multiplier = arb(2).log()/(count*hazard)
        other_jobs = (85*baseline-86*count+84)//85
        saved = baseline-count-other_jobs
        assert saved == count//85
        print(label, "proxy probability, enrichment needed", probability.str(12), multiplier.str(12))
        print(label, "mixed saved jobs and %", saved, round(100*saved/baseline, 6))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable all certificate and supply checks")
    certified_bounds()
    panel(False)
    single_curve_controls()
    panel(True)
    sensitivity(screen(by_pairs(initial_grid())))
