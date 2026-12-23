"""Second moment of a two-tier lower sieve on sliding odd-parameter windows."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil, comb, factorial, gcd, isqrt, prod
from time import process_time

import numpy as np
from flint import arb, ctx

from quadratic_line_start import K_BITS
from structure import primes_through

WINDOW = 2**26
RAW = 2**252
HITS = 5_171_096
SCALE = 10**17
SMALL_LIMITS = (256, 512, 1024, 2048, 4096, 8192)
GCD_MASS = 2*Q(3714, 10**8)+Q(58_664_890, 10**9)+Q(166_096_418//25-6_283_258, 2**28)
GCD_CLASSES = 2*3_610_184+166_096_418//25


def residue_primes(residue):
    """Independent progression sieve, one class of 16 at a time."""
    flags = np.ones(WINDOW//16, dtype=bool)
    if residue == 1:
        flags[0] = False
    for p in primes_through(isqrt(WINDOW))[1:]:
        i = (-residue*pow(16, -1, p)) % p
        if residue+16*i == p:
            i += p
        flags[i::p] = False
    for i in range(0, len(flags), 2**18):
        yield residue+16*(i+np.flatnonzero(flags[i:i+2**18]))


def powers(ps):
    result = np.ones_like(ps)
    base = 2
    exponent = K_BITS
    while exponent:
        if exponent % 2:
            result = result*base % ps
        base = base*base % ps
        exponent //= 2
    return result


def sieve():
    totals = {w: [0]*11 for w in (WINDOW//2, WINDOW)}
    active = {w: 0 for w in totals}
    codes = {w: 0 for w in totals}
    small = []
    merged = []
    census = []
    for residue in (1, 7, 9, 15):
        count = 0
        for ps in residue_primes(residue):
            k = powers(ps)
            count += len(ps)
            assert np.all((2*k*k-1) % ps)
            double = (2*(k+1)**2-1) % ps == 0
            merged.extend(map(int, ps[double]))
            mass = np.where(double, 1, 4) if residue in (1, 15) else double.astype(np.int64)
            use = mass > 0
            p, nu = ps[use], mass[use]
            tail = np.searchsorted(p, SMALL_LIMITS[-1])
            small.extend(zip(map(int, p[:tail]), map(int, nu[:tail])))
            for w, series in totals.items():
                size = np.searchsorted(p, w)
                active[w] += int(size)
                codes[w] += int(nu[:size].sum())
                scaled = np.full(size, SCALE, dtype=np.int64)
                for i in range(11):
                    scaled = scaled*nu[:size]//p[:size]
                    series[i] += int(scaled.sum())
        census.append(count)
    print("Classes 1/7/9/15, double, active, roots", census, sorted(merged), active, codes)
    assert sorted(merged) == [7, 7207]
    assert active == {WINDOW//2: 515861, WINDOW: 989431}
    assert codes == {WINDOW//2: 2063438, WINDOW: 3957718}
    for w, sums in totals.items():
        density_check(w, sums, active[w], codes[w])
    mu = totals[WINDOW][0]
    return sorted(small), (Q(mu, SCALE), Q(mu+2*active[WINDOW], SCALE)), codes[WINDOW]


def density_check(width, sums, count, codes):
    """Exp of the log Euler polynomial, with independent ball errors."""
    e = [arb(1)]+[arb(0)]*11
    for i, value in enumerate(sums, 1):
        power = arb(value+count, count)/SCALE
        coefficient = (-1)**(i-1)*power/i
        nxt = list(e)
        term = arb(1)
        for j in range(1, 11//i+1):
            term *= coefficient/j
            for r in range(i*j, 12):
                nxt[r] += e[r-i*j]*term
        e = nxt
    upper = sum((-1)**i*v for i, v in enumerate(e[:11]))
    lower = upper-e[11]
    errors = sum(comb(codes, i) for i in range(12))
    extra = GCD_CLASSES*sum(comb(codes, i) for i in range(11))
    loss = arb(GCD_MASS.numerator)/GCD_MASS.denominator
    accepted = lower-upper*loss-arb(errors+extra)/RAW
    print("Limit, integral lower, upper, accepted lower", width, float(lower), float(upper),
          float(accepted.lower()))
    assert accepted > arb("0.1236681" if width == WINDOW//2 else "0.1185079")


def prefix_gram(small, sharp, degree=17):
    """Signed prefix sums of the exact second-moment generating polynomial."""
    table = [[0]*(degree+1) for _ in range(degree+1)]
    table[0][0] = 1
    den = 1
    for p, n in small:
        den *= p*p
        cross = n*p if sharp else n*n*(1+p)
        for i in range(degree, -1, -1):
            for j in range(degree, -1, -1):
                value = p*p*table[i][j]
                if i:
                    value -= n*p*table[i-1][j]
                if j:
                    value -= n*p*table[i][j-1]
                if i and j:
                    value += cross*table[i-1][j-1]
                table[i][j] = value
    for row in table:
        for j in range(1, degree+1):
            row[j] += row[j-1]
    for i in range(1, degree+1):
        for j in range(degree+1):
            table[i][j] += table[i-1][j]
    return [[x*SCALE//den for x in row] for row in table]


def profiles(small_count, large_count):
    """Retain the largest admissible degree in each column under uniform term caps."""
    options = set()
    for limit in range(111, 120):
        profile = []
        terms = 0
        for j in range(6):
            degrees = range(17-j%2, -1, -2)
            for r in degrees:
                cost = comb(large_count, j)*sum(comb(small_count, i) for i in range(r+1))
                if cost < 2**limit:
                    profile.append(r)
                    terms += cost
                    break
        if len(profile) == 6 and profile == sorted(profile, reverse=True) and terms < 2**119:
            options.add((tuple(profile), terms))
    return sorted(options)


def large_ranges(lo, hi, eta, removed):
    """Intervals for e_j on the large group after dropping a support set."""
    lower = max(Q(), lo-removed*eta)
    intervals = [(SCALE, SCALE)]
    for j in range(1, 6-removed):
        low = lower**(j-1)*max(0, lower-comb(j, 2)*eta)/factorial(j)
        high = hi**j/factorial(j)
        left, right = int(low*SCALE), ceil(high*SCALE)
        intervals.append((-right, -left) if j % 2 else (left, right))
    return intervals


def vertex_bound(table, degrees, ranges):
    # Rounding the Gram entry down costs one extra unit for a positive product.
    best = 0
    for v in product(*ranges):
        total = 0
        for a, i in zip(v, degrees):
            for b, j in zip(v, degrees):
                total += a*b*(table[i][j]+int(a*b > 0))
        best = max(best, total)
    return Q(best, SCALE**3)


def search(small, mass, classes):
    best = None
    for cutoff in SMALL_LIMITS:
        prefix = [(p, n) for p, n in small if p <= cutoff]
        prefix_mass = sum(Q(n, p) for p, n in prefix)
        lo = Q(int((mass[0]-prefix_mass)*SCALE), SCALE)
        hi = Q(ceil((mass[1]-prefix_mass+GCD_MASS)*SCALE), SCALE)
        eta = Q(4, cutoff)
        small_count = sum(n for _, n in prefix)
        large_count = classes-small_count+GCD_CLASSES
        grams = [prefix_gram(prefix, sharp) for sharp in (False, True)]
        intervals = [large_ranges(lo, hi, eta, q) for q in range(6)]
        local = []
        for profile, terms in profiles(small_count, large_count):
            mean = Q(sum(min(x*y for x in pair for y in (grams[0][r][0], grams[0][r][0]+1))
                         for pair, r in zip(intervals[0], profile)), SCALE**2)
            if mean <= Q(HITS, WINDOW):
                continue
            variance = Q()
            for q in range(6):
                sharp = cutoff**q >= WINDOW
                val = vertex_bound(grams[sharp], profile[q:], intervals[q])
                if q == 0:
                    val -= mean**2
                variance += val*(4*hi)**q/factorial(q)
            variance = variance/WINDOW+Q(terms**2, RAW-WINDOW+1)
            gap = mean-Q(HITS, WINDOW)-Q(terms, RAW-WINDOW+1)
            assert gap > 0 and variance > 0
            fail = variance/(variance+gap**2)
            local.append((fail, cutoff, profile, terms.bit_length(), mean, variance))
        if local:
            row = min(local)
            print("Split, profile, term bits, mean floor, variance cap, failure cap",
                  row[1], row[2], row[3], *map(float, (row[4], row[5], row[0])))
            if best is None or row < best:
                best = row
    assert best is not None
    assert best[0] < Q(131, 100000)
    print("Best cutoff and success floor", best[1], float(1-best[0]))


def check_gram(primes):
    """Check the weighted contraction by subset derivatives on five primes."""
    for sharp in (False, True):
        matrix = prefix_gram(primes, sharp, 3)
        for r in range(4):
            for u in range(4):
                expected = Q()
                for mask in product((0, 1), repeat=len(primes)):
                    support = [x for x, take in zip(primes, mask) if take]
                    outside = [Q(n, p) for (p, n), take in zip(primes, mask) if not take]
                    variance = prod(Q(n*(p-n), p*p) if sharp else Q(n*n, p) for p, n in support)
                    for degree in (r, u):
                        variance *= sum((-1)**j*sum(map(prod, combinations(outside, j)))
                                        for j in range(degree-len(support)+1))
                    expected += variance
                assert matrix[r][u] == expected*SCALE//1


def toy():
    ps = (3, 5, 7, 11, 13)
    period = prod(ps)
    indices = np.arange(period)
    checks = kernels = negative = 0
    for n in (1, 2):
        for shift in (0, 2):
            data = [np.isin(indices % p, [(shift*i+i*i+1) % p for i in range(n)])
                    for p in ps]
            probs = [a.mean() for a in data]
            sizes = [round(a*p) for a, p in zip(probs, ps)]
            check_gram(list(zip(ps, sizes)))
            s = sum(data[:2])
            t = sum(data[2:])
            raw = (s+t == 0).astype(int)
            approx = (1-s)-t+np.array([comb(int(v), 2) for v in t])*(1-s)
            # Deliberately dropping the last negative large term can overestimate.
            negative += int(np.max(approx-raw) > 0)
            low = approx-(t == 3)
            assert np.all(low <= raw)
            freq = np.fft.fft(low)/period
            assert abs(freq[0]-low.mean()) < 1e-12
            # Multilinear derivative by signed subset expansion.
            for mask in product((0, 1), repeat=5):
                support = {i for i, flag in enumerate(mask) if flag}
                q = prod(ps[i] for i in support)
                residual = 0.
                for j, r in enumerate((1, 0, 1, 0)):
                    for large in combinations(range(2, 5), j):
                        for h in range(r+1):
                            for little in combinations(range(2), h):
                                subset = set(little+large)
                                if support <= subset:
                                    residual += (-1)**(h+j)*prod(probs[i] for i in subset-support)
                for a in range(q):
                    if gcd(a, q) != 1:
                        continue
                    value = abs(freq[a*(period//q)])
                    assert value <= abs(residual)*prod(probs[i] for i in support)+1e-11
                    checks += 1
            for w in (1, 9, 100, period+1):
                prefix = np.concatenate(([0], np.cumsum(np.tile(low, 3))))
                avg = (prefix[indices+w]-prefix[indices])/w
                transform = np.fft.fft(avg)/period
                assert abs(np.var(avg)-np.sum(abs(transform[1:])**2)) < 1e-11
                mod = w % period
                kernel = np.zeros(period)
                kernel[:mod] = 1/w
                assert abs(np.sum(abs(np.fft.fft(kernel)[1:])**2)-mod*(period-mod)/w**2) < 1e-8
                terms = sum(prod(little+large)
                            for j, r in enumerate((1, 0, 1, 0))
                            for large in combinations(sizes[2:], j)
                            for i in range(r+1) for little in combinations(sizes[:2], i))
                for length in (17, 1234, period-1):
                    for power in (1, 2):
                        assert abs((avg[:length]**power).mean()-(avg**power).mean()) <= (
                            terms**power/length+1e-12)
                kernels += 1
    assert negative
    print("Toy Fourier bins, windows, detected overcounts", checks, kernels, negative)


if __name__ == "__main__":
    ctx.prec = 112
    start = process_time()
    toy()
    search(*sieve())
    print("CPU excluding imports", process_time()-start)

