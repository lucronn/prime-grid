"""Uniform sign-only omission ceilings over shift-four progression positions."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import ceil, comb, gcd, isqrt, prod

import numpy as np

from structure import primes_through


AXES = (
    (237377, 247389, "c98cbd4f9399fef0f03897715e61960b2a0b8e19a1595a6b38704109ad450067"),
    (219468, 228725, "e7f94c6abccefc732f30178f96856263cd828d8bf22699f39e92eee942f4a9d9"),
)
K = (13 << 56)-(1 << 22)
SMALL = primes_through(8191)[1:]
TARGETS = (64, 128, 256, 512)
SCALE = 1 << 24
MASSES = ((".09674630136322", 1 << 55), (".00760143881745", 1 << 59),
          (".00878699945115", 10 << 56))


def axis(lo, hi, expected, *, report=True):
    largest = [0]*(hi+1)
    for p in primes_through(hi):
        for j in range(p, hi+1, p):
            largest[j] = p
    rows = sorted((largest[j], j) for j in range(lo, hi+1)
                  if j % 3 and j % 16 and j != largest[j])[:2400]
    values = sorted(v for _, v in rows)
    assert sha256(np.asarray(values, dtype="<u8")).hexdigest() == expected
    kernels = Counter()
    for v in values:
        odd = 1
        while v > 1:
            p = largest[v]
            if p != 2:
                odd = odd//p if odd % p == 0 else odd*p
            v //= p
        kernels[odd] += 1
    if report:
        print("Axis, distinct, sizes", lo, len(kernels), sorted(Counter(kernels.values()).items()))
    return kernels


def pair_data(values):
    """Count edges at each vertex, binned by global color multiplicity."""
    items = np.asarray(sorted(values), dtype=np.uint64)
    n = len(items)
    assert n < 4096 and items[-1] < 2**20
    block = np.empty(comb(n, 2), dtype=np.uint64)
    pos = 0
    for i, a in enumerate(items):
        rest = items[:i]
        g = np.gcd(a, rest)
        color = a*rest//(g*g)
        block[pos:pos+i] = (color << 24)+(i << 12)+np.arange(i, dtype=np.uint64)
        pos += i
    assert pos == len(block)
    block.sort()
    colors = block >> 24
    cuts = np.flatnonzero(colors[1:] != colors[:-1])+1
    counts = np.diff(np.r_[0, cuts, pos])
    del colors, cuts
    width = int(counts.max())+1
    assert width-1 <= n//2
    bins = np.repeat(np.arange(1, width)[counts-1], counts)
    hist = sum(np.bincount(((block >> shift) & 4095).astype(np.int64)*width+bins,
                           minlength=n*width) for shift in (0, 12)).reshape(n, width)
    assert np.all(hist.sum(axis=1) == n-1)
    assert np.array_equal(hist.sum(axis=0), 2*np.arange(width)*np.bincount(counts))
    return np.bincount(counts), hist


def triple_data(values):
    colors = Counter()
    indices = range(len(values))
    edges = []
    for i, j, k in combinations(indices, 3):
        a, b, c = values[i], values[j], values[k]
        pair = a*b//gcd(a, b)**2
        color = pair*c//gcd(pair, c)**2
        colors[color] += 1
        edges.append((color, i, j, k))
    width = max(colors.values())+1
    hist = np.zeros((len(values), width), dtype=np.int64)
    for color, i, j, k in edges:
        count = colors[color]
        for vertex in (i, j, k):
            hist[vertex, count] += 1
    assert np.all(hist.sum(axis=1) == comb(len(values)-1, 2))
    return np.bincount(list(colors.values())), hist


def support(data, m, arity=2):
    """Lower bound on distinct pair characters by two counting arguments."""
    groups, hist = data
    edge_count = comb(m, arity)
    incidence = comb(m-1, arity-1)
    capacity = comb(m, arity-1)//arity
    global_bound = 0
    remaining = edge_count
    for j in range(len(groups)-1, 0, -1):
        cap = min(j, capacity)
        used = min(int(groups[j]), (remaining+cap-1)//cap)
        remaining -= used*cap
        global_bound += used
        if remaining <= 0:
            break
    # For each vertex, bound the sum of the largest incident excesses.
    upper_counts = np.minimum(np.cumsum(hist[:, ::-1], axis=1), incidence)
    taken = np.diff(upper_counts, axis=1, prepend=0)
    multiplicities = np.minimum(np.arange(len(groups)-1, -1, -1), capacity)
    best = 0
    for price in range(1, int(multiplicities[0])+1):
        penalties = np.array([(SCALE*(j-price)+j-1)//j if j > price else 0
                              for j in multiplicities], dtype=np.int64)
        upper = np.sort(taken@penalties)[-m:].sum()
        denom = arity*SCALE*price
        bound = (arity*SCALE*edge_count-int(upper)+denom-1)//denom
        best = max(best, bound)
    return global_bound, best


def denominators():
    """Lower bounds for mask survivors and, on archived events, prime q."""
    wheel = SMALL[:12]
    rho = Fraction(prod(p-1 for p in wheel), prod(wheel))
    # Four elementary symmetric sums of tail-prime reciprocals with one denominator.
    exact = [1, 0, 0, 0]
    for p in SMALL[12:]:
        exact = [p*exact[0]]+[p*exact[j]+exact[j-1] for j in range(1, 4)]
    shape = Fraction(exact[0]-exact[1]+exact[2]-exact[3], exact[0])
    residual = 2**len(wheel)*sum(comb(len(SMALL)-len(wheel), j) for j in range(4))
    mask = int(K*rho*shape)-residual
    primes = sum(int(Fraction(rate)*start) for rate, start in MASSES)
    assert 0 < primes < mask < K
    return K, mask, primes


def prime_floor():
    """Lower progression-prime count using three disjoint harmonic lower bounds."""
    # Odd squarefree Selberg support d <= 2^24. Bound G from below by
    # the odd reciprocal sum, taking 1,...,15 directly then integrating.
    log_two = sum(Fraction(2, (2*i+1)*3**(2*i+1)) for i in range(6))
    lower = sum(Fraction(1, j) for j in range(1, 17, 2))+(20*log_two-Fraction(1, 16))/2
    assert lower > Fraction(89, 10)
    g = Fraction(89, 10)
    error = 1 << 46
    total = 0
    for rate, start in MASSES:
        x = (Fraction(rate)-Fraction(error, start))*g
        assert 0 < x < 1
        term = Fraction(1)
        expm1 = Fraction(0)
        for j in range(1, 17):
            term *= x/j
            expm1 += term
        total += ceil(error+start*expm1/g)
    return total


def ceiling(m, conductor, tagged=0):
    """Upper bound on positions where m distinct characters all agree."""
    # Harmonic completion without a wheel. log(d) <= bit_length(d).
    # Cross-polarity products cost twice the ordinary Fourier bound.
    factor = m*m+2*tagged*(m-tagged)
    adjusted = (conductor*factor+m*m-1)//(m*m)
    direct = K//m+adjusted*(1+(conductor**2).bit_length())
    best = (direct, -1, -1)
    for depth in range(9):
        wheel = SMALL[:depth]
        rho = Fraction(prod(p-1 for p in wheel), prod(wheel))
        for j in range(15):
            r = (K+2**j-1)//2**j
            length = K+r-1
            diag = ceil((rho*length+2**depth)/m)
            square = (adjusted << depth)**2*length
            error = isqrt((square-1)//r)+1
            best = min(best, (diag+error, depth, j))
    return best


def repeated_bounds(kernels):
    repeated = [k for k, count in kernels.items() if count > 1]
    support2, support3 = pair_data(repeated), triple_data(repeated)
    cutoff = max(repeated)
    costs = [K, K]
    for m in range(2, len(repeated)+1):
        pairs = 1+max(support(support2, m))
        cost = min(costs[-1], ceiling(pairs, cutoff**2)[0])
        if m >= 3:
            triples = max(support(support3, m, 3))
            cost = min(cost, ceiling(triples, cutoff**3)[0])
        costs.append(cost)
    return costs


def prime_curve(spec, maximum=512, *, stride=8, refine=False):
    """Integer upper bounds indexed by raw partner count, then prime count lower bound.

    A fixed key with more than m partners inherits the bound for m by restriction.
    Use all counts below 32 then a grid with the given stride (one for all counts).
    """
    assert 1 <= maximum <= 2400 and stride >= 1
    kernels = axis(*spec, report=False)
    data = pair_data(kernels)
    return upper_curve(spec, kernels, data, maximum, stride, refine)


def upper_curve(spec, kernels, data, maximum, stride, refine):
    sizes = np.cumsum(sorted(kernels.values(), reverse=True))
    primes = prime_floor() if refine else denominators()[2]
    counts = [primes]*(maximum+1)
    if refine:
        repeated = repeated_bounds(kernels)
        combined = spec[1]*max(axis_spec[1] for axis_spec in AXES)
    saved = {1: primes}

    def cost(m):
        if m not in saved:
            distinct = 1+max(support(data, m))
            bound = min(ceiling(distinct, spec[1]**2)[0], ceiling(m, spec[1])[0])
            if refine:
                bound = min(bound, ceiling(distinct+m, combined, m)[0])
            saved[m] = bound
        return saved[m]

    last = 0
    for raw in range(1, maximum+1):
        counts[raw] = counts[raw-1]
        if raw > 32 and raw % stride and raw != maximum:
            continue
        m = int(sizes.searchsorted(raw))+1
        if (not refine and m == last) or m < 2:
            continue
        last = m
        counts[raw] = min(counts[raw], cost(m))
        if refine:
            # At least h repeated kernel classes, or at most h−1 class bonuses.
            for h in range(len(repeated)-1, 1, -1):
                if repeated[h] >= counts[raw]:
                    break
                bonus = int(sizes[h-2])-(h-1)
                larger = raw-bonus
                if larger > m:
                    counts[raw] = min(counts[raw], max(repeated[h], cost(larger)))
    return counts, primes


def selberg_controls():
    """Check the divisor weights, quadratic main term and actual residue counts."""
    checks = 0
    for z in (16, 32, 64):
        divisors = [d for d in range(1, z+1, 2) if all(d % (p*p) for p in SMALL if p*p <= z)]
        phi = {d: sum(gcd(a, d) == 1 for a in range(d)) for d in divisors}
        mu = {d: (-1)**sum(d % p == 0 for p in SMALL if p <= z) for d in divisors}
        g = sum(Fraction(1, phi[d]) for d in divisors)
        assert g >= sum(Fraction(1, i) for i in range(1, z+1, 2))
        weights = {}
        for d in divisors:
            rest = sum(Fraction(1, phi[e]) for e in divisors if gcd(d, e) == 1 and d*e <= z)
            weights[d] = Fraction(mu[d]*d, phi[d])*rest/g
        assert weights[1] == 1 and max(map(abs, weights.values())) == 1
        main = sum(weights[d]*weights[e]*gcd(d, e)/(d*e) for d in divisors for e in divisors)
        assert main*g == 1
        for start, size in ((1, 8), (97, 200), (327, 1131)):
            total = Fraction(0)
            clean = 0
            for k in range(start, start+size):
                q = 1+64*k
                selected = [d for d in divisors if q % d == 0]
                clean += len(selected) == 1
                total += sum(weights[d] for d in selected)**2
            assert clean <= total <= (size-1)/g+len(divisors)**2
            checks += 1
    print("Selberg checks", checks)


def small_controls():
    """Exact tests including many repeated pair values and short character periods."""
    checked = 0
    for values in ([1, 5, 7, 11, 35, 55, 77, 385],
                   [1, 5, 7, 11, 13, 17, 35, 55, 65, 77, 91, 143]):
        data = pair_data(values)
        triples = triple_data(values)
        for m in range(2, len(values)+1):
            lower = max(support(data, m))
            third = max(support(triples, m, 3)) if m >= 3 else 0
            for subset in combinations(values, m):
                pairs = {a*b//gcd(a, b)**2 for a, b in combinations(subset, 2)}
                assert len(pairs) >= lower
                colors = set()
                for a, b, c in combinations(subset, 3):
                    pair = a*b//gcd(a, b)**2
                    colors.add(pair*c//gcd(pair, c)**2)
                assert len(colors) >= third
                checked += 1
    boxes = failures = 0
    for d, parity in ((5, 0), (7, 0), (35, 0), (1, 1), (5, 1), (35, 1)):
        for w in (1, 3, 11, 33):
            for length, r in ((3, 2), (10, 4), (102, 73)):
                for start in (0, 9, 31):
                    total = 0
                    for offset in range(length+r-1):
                        k = start+offset
                        q = 1+64*k
                        if q % w:
                            continue
                        val = (-1)**(parity*k)
                        for p in (5, 7):
                            if d % p == 0:
                                symbol = pow(q, (p-1)//2, p)
                                val *= -1 if symbol == p-1 else symbol
                        weight = min(offset+1, length, r, length+r-1-offset)
                        total += weight*val
                    assert total*total <= (1+parity)**2*d*length*r
                    failures += total > 0
                    boxes += 1
    assert failures > 0
    print("Subsets, boxes, positive biases", checked, boxes, failures)


def run():
    small_controls()
    selberg_controls()
    denoms = denominators()
    print("Raw, mask floor, prime floor", denoms)
    for spec in AXES:
        kernels = axis(*spec)
        data = pair_data(kernels)
        sizes = np.cumsum(sorted(kernels.values(), reverse=True))
        print("Pairs, distinct colors, maximum multiplicity",
              comb(len(kernels), 2), data[0].sum(), len(data[0])-1)
        counts = set(TARGETS)
        translation = [int(sizes.searchsorted(m))+1 for m in TARGETS]
        print("Minimum distinct counts from raw partners", translation)
        counts.update(translation)
        for m in sorted(counts):
            bounds = support(data, m)
            linear = ceiling(m, spec[1])[0]
            # The trivial character also equals +1 on all sign-uniform rows.
            weight, depth, width = ceiling(1+max(bounds), spec[1]**2)
            print("m, global, local, linear, pair bound, wheel, width, fractions",
                  m, *bounds, linear, weight, depth, width,
                  tuple(f"{weight/n:.10g}" for n in denoms))
        improved, prime_count = upper_curve(spec, kernels, data, 512, 64, True)
        print("Revised prime lower bound, raw partner counts and refined caps", prime_count,
              [(m, improved[m], improved[m]/prime_count) for m in TARGETS])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    run()
