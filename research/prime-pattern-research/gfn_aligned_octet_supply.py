"""Count octet-compatible radix products and screen their clipped grid."""

from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import exp, log, log2, prod, sqrt
from random import Random
from struct import pack

from flint import fmpz
from gmpy2 import is_prime, jacobi, mpz, powmod_base_list

from gfn_aligned_supply import GUARD, HIGH, LOW, N
from structure import progression_primes


ORDER = 2*N//8
LIMIT = ((1 << 33)-1)//7
SHIFT = 512
DEPTH = 81+log2(1.25)


@cache
def fields():
    return tuple(reversed(progression_primes(ORDER, LIMIT)))


def octet_square(values, root, q):
    """Evaluate at the roots of Z^m+1 for Z=X^8, then interpolate."""
    m = len(values)//8
    result = [0]*len(values)
    for r in range(m):
        w = pow(root, 2*r+1, q)
        row = [sum(values[i+8*j]*pow(w, j, q) for j in range(m)) % q
               for i in range(8)]
        square = [0]*8
        for i, a in enumerate(row):
            for j, b in enumerate(row):
                square[(i+j) % 8] += a*b*(w if i+j >= 8 else 1)
        for j in range(m):
            factor = pow(w, -j, q)
            for i, a in enumerate(square):
                result[i+8*j] += factor*a
    scale = pow(m, -1, q)
    return [v*scale % q for v in result]


def roots():
    expected = [q for q in range(ORDER+1, LIMIT+1, ORDER) if fmpz(q).is_prime()]
    assert tuple(reversed(expected)) == fields()
    rng = Random(20261221825)
    old = exact = 0
    for q in fields():
        old += (q-1) % N == 0
        exact += (q-1) % (2*ORDER) != 0
        a = 2
        while pow(a, (q-1)//2, q) != q-1:
            a += 1
        root = pow(a, (q-1)//ORDER, q)
        assert pow(root, ORDER//2, q) == q-1
        size = 32
        short = pow(root, ORDER//(2*size//8), q)
        values = [rng.randrange(q) for _ in range(size)]
        direct = [0]*size
        for i, x in enumerate(values):
            for j, y in enumerate(values):
                direct[(i+j) % size] += x*y*(-1 if i+j >= size else 1)
        direct = [v % q for v in direct]
        assert octet_square(values, short, q) == direct
        assert octet_square(values, short*short % q, q) != direct
    assert (len(expected), old) == (255, 68)
    print("Octet fields, old fields, exact valuation 19", len(expected), old, exact)


def floors(left, right):
    """U_k is piecewise linear. Check every endpoint on the signed word domain."""
    r = 1 << 32
    fixed = set(fields()[:6])
    triples = {p for _, row in left for p in row}
    pairs = {p for _, row in right for p in row}
    assert len(fixed | triples | pairs) == len(fixed)+len(triples)+len(pairs)
    assert min(fixed | triples)*17 > 4*r
    costs = Counter()
    checked = 0
    for q in fixed | triples | pairs:
        k = (r+q//2)//q
        costs[k] += 1
        assert 4 <= k <= 8 and 7*q < 2*r and 9*q*q < 4*(1 << 63)
        points = {-r//2, r//2-1}
        for j in range(-k, k+1):
            first = -(-j*r//k)
            for x in (first-1, first):
                if -r//2 <= x < r//2:
                    points.add(x)
        for x in points:
            result = x-q*(k*x//r)
            assert -q < 4*result < 5*q
            checked += 1
    q = min(pairs)
    x = (7*q-1)//4
    old = x-q*(x >> 30)
    assert 2*(old-q) > q
    print("Floor k histogram, endpoints, old counterexample q x U", sorted(costs.items()),
          checked, q, x, old)


@cache
def bounds():
    t = prod(fields()[:6])
    return -(-LOW//SHIFT), min(HIGH//SHIFT, t//(GUARD*SHIFT**2))


def count_products():
    """For each decreasing quartet, count fifth primes by two binary searches."""
    pool = fields()[6:]
    negative = [-q for q in pool]
    low, high = bounds()
    total = visits = 0
    for i, p in enumerate(pool):
        if p**5 < low:
            break
        for j in range(i+1, len(pool)):
            pair = p*pool[j]
            if pair*pool[j]**3 < low:
                break
            for k in range(j+1, len(pool)):
                triple = pair*pool[k]
                if triple*pool[k]**2 < low:
                    break
                for r in range(k+1, len(pool)):
                    quartet = triple*pool[r]
                    if quartet*pool[r] < low:
                        break
                    total += (bisect_right(negative, -low//quartet, r+1)
                              - bisect_left(negative, -(high//quartet), r+1))
                    visits += 1
    assert (total, visits) == (20_219_660, 915_435)
    print("Products and quartet visits", total, visits)


def limits(xs, y):
    low, high = bounds()
    return bisect_left(xs, -(-low//y)), bisect_right(xs, high//y)


@cache
def axes():
    pool = fields()[6:]
    left = tuple(sorted((prod(row), row) for row in combinations(pool[:32], 3))[:4600])
    xs = [x for x, _ in left]
    pairs = []
    for row in combinations(pool[32:150], 2):
        y = prod(row)
        i, j = limits(xs, y)
        pairs.append((i-j, y, row))
    right = tuple((y, row) for _, y, row in sorted(pairs)[:2400])
    return left, right


def geometry(left, right):
    xs = [x for x, _ in left]
    low, high = bounds()
    clips = []
    for axis in (left, right):
        assert len({v for v, _ in axis}) == len(axis)
    for y, _ in right:
        i, j = limits(xs, y)
        assert 0 <= i < j <= len(xs)
        assert low <= xs[i]*y <= xs[j-1]*y <= high
        assert i == 0 or xs[i-1]*y < low
        assert j == len(xs) or xs[j]*y > high
        clips.append((i, j))
    count = sum(j-i for i, j in clips)
    assert count == 6_229_021
    lo = min(xs[i]*y for (i, j), (y, _) in zip(clips, right, strict=True))
    hi = max(xs[j-1]*y for (i, j), (y, _) in zip(clips, right, strict=True))
    print("Active, S extrema", count, lo, hi)
    print("Q/B² extrema", *(prod(fields()[:6])/(SHIFT**2*s) for s in (hi, lo)))
    return clips


def powered_hits(left, right, clips, pool, q):
    powers = {p: pow(p, N, q) for p in pool}
    pairs = {(a, b): powers[a]*powers[b] % q for a, b in pool_pairs(left)}
    lookup = defaultdict(list)
    for i, (_, (a, b, c)) in enumerate(left):
        value = pairs[a, b]*powers[c] % q
        if value:
            lookup[value].append(i)
    scale = pow(SHIFT, N, q)
    for row, (_, (d, e)) in enumerate(right):
        value = scale*powers[d]*powers[e] % q
        if value:
            start, stop = clips[row]
            for i in lookup.get(-pow(value, -1, q) % q, ()):
                if start <= i < stop:
                    yield row*len(left)+i


@cache
def pool_pairs(left):
    return {(a, b) for _, (a, b, _) in left}


def direct_hits(left, right, q):
    """Independently reverse the join, recomputing keys and clip membership."""
    lookup = defaultdict(list)
    for row, (y, _) in enumerate(right):
        value = pow(SHIFT*y, N, q)
        if value:
            lookup[value].append(row)
    low, high = bounds()
    for i, (x, _) in enumerate(left):
        value = pow(x, N, q)
        if value:
            for row in lookup.get(-pow(value, -1, q) % q, ()):
                if low <= x*right[row][0] <= high:
                    yield row*len(left)+i


@cache
def key_plan():
    left, right = axes()
    seeds = fields()[6:38]
    # The middle factor decides which adjacent pair lies in a single half.
    codes = tuple((a, b, c) if b >= seeds[15] else (b, c, a)
                  for _, (a, b, c) in left)
    edges = {(a, b) for a, b, _ in codes}
    factors = {p for _, row in right for p in row}
    starts = {d for _, (d, _) in right}
    return seeds, codes, edges, factors, starts


def tree_keys(q):
    """Build all leave-one-out products by two tree passes without inversions."""
    seeds, codes, edges, factors, starts = key_plan()
    layers = [[pow(8*p, N, q) for p in seeds]]
    while len(layers[-1]) > 1:
        row = layers[-1]
        layers.append([row[i]*row[i+1] % q for i in range(0, len(row), 2)])
    outside = layers[-2][::-1]
    for row in reversed(layers[:-2]):
        outside = [outside[i//2]*row[i ^ 1] % q for i in range(len(row))]
    complements = dict(zip(seeds, outside, strict=True))
    products = {(a, b): complements[a]*complements[b] % q for a, b in edges}
    left_keys = [products[a, b]*complements[c] % q for a, b, c in codes]
    scale = -pow(layers[-1][0], 3, q) % q
    powers = {p: pow(p, N, q) for p in factors}
    marked = {p: scale*powers[p] % q for p in starts}
    right_keys = [marked[a]*powers[b] % q for _, (a, b) in axes()[1]]
    return left_keys, right_keys


def tree_hits(q, clips):
    xs, ys = tree_keys(q)
    lookup = defaultdict(list)
    for i, x in enumerate(xs):
        lookup[x].append(i)
    for row, (value, (start, stop)) in enumerate(zip(ys, clips, strict=True)):
        for i in lookup.get(value, ()):
            if start <= i < stop:
                yield row*len(xs)+i


def high_keys(left, right):
    seeds, codes, edges, factors, starts = key_plan()
    assert len(edges) <= 240 and len(factors) == 107
    scale = prod(8*p for p in seeds)**3
    first = 1 << 59
    k = first
    while not fmpz(1+2*N*k).is_prime():
        k += 1
    prime = 1+2*N*k
    composite = 1+2*N*(first+(2-first) % 3)
    assert composite % 3 == 0
    bad = next(p for p in seeds if (p-1) % (2*N) == 0)
    for q in (prime, composite, bad**2):
        xs, ys = tree_keys(q)
        assert xs == [pow(scale//(SHIFT*x), N, q) for x, _ in left]
        assert ys == [-pow(scale*y, N, q) % q for y, _ in right]
    assert set(xs) == set(ys) == {0}
    x = next(x for x, row in left if bad in row)
    y = next(y for y, _ in right if bounds()[0] <= x*y <= bounds()[1])
    assert pow(SHIFT*x*y, N, bad**2) == 0
    levels = [16, 8, 4, 2, 1, 4, 8, 16, 32, 1, 1,
              len(starts), len(edges), len(codes), len(right)]
    seeds_count = len(seeds)+len(factors)
    products = 21*seeds_count+sum(levels)
    warps = 21*((seeds_count+31)//32)+sum((size+31)//32 for size in levels)
    print("Key controls, high prime, composite, degenerate", prime, composite, bad**2)
    print("Scaled starts, edge count, products and warp issues", len(starts),
          len(edges), products, warps)


def screen(left, right, clips, moduli):
    pool = {p for _, row in left+right for p in row}
    assert len(pool) == 139
    print("Distinct powers, X pairs", len(pool), len(pool_pairs(left)))
    live = bytearray(len(left)*len(right))
    for row, (i, j) in enumerate(clips):
        offset = row*len(left)
        live[offset+i:offset+j] = bytes([1])*(j-i)
    hits = zeros = units = 0
    for q in moduli:
        got = list(powered_hits(left, right, clips, pool, q))
        assert sorted(got) == sorted(direct_hits(left, right, q))
        if q not in key_plan()[0]:
            assert got == list(tree_hits(q, clips))
            units += 1
        zeros += sum(v % q == 0 for v, _ in left+right)
        hits += len(got)
        for index in got:
            live[index] = 0
    print("Moduli, zeros, hits, live, SHA", len(moduli), zeros, hits,
          live.count(1), sha256(live).hexdigest())
    print("Moduli with unit left scale", units)
    assert sha256(live).hexdigest() == "f9700173b25dd299c444d719f28c566043fd85b707e05a3dac29e42fd77c1b03"
    return live


def holdout(left, right, live, moduli):
    count = live.count(1)
    ranks = sorted(Random(20261221823).sample(range(count), 2048))
    offset = 0
    selected, bases = [], []
    for row, (y, _) in enumerate(right):
        start = row*len(left)
        flags = live[start:start+len(left)]
        end = offset+flags.count(1)
        if len(bases) < len(ranks) and ranks[len(bases)] < end:
            indices = [i for i, flag in enumerate(flags) if flag]
            while len(bases) < len(ranks) and ranks[len(bases)] < end:
                i = indices[ranks[len(bases)]-offset]
                selected.append(start+i)
                bases.append(mpz(SHIFT*left[i][0]*y))
        offset = end
    assert offset == count and len(set(bases)) == 2048
    values = bases.copy()
    struck = {}
    for p in moduli:
        residues = powmod_base_list(values, N, p)
        survivors = []
        for b, r in zip(values, residues, strict=True):
            if r == p-1:
                assert pow(int(b), N, p) == p-1
                struck[b] = p
            else:
                survivors.append(b)
        values = survivors
    trace = b"".join(pack("<IQ", index, struck.get(b, 0))
                     for index, b in zip(selected, bases, strict=True))
    assert sha256(trace).hexdigest() == "fcc439cd47286c43c83a9d8d278a88b71b87012e74ef432690a639770ab1fb0b"
    prob = len(values)/len(bases)
    lower = prob-sqrt(log(20)/(2*len(bases)))
    projected = count*lower*36/DEPTH
    print("Sample, further primes, survivors, trace SHA", len(bases), len(moduli),
          len(values), sha256(trace).hexdigest())
    print("Survival, one-sided lower, projected survivors, gate",
          prob, lower, projected, count >= 4_810_000 and lower > .80 and projected >= 1_700_000)
    print("Separate mean sensitivity, variance bound", .90*count*32/DEPTH, count/4)


def sign_means(left, right, live):
    """Upper-bound compatible reciprocal mass by sampling k and a uniform live cell."""
    rng = Random(20261221824)
    draws = 1 << 19
    bands = 52
    stops = [5 << (j-24) for j in range(79, 84)]
    passed = matched = 0
    counts = [0]*len(stops)
    for _ in range(draws):
        first = 1 << rng.randrange(10, 62)
        k = rng.randrange(first, 2*first)
        if k >= stops[-1] or rng.randrange(k) >= first:
            continue
        q = 1+2*N*k
        if not is_prime(q):
            continue
        passed += 1
        index = rng.randrange(len(live))
        while not live[index]:
            index = rng.randrange(len(live))
        row, i = divmod(index, len(left))
        s = left[i][0]*right[row][0]
        sign = jacobi(q, s)
        if passed <= 64:
            assert fmpz(q).is_prime()
            assert sign == (1 if pow(SHIFT*s, (q-1)//2, q) == 1 else -1)
        if sign == (-1)**(k & 1):
            matched += 1
            for j in range(bisect_right(stops, k), len(stops)):
                counts[j] += 1
    print("Sign proposals, probable primes, compatible", draws, passed, matched)
    for j, count in enumerate(counts, start=79):
        # For mean m > count, Pr(H<=count) <= exp(count-m+count*log(m/count)).
        upper = count+1
        while upper-count-count*log(upper/count) < 25:
            upper += 1
        mass = upper*bands/draws
        lower = exp(-mass*1024/1023)
        gate = .90*32/(j+log2(1.25))
        print("Depth, hits, upper, mass, lower, gate, pass", j, count, upper,
              mass, lower, gate, lower > gate)


def study():
    left, right = axes()
    clips = geometry(left, right)
    roots()
    floors(left, right)
    high_keys(left, right)
    primes = progression_primes(2*N, (1 << 36)-1)
    assert primes == [q for q in range(2*N+1, 1 << 36, 2*N) if fmpz(q).is_prime()]
    cut = bisect_left(primes, 1 << 32)
    assert (cut, len(primes)-cut) == (96, 1224)
    live = screen(left, right, clips, primes[:cut])
    holdout(left, right, live, primes[cut:])
    sign_means(left, right, live)
    count_products()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with exact checks enabled")
    study()
