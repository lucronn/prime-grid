"""Odd affine permutations, finite group-test guarantees and wheel enumeration."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, exp, gcd
from random import Random
from time import process_time

from flint import ctx, fmpz

from quadratic_line_masks import bisect, budget, lines
from quadratic_line_window import RAW, WINDOW
from structure import primes_through

RHO = Q("0.12653")
MEANS = (Q("1.11"), Q("1.30"))
SEED = 20261218


def pair_count(length, m):
    """Count ordered index pairs whose difference has exact two-part m."""
    return (length**2-min(length % (2*m), -length % (2*m))**2)//(2*m)


def pair_checks():
    checks = 0
    for length in range(1, 257):
        freq = Counter()
        for d in range(1, length):
            freq[d & -d] += 2*(length-d)
        for v in range(8):
            m = 1 << v
            assert 2*m*freq[m] <= length**2 and freq[m] == pair_count(length, m)
            checks += 1
    print("Pair checks", checks)


def sample(period, start, stride, length):
    return [(start+i*stride) % period for i in range(length)]


def complete():
    """Enumerate all sets of flags and all odd affine permutations modulo eight."""
    n = 8
    permutations = [sample(n, a, d, n) for a in range(n) for d in range(1, n, 2)]
    sets = [set(i for i in range(n) if mask >> i & 1) for mask in range(1 << n)]
    checked = 0
    for length in range(1, n+1):
        for flags in sets:
            counts = [len(flags.intersection(perm[:length])) for perm in permutations]
            mass = Q(len(flags), n)
            mean = length*mass
            assert Q(sum(counts), len(counts)) == mean
            variance = Q(sum(c*c for c in counts), len(counts))-mean**2
            assert variance <= mean*(1-mass)
            if length & (length-1) == 0:
                bins = Counter(i % length for i in flags)
                assert variance == mean-Q(length, n)**2*sum(x*x for x in bins.values())
            assert Q(sum(c % 2 for c in counts), len(counts)) >= mean-mean**2
            checked += 1
    control = [len(set(range(4)).intersection(sample(n, a, 1, 4))) for a in range(n)]
    var = Q(sum((c-2)**2 for c in control), n)
    assert var == Q(3, 2) > 1
    print("Subset and length checks, fixed stride variance", checked, float(var))
    return sets, permutations


def recover(blocks, flags, screened, depth, stats):
    """Each split uses an interval of progression ranks, including wheel rejects."""
    used = 0
    for j, block in enumerate(blocks, 1):
        last = j == len(blocks)
        capacity = 1 << (depth-j+int(last))
        keep = [i for i in block if i in screened]
        if not keep or len(keep) > capacity:
            stats["empty or oversized"] += 1
            continue
        if not last:
            used += 1
            if len(flags.intersection(block)) % 2 == 0:
                continue
        guess, calls = bisect(keep, flags)
        assert used+calls <= depth
        # The simulation checks the parity after the assumed branch was taken.
        possible = len(flags.intersection(block)) % 2 == 1
        assert not possible or guess in flags
        if last and not possible:
            stats["assumption failed"] += 1
        stats["hits" if guess in flags else "misses"] += 1
        stats["max depth"] = max(stats["max depth"], used+calls)
        return
    stats["no guess"] += 1


def trees(sets, permutations):
    rng = Random(SEED)
    stats = Counter()
    for flags in sets:
        for first in permutations:
            blocks = [first[:4], rng.choice(permutations)[:2], rng.choice(permutations)[:2]]
            recover(blocks, flags, set(range(8)), 3, stats)
    assert stats["max depth"] == 3 and stats["assumption failed"] and stats["hits"]
    print("Depth three", dict(stats))


def line_checks():
    rng = Random(SEED)
    stats, paths = Counter(), Counter()
    for a, rows in lines():
        n = len(rows)
        flags, screened = set(), set()
        for i, (value, keep, label) in enumerate(rows):
            factors = [(int(p), int(e)) for p, e in fmpz(value).factor()]
            assert all(p % 8 in (1, 7) for p, _ in factors)
            support = len(factors)+sum(a % p == 0 for p, _ in factors)
            split = all(p % 16 in (1, 15) for p, _ in factors)
            primitive = (1 << (support-1)) if split else 0
            stats["raw"] += 1
            stats["common gcd"] += int(gcd(value, a) > 1)
            stats["inert"] += int(not split)
            if primitive % 2 != label:
                assert support == 1 and factors[0][1] >= 3
                stats["higher powers"] += 1
            if keep:
                screened.add(i)
            if label:
                flags.add(i)
        assert flags <= screened
        stats["primes"] += len(flags)
        stats["screened"] += len(screened)
        for _ in range(64):
            blocks = [sample(n, rng.randrange(n), 2*rng.randrange(n//2)+1, length)
                      for length in (n//2, n//4, n//8, n//8)]
            recover(blocks, flags, screened, n.bit_length()-2, paths)
        for length in (n//2, n//2-1):
            # Exact second factorial moment from the ordered differences of true flags.
            pairs = Counter((i-j) & (j-i) for i in flags for j in flags if i != j)
            expected = sum(Q(cnt*pair_count(length, m)*2*m, n*n) for m, cnt in pairs.items())
            assert expected <= Q(length, n)**2*len(flags)*(len(flags)-1)
            stats["moments"] += 1
    print("Line flags and trees", dict(stats), dict(paths))


def minimum(start, step, modulus, length):
    """Index and value of the minimum of a finite modular rotation."""
    start %= modulus
    step %= modulus
    if length == 1 or step == 0:
        return 0, start
    if step > modulus//2:
        i, value = minimum(start+(length-1)*step, modulus-step, modulus, length)
        return length-1-i, value
    wraps = (start+(length-1)*step)//modulus
    if wraps == 0:
        return 0, start
    assert wraps <= length//2
    j, value = minimum(start-modulus, -modulus, step, wraps)
    if start <= value:
        return 0, start
    return ((j+1)*modulus-start+value)//step, value


def gaps(step, modulus, length):
    if length == 1:
        return 1, 1, modulus, modulus
    i, alpha = minimum(step, step, modulus, length-1)
    j, beta = minimum(-step, -step, modulus, length-1)
    u, v = i+1, j+1
    assert u+v >= length and alpha+beta <= modulus
    return u, v, alpha, beta


def strikes(start, step, modulus, length, limit, spacing):
    i, value = minimum(start, step, modulus, length)
    u, v, alpha, beta = spacing
    while value < limit:
        yield i
        if i+u < length:
            i += u
            value += alpha
        elif i >= v:
            i -= v
            value += beta
        else:
            i += u-v
            value += alpha+beta


def strike_control(period, start, stride, length, p, root):
    inv = pow(p, -1, period)
    step = stride*inv % period
    offset = (start-root)*inv % period
    limit = (period-1-root)//p+1
    spacing = gaps(step, period, length)
    got = list(strikes(offset, step, period, length, limit, spacing))
    values = sample(period, start, stride, length)
    want = sorted((i for i, x in enumerate(values) if x % p == root), key=values.__getitem__)
    assert got == want
    return len(got)


def strike_checks():
    rng = Random(SEED)
    count = hits = 0
    for n in (2, 4, 8, 16):
        for a, d, length in product(range(n), range(1, n, 2), range(1, n+1)):
            for p in (3, 5):
                for root in range(p):
                    hits += strike_control(n, a, d, length, p, root)
                    count += 1
    for n in (32, 64, 128, 256, RAW):
        for _ in range(256):
            a, d = rng.randrange(n), 2*rng.randrange(n//2)+1
            length = rng.randint(1, min(n, 256))
            p = rng.choice((3, 7, 17, 31, 47, 97, 7207))
            hits += strike_control(n, a, d, length, p, rng.randrange(p))
            count += 1
    print("Strike lists, matching hits", count, hits)
    primes = primes_through(65536)[1:]
    cases = [(rng.randrange(RAW), 2*rng.randrange(RAW//2)+1, p) for p in primes[-4096:]]
    start = process_time()
    for a, d, p in cases:
        inv = pow(p, -1, RAW)
        step = d*inv % RAW
        gaps(step, RAW, 2**25)
        for root in range(4):
            minimum((a-root)*inv, step, RAW, 2**25)
    elapsed = process_time()-start
    print("Setup cases, CPU, us per prime with four roots",
          len(cases), elapsed, elapsed*1e6/len(cases))


def strike_loss(size):
    mass = Q("2.005")
    classes = 3_957_718
    mean = size*(mass+Q(classes, RAW))
    variance = size*(mass+mass**2+Q(classes+classes**2, RAW))
    gap = 135_000_000-mean
    assert gap > 0
    return variance/(variance+gap**2)


def upper_loss(length, cap):
    expected = length*RHO
    variance = expected*(1-RHO)
    assert expected < cap
    return variance/(variance+(cap-expected)**2)


def schedule(levels, fraction):
    screened = fraction < 100
    lengths = [fraction*(2**(25-i))//100 for i in levels]
    depth = 23 if screened else 26
    caps = [2**(depth-i-1) for i in levels]
    losses = [upper_loss(length, cap) if screened else Q() for length, cap in zip(lengths, caps)]
    setup = strike_loss(sum(lengths)) if screened else 0
    results = []
    for mass in MEANS:
        fail = Q(1)
        for length, loss in zip(lengths, losses):
            mean = length*mass/WINDOW
            assert 0 < mean < 1
            fail *= 1-mean+mean**2+loss
        results.append(1-fail)
    floor = min(results)-setup
    assert floor > Q(1, 2)
    print("Schedule", levels, fraction, sum(lengths), "capacity losses", *map(float, losses))
    print("Endpoint success, strike loss, net floor, days/call",
          *map(float, results), float(setup), float(floor), float(budget(sum(lengths))/depth))


def lower_bound():
    for depth, density in ((22, Q("0.11891152")), (25, Q(1))):
        guesses = 1 << depth
        z = MEANS[1]/(WINDOW*(density-Q(guesses, RAW)))
        exponent = guesses*z/(1-z)
        # The first four positive terms of 2 atanh(1/3) are below log(2).
        assert exponent < sum(Q(2, (2*i+1)*3**(2*i+1)) for i in range(4))
        print("Depth, upper success under uniform fixed count", depth, 1-exp(-float(exponent)))


if __name__ == "__main__":
    ctx.threads = 1
    begin = process_time()
    pair_checks()
    trees(*complete())
    line_checks()
    strike_checks()
    for profile, reduction in product(((0, 1, 1), (0, 1, 2, 2)), (100, 97, 98)):
        schedule(profile, reduction)
    lower_bound()
    print("CPU excluding imports", process_time()-begin)
