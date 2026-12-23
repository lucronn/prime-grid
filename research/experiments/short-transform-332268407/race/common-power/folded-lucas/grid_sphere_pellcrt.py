"""Short residue tables for the Prime Grid Pell filter and screened ambiguities."""
from collections import Counter
from itertools import combinations, product
from math import factorial, isqrt, lcm, prod
from time import process_time

from flint import arb, ctx, fmpz

from grid_record_level7_predict import LAST, WIDTH, pixels
from grid_record_phasepair import direct
from grid_sphere_pellfilter import difference, multiplicity
from grid_strip_holdout import small_primes
from grid_translate_family import R

J = 189_812_531
MODULI = tuple(p for p in small_primes(409) if p >= 149)
TOP = 1 << 29


def votes(tables, j):
    return sum(j % p in bins for p, bins in tables.items())


def decode(tables, radius):
    """Recover a support of at most eight from its odd bins on [-radius,radius]."""
    assert len(MODULI) == 46 and min(MODULI)**4 > 2*radius
    assert set(tables) == set(MODULI) and max(map(len, tables.values())) <= 8
    found = set()
    trials = 0
    for index in range(8):
        group = MODULI[index::8]
        for moduli in combinations(group, 4):
            modulus = prod(moduli)
            summands = []
            for p in moduli:
                basis = (modulus//p)*pow(modulus//p, -1, p)
                summands.append([basis*r % modulus for r in tables[p]])
            trials += prod(map(len, summands))
            for terms in product(*summands):
                j = (sum(terms)+radius) % modulus-radius
                if j <= radius and j not in found and votes(tables, j) >= 25:
                    found.add(j)
    assert trials <= 409_600
    return found, trials


def sharp_examples():
    """Both vote thresholds can be attained, even on the same index."""
    for true in (False, True):
        hits = {prod(MODULI[3*i:3*i+3]) for i in range(8-int(true))}
        if true:
            hits.add(0)
        assert len(hits) == 8 and max(hits) <= J
        tables = {}
        for p in MODULI:
            counts = Counter(j % p for j in hits)
            tables[p] = {i for i, n in counts.items() if n % 2}
        assert votes(tables, 0) == 24+true
        out, trials = decode(tables, J)
        assert out == hits
        print("Zero marked, votes, CRT tuples", true, votes(tables, 0), trials)


def viewer_strip():
    """Use whole-sphere multiplicities to supply both x counts in each odd bin."""
    h = 11
    radius = isqrt(TOP) >> 10
    modulus = 1 << h
    w = 1+modulus//8
    tally = Counter()
    labels = {}
    for z in range(1-(isqrt(TOP)+1)//4*4, isqrt(TOP)+1, 4):
        if z % 3 == 0:
            continue
        n = TOP-z*z
        points = 1 << (len(fmpz(n).factor())-1)
        if z % 1024 == 1:
            labels[(z-1)//1024] = n
            assert points == len(list(direct(n)))
        for x in (w, w+modulus//2):
            amount = points*multiplicity(n, x, h)
            if amount:
                tally[z, x] = amount
    tables = {}
    for p in MODULI:
        counts = Counter()
        inv = pow(1024, -1, p)
        for (z, x), amount in tally.items():
            counts[(z-1)*inv % p, x] += amount
        tables[p] = {i for i in range(p)
                     if difference(lambda x: counts[i, x], 1, h) % 2}
    out, trials = decode(tables, radius)
    flags = pixels(n for n in labels.values() if n <= LAST)
    assert set(labels.values())-flags.keys() == {TOP-1}
    flags[TOP-1] = fmpz(TOP-1).is_prime()
    expected = {j for j, n in labels.items() if flags[n]}
    assert expected == out == {-21, -15, -11, -6, 1, 13, 19}
    assert all(bool(fmpz(n).is_prime()) == (j in out) for j, n in labels.items())
    print("Grid marks, CRT tuples, bins", sorted(out), trials, sum(MODULI))


def rectangle():
    """The actual visible marks form one of two indistinguishable assignments."""
    labels = (19_457, 11_393, 15_617, 7_553)
    flags = pixels([TOP-z*z for z in labels])
    weights = []
    for z in labels:
        n = TOP-z*z
        points = list(direct(n))
        assert z % 128 == 1 and z % 3 and min(fmpz(n).factor())[0] > 900
        assert (len(points) == 1) == bool(flags[n]) == bool(fmpz(n).is_prime())
        weights.append(len(points))
        print("Trace, value, pixel, points", z, n, (LAST-n) % WIDTH,
              (LAST-n)//WIDTH, points)
    assert weights == [1, 2, 2, 1]
    for m in range(1, 10):
        assert Counter((z % m, n) for z, n in zip(labels, weights)) == Counter(
            (z % m, 3-n) for z, n in zip(labels, weights))
    assert len({z % (128*315) for z in labels}) == 4


def prime_counts(bits):
    """Sieve counts through n//j and all small j, retaining just the dyadic values."""
    n = 1 << bits
    root = isqrt(n)
    small = list(range(-1, root))
    large = [-1]+[n//i-1 for i in range(1, root+1)]
    for p in range(2, root+1):
        if small[p] == small[p-1]:
            continue
        earlier = small[p-1]
        last = min(root, n//(p*p))
        boundary = min(last, root//p)
        for i in range(1, boundary+1):
            large[i] -= large[i*p]-earlier
        for i in range(boundary+1, last+1):
            large[i] -= small[(n//p)//i]-earlier
        for x in range(root, p*p-1, -1):
            small[x] -= small[x//p]-earlier
    return [small[1 << i] if (1 << i) <= root else large[n >> i]
            for i in range(bits+1)]


def stride_bits(bits, dimension, pi):
    """Upper bound for each odd stride factor after greedy load balancing."""
    half = (bits+1)//2
    if bits == 12:
        joint = lcm(*range(1, 1 << bits, 2)).bit_length()
        common = lcm(*range(1, 1 << half, 2)).bit_length()
    else:
        theta = sum(i*(pi[i]-pi[i-1]) for i in range(1, bits+1))
        joint = theta+bits*pi[half]
        common = half*(1 << half)
    total = joint+(dimension-1)*common
    return (total+dimension-1)//dimension+bits


def screened_cubes():
    pi = prime_counts(29)
    assert pi[-2:] == [14_630_843, 28_192_750]
    assert all(pi[k] == len(list(small_primes(1 << k))) for k in range(1, 16))
    assert 11*2389*12641 == 332_192_839 and 2389*12641+1 < 1 << 25
    assert 4*J < 1 << 30
    log_bound = 30*arb(2).log()
    upper = arb.const_euler().exp()*log_bound*(1+1/(5*log_bound**2))
    cases = [(12, R-4096, 2, 21), (28, 1 << 25, 3, 19), (29, 1 << 25, 6, 157)]
    for bits, h, d, order in cases:
        cutoff = 1 << ((bits+1)//2)
        base = prod(arb(p)/(p-1) for p in small_primes(cutoff))
        excluded = 1 << d
        mass = excluded*(upper/base).log()
        fraction = (-mass/(1-arb(excluded)/cutoff)).exp()
        fraction -= mass**(order+1)/factorial(order+1)
        assert fraction > 0 and order % 2
        rounding = (order+1) << ((30+d)*order)
        width = stride_bits(bits, d, pi)
        free = R-h-2*d-1-width
        # At least 2^extra good choices at every step, before deleting used points.
        extra = 30*(excluded-1)+928
        assert free > extra and R > h+d
        assert fraction*arb(2)**free-rounding > arb(2)**(extra+2*d)
        print("Odd levels, fixed bits, dimension, stride bits, free bits, disjoint exponent",
              1 << bits, h, d, width, free, extra)
        print("Sieve mass, density lower bound", mass, fraction)


def main():
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    viewer_strip()
    rectangle()
    sharp_examples()
    screened_cubes()
    print("CPU seconds excluding Node", round(process_time()-start, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
