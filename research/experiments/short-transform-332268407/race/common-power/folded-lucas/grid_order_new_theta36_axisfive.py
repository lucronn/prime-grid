"""Five-wise sampling and two-hit decoding with the same binary field coordinates."""
from collections import Counter
from functools import reduce
from itertools import combinations, product
from math import comb, gcd, prod
from operator import xor
from random import Random
from time import process_time

from flint import arb, ctx, fmpz

from grid_affine_depth import mertens
from grid_order_new_theta36_axis import D_BITS, N, TWO, prove
from grid_order_new_theta36_axisparity import decode, read, series, slopes, strip_bound, tag
from grid_radial_smooth_pnt import MAX_SMALL_CONDUCTOR
from grid_strip_holdout import small_primes


BITS = 25
WIDTH = 96
MAXIMUM = (1 << BITS)-1


def budget(r, cutoff):
    assert 5 <= r <= MAXIMUM
    primes = list(small_primes(cutoff))
    size = prod(primes)
    assert cutoff in (29, 37) and size < 2**43
    wheel = arb(size)/prod(p-1 for p in primes)
    assert wheel < 7 and (1-arb(1)/8)**4096 < TWO**-600
    assert wheel*size*TWO**-D_BITS < TWO**-820
    density = 1/(N*TWO.log())
    mean = r*wheel*density
    assert 0 < mean < 1
    rough = arb.pi()**2/6*prod(1-arb(1)/(p*p) for p in primes)-1
    tail = (((cutoff+1)*rough/cutoff).exp()-1)
    # On even slopes C0 >= 2, so conditioning halves the diagonal cost.
    odd_mean = prod(1+arb(1)/(p*(p-1)) for p in primes if p > 2)
    inflation = (1+TWO**(43-105))*(1+TWO**-52)*(1+TWO**-33)-1
    variance = arb("0.75")*(1+TWO**-52)/(size*density)
    variance += odd_mean*(inflation+2*TWO**-26+(1+inflation)*tail)+TWO**-600
    if 2*size >= MAX_SMALL_CONDUCTOR:
        variance += 8*mertens(44)[1]/MAX_SMALL_CONDUCTOR
    base = mean*(2-mean)*(arb("0.5")+mean**3/24)
    slope = 1-mean+mean**3/3-5*mean**4/24
    assert slope > 0
    curvature = arb("0.5")+mean**3/6
    moment_loss = slope*mean*TWO**-26+curvature*mean**2*variance
    # A direct address has weight 1/S. The conditioning loss cancels C0 in S.
    theta = arb("0.05")/((N-129)*TWO.log())**2
    weight = (1+6*theta+2*TWO**(44+128-256))*(1+TWO**-492)
    assert weight*N/(N-128) < 1+TWO**-20
    extra = (1+TWO**-20)*rough*density+TWO**-64+2*TWO**((N+2)//2-D_BITS)
    mark_loss = r*wheel*(extra+strip_bound(43))/(1-TWO**-800)
    coupling = r*size*TWO**-WIDTH
    result = base-moment_loss-mark_loss-coupling-TWO**-39
    print("T, r, C, mean, variance bound, ideal, moment loss, mark loss, rounding, lower",
          size, r, *(v.str(14) for v in (wheel, mean, variance, base, moment_loss,
                                   mark_loss, coupling, result)))
    return result


def unranker(start, stride, primes):
    """One allowed residue per prime, with the smallest prime changing fastest."""
    size = prod(primes)
    assert gcd(start, stride, size) == 1
    columns = []
    count = 1
    for p in primes:
        allowed = [i for i in range(p) if (start+i*stride) % p]
        count *= len(allowed)
        lift = (size//p)*pow(size//p, -1, p)
        columns.append([i*lift % size for i in allowed])

    def address(index):
        value = 0
        for column in columns:
            index, digit = divmod(index, len(column))
            value += column[digit]
        return value % size

    return count, address


def address_word(seed, code):
    result = seed[0]
    for i, word in enumerate(seed[1:]):
        if code >> i & 1:
            result ^= word
    return result


def exact():
    # Check all dependencies on at most five distinct columns in a small field.
    tags = [1 | tag(j, 4) << 1 for j in range(1, 16)]
    tested = 0
    for k in range(1, 6):
        for subset in combinations(tags, k):
            assert reduce(xor, subset) != 0
            tested += 1
    # A single output bit on five tags has all 32 possible answers equally often.
    for indices in ((0, 1, 2, 3, 4), (0, 3, 7, 9, 14)):
        counts = Counter(tuple(address_word(seed, tags[i] >> 1) for i in indices)
                         for seed in product((0, 1), repeat=9))
        assert len(counts) == 32 and set(counts.values()) == {16}
    for x in range(1025):
        value = x-comb(x, 2)+2*comb(x, 4)-5*comb(x, 5)
        assert value*24 == -x*x*(x-3)*(x-4)*(x-5)
        assert value <= (x in (1, 2))
    # Verify that each permitted address occurs once per CRT period.
    pairs = 0
    primes = [2, 3, 5]
    for a, b in product(range(30), repeat=2):
        if gcd(a, b, 30) != 1:
            continue
        size, unrank = unranker(a, b, primes)
        legal = [i for i in range(30) if gcd(a+i*b, 30) == 1]
        assert sorted(map(unrank, range(size))) == legal
        assert all(unrank(i) == unrank(i+size) for i in range(size))
        pairs += 1
    print("Small subsets, valid CRT pairs, integer minorant checks", tested, pairs, 1025)


def reduced():
    """Run the common-cutoff product, decode a proposal and try one order proof."""
    rng = Random(83_509_307)
    q, target, size = 67, 1 << 16, 30
    assert fmpz(q).is_prime() and q**3 > 3*target
    d = (target+q-1)//q
    width, picks = 4, 7
    counts = Counter()
    for trial in range(256):
        v = rng.randint(1, d >> 7)
        stride = q*v
        while True:
            start = 1+q*(d+rng.randrange(d))
            if gcd(start, stride, size) == 1:
                break
        last = start+(size-1)*stride
        total, unrank = unranker(start, stride, (2, 3, 5))
        assert 0 < total <= size and target < start < last < 3*target
        seed = [rng.getrandbits(WIDTH) for _ in range(2*width+1)]
        indices = [unrank(address_word(seed, tag(j, width))) for j in range(1, picks+1)]
        pool = [start+i*stride for i in indices]
        counts["occurrences"] += len(pool)
        counts["repeats"] += len(pool)-len(set(pool))
        assert all(gcd(n, size) == 1 for n in pool)
        common, exact_bits = series(start, last)
        packed = read(common, pool, width)
        marks = [j for j, n in enumerate(pool, 1) if (common >> n) & 1]
        assert packed == reduce(xor, (tag(j, width) for j in marks), 0)
        decoded = decode(packed, picks, width)
        if len(marks) <= 2:
            assert decoded == marks
            counts["decodable"] += 1
        truth = [j for j, n in enumerate(pool, 1) if fmpz(n).is_prime()]
        counts["prime positions"] += len(truth)
        counts["cutoff changes"] += sum(((common ^ exact_bits) >> n) & 1 for n in pool)
        counts["exact extra marks"] += sum((exact_bits >> n) & 1 for n in pool)-len(truth)
        assert all((exact_bits >> pool[j-1]) & 1 for j in truth)
        if decoded:
            j = decoded[0]
            n = pool[j-1]
            base = rng.randrange(1, n)
            accepted = prove(n, [q], 0, base)
            assert accepted == (j in truth and pow(base, (n-1)//q, n) != 1)
            counts["proof attempts"] += 1
            counts["certified"] += accepted
            counts["witness misses"] += (j in truth and not accepted)
        if trial < 16:
            # Also exercise the 50-bit field and 612-byte seed without growing the line.
            long_seed = [rng.getrandbits(WIDTH) for _ in range(2*BITS+1)]
            for j in (1, 2**24, MAXIMUM, rng.randint(1, MAXIMUM)):
                code = tag(j, BITS)
                assert decode(code, MAXIMUM, BITS) == [j]
                address = unrank(address_word(long_seed, code))
                assert gcd(start+address*stride, size) == 1
    assert counts["certified"] > 0
    print("Reduced draws", dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    started = process_time()
    slopes()
    assert budget(MAXIMUM, 29) > arb("0.502")
    assert budget(30_000_000, 37) > arb("0.509")
    assert budget(MAXIMUM, 37) > arb("0.526")
    exact()
    reduced()
    print("CPU seconds", round(process_time()-started, 3))
