"""Full-label comparison bounds on the independent odd-walk campaign."""

from math import prod
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np


HALF_BITS = 166_096_405
AXIS_BITS = 55_147_400
WALK = 65_536
CAMPAIGN = 1 << 28
TWO = arb(2)


def mask_budget(bits):
    if bits <= 16:
        return 2 << bits
    base = 1 << 19
    if bits == 50:
        mu, limit, order = 64_000, 70_000, 238_000
    else:
        assert bits == 28
        mu, limit, order = 26_000, 30_000, 98_000
    log_b = 19*TWO.log()
    log_y = bits*TWO.log()
    product = log_y*(1+arb("0.2")/log_y**2)/(log_b*(1-arb("0.2")/log_b**2))
    assert WALK*product.log() < mu
    tail = (limit-mu + limit*(arb(mu)/limit).log())/TWO.log()
    gap = (arb(mu)/(1-arb(WALK)/base) + order*(1+(arb(mu)/order).log()))/TWO.log()
    d = 2*base + bits*(limit+order)
    assert tail < -300 and gap < -300 and 4*d-2*AXIS_BITS < -300
    print("Mask bits, ideal tail and relative gap log2", d, tail.str(10), gap.str(10))
    return d


def upper(d, cost, choices):
    t = cost+80
    s = (AXIS_BITS-2*d-t-8)*t//(2*t+4)
    assert 50 < t < s and (2*s+2*d+t+8)*t+4*s <= AXIS_BITS*t
    a = TWO**(arb(2)/t)
    assert 16*arb.pi()*a/(1-a/2) + arb(1)/64 < 128
    rate = arb.const_euler().exp()*t/s*(1+arb("0.2")/(t*TWO.log())**2)*(1+TWO**-492)
    return (choices+TWO**-40)*rate+TWO**-90


def limits():
    assert HALF_BITS-128-110_948_865 > AXIS_BITS
    assert HALF_BITS-511*216_697+2 < 2**26
    assert 6*CAMPAIGN*TWO**-128 < TWO**-94
    assert 216_697*2/(TWO**511-1) < TWO**-492
    assert CAMPAIGN*(1+TWO**-200)*TWO**-73 < TWO**-44
    for bits in (16, 28, 50):
        d = mask_budget(bits)
        for depth in (1, 64, 128, 1024, 4096, 8100, 16_384):
            values = [upper(d, 27*depth, g).min(arb(1)) for g in (14, 731)]
            print("Bits, depth, 14 and 731", bits, depth, *(v.str(11) for v in values))
        assert upper(d, 27*8100, 14) < arb("0.5")
        if bits == 50:
            for parity in (4096, 220_000):
                print("Parity tests, 14 choices", parity, upper(d, parity, 14).str(12))
                assert upper(d, parity, 14) < arb("0.5")


def comparison(left, right):
    """Represent [left <= right] by maximal dyadic prefixes of sorted rows."""
    order = np.argsort(left, kind="stable")
    ranks = np.argsort(order)
    stops = np.searchsorted(left[order], right, side="right")
    levels = len(left).bit_length()
    matrix = np.zeros((len(left), len(right)), dtype=np.int8)
    for j in range(levels):
        blocks = (stops >> j) & 1
        last = (stops >> j)-1
        matrix += (((ranks[:, None] >> j) == last) & (blocks == 1)).astype(np.int8)
    assert np.array_equal(matrix, left[:, None] <= right)
    return matrix.astype(bool)


def masks():
    """Check a transcript with multiple forbidden classes over a full CRT period."""
    primes = (7, 11, 13, 17)
    start = np.arange(prod(primes))
    hits = sum(((start % p) < 2).astype(np.int64) for p in primes)
    ideal = prod(p-2 for p in primes)
    assert int(np.sum(hits == 0)) == ideal
    majorant = 1 - hits + hits*(hits-1)//2
    gap = hits*(hits-1)//2
    assert np.all(majorant >= (hits == 0)) and np.all(majorant-gap <= (hits == 0))
    assert int(gap.sum()) == sum(4*len(start)//(p*q)
                                 for j, p in enumerate(primes) for q in primes[:j])
    print("CRT period, ideal misses, majorant sum, gap sum",
          len(start), ideal, majorant.sum(), gap.sum())


def reduced():
    """Partition a full-length small progression and match both comparison rules."""
    half, q, length, slope = 2048, 17, 8, 15_971
    m = 2*q
    size = 65_536
    n0 = 1+m*(half**2//m+1)
    assert n0+m*(size-1) <= 2*half**2 < n0+m*(2*size-1)
    offsets = slope*np.arange(length) % size
    addresses = (np.arange(size)[:, None]+offsets) % size
    labels = n0+m*addresses
    prime = np.array([fmpz(n0+m*i).is_prime() for i in range(size)])
    keep = np.gcd(labels, 3*5*7*11*13) == 1
    assert np.all(keep | ~prime[addresses])
    # A simple full-word score after screening. Ties use the first survivor.
    score = np.where(keep, np.bitwise_count(labels).astype(int), -1)
    chosen = score.argmax(axis=1)
    seen = np.zeros(size, dtype=bool)
    rectangles = checks = 0
    breaks = sorted({0, size, *(size-int(offset) for offset in offsets)})
    for left, right in zip(breaks, breaks[1:]):
        first = (n0+m*left+half-1)//half
        end = (n0+m*right)//half
        shifts = m*((left+offsets) % size-left)
        cuts = sorted({0, half, *(-shifts % half).tolist()})
        for lo, hi in zip(cuts, cuts[1:]):
            low_words = np.arange(lo, hi)
            carry = (lo+shifts)//half
            for r in range(1, m, 2):
                low = low_words[low_words % m == r]
                first_z = first + ((1-r)//2*pow(half//2, -1, q)-first) % q
                high = np.arange(first_z, end, q)
                if not len(low) or not len(high):
                    continue
                k = (low[:, None]+half*high-n0)//m
                assert np.all((k >= left) & (k < right)) and not np.any(seen[k])
                seen[k] = True
                rectangles += 1
                x = (low[:, None]+shifts) % half
                y = high[:, None]+carry
                assert np.array_equal(x[:, None, :]+half*y, labels[k])
                xscore = np.bitwise_count(x).astype(int)
                yscore = np.bitwise_count(y).astype(int)
                total = xscore[:, None, :]+yscore
                winner = np.where(keep[k], total, -1).argmax(axis=2)
                assert np.array_equal(winner, chosen[k])
                if rectangles % 17 == 1:
                    # Compare pairs of whole labels using only functions of each half.
                    for j in range(1, length):
                        result = comparison(xscore[:, j]-xscore[:, 0], yscore[:, 0]-yscore[:, j])
                        assert np.array_equal(result, total[:, :, 0] >= total[:, :, j])
                        assert np.linalg.norm(result.astype(float), "nuc") <= (
                            len(low).bit_length()*np.sqrt(result.size)+1e-10)
                        checks += 1
    print("Rectangles, covered, boundary positions, pair tests", rectangles,
          seen.sum(), (~seen).sum(), checks)
    offered = keep.any(axis=1)
    for name, selection in (("First", keep.argmax(axis=1)), ("Bit count", chosen)):
        found = prime[addresses[np.arange(size), selection]] & offered
        print(name, "offers, true primes", offered.sum(), found.sum())


if __name__ == "__main__":
    ctx.prec = 160
    ctx.threads = 1
    start = process_time()
    limits()
    masks()
    reduced()
    print("CPU seconds", process_time()-start)
