"""Available power parameters on the shift-four grid and conditional Euler tails."""

from collections import Counter, defaultdict
from hashlib import sha256

from flint import arb, ctx
from gmpy2 import iroot
import numpy as np

from gfn_lift_profile import kernel
from gfn_quadratic_panel import log_tail_bound
from gfn_shift_four import axis, grid
from gfn_size_conditioning import HEIGHTS, nominal
from mersenne import prime_count
from structure import primes_through, progression_primes


LEFT = 237377, 247389
RIGHT = 219468, 228725
LOW = LEFT[0]*RIGHT[0]
HIGH = LEFT[1]*RIGHT[1]
LENGTH = 1 << 23


def bins(factors):
    """Sparse prime -> valuation -> list of axis positions."""
    groups = defaultdict(lambda: defaultdict(list))
    for index, row in enumerate(factors):
        for p, r in Counter(row).items():
            if p != 2:
                groups[p][r].append(index)
    return groups


def inventory():
    """Record the greatest odd-prime exponent per product before deduplication."""
    x, left = axis(*LEFT)
    y, right = axis(*RIGHT)
    assert grid.digest(x) == "c98cbd4f9399fef0f03897715e61960b2a0b8e19a1595a6b38704109ad450067"
    assert grid.digest(y) == "e7f94c6abccefc732f30178f96856263cd828d8bf22699f39e92eee942f4a9d9"
    assert (LOW, HIGH) == (52_096_655_436, 56_584_049_025)
    xs, ys = bins(left), bins(right)
    support = sorted(set(xs) | set(ys))
    assert support == primes_through(2017)[2:]
    maximum = np.ones((len(x), len(y)), dtype=np.uint8)
    for p in support:
        for r, rows in xs[p].items():
            if r >= 2:
                maximum[rows] = np.maximum(maximum[rows], r)
        for s, cols in ys[p].items():
            if s >= 2:
                maximum[:, cols] = np.maximum(maximum[:, cols], s)
            for r, rows in xs[p].items():
                block = np.ix_(rows, cols)
                maximum[block] = np.maximum(maximum[block], r+s)
    assert maximum.max() < 16
    q = progression_primes(2*LENGTH, 1 << 32)[0]
    assert q == 167_772_161 and q*q < 2**63
    inverse = np.array([-pow(16*v, -LENGTH, q) % q for v in y])
    # Pack product, four exponent bits and the first-sieve hit in one word.
    packed = np.empty(np.count_nonzero(maximum >= 2), dtype=np.int64)
    cy = np.array(y, dtype=np.int64)
    offset = 0
    for i, value in enumerate(x):
        take = maximum[i] >= 2
        hits = inverse[take] == pow(value, LENGTH, q)
        end = offset+len(hits)
        packed[offset:end] = ((value*cy[take]) << 5) + 2*maximum[i, take] + hits
        offset = end
    assert offset == len(packed)
    del maximum
    packed.sort()
    return distinct(packed, q, support)


def distinct(packed, q, support):
    """Stream sorted products, checking direct hits and excluding nonprimitive cores."""
    excluded = []
    for shift in range(7):
        for degree in primes_through(15):
            low = int(iroot((LOW-1) >> shift, degree)[0])+1
            high = int(iroot(HIGH >> shift, degree)[0])
            powers = np.arange(low | 1, high+1, 2, dtype=np.int64)**degree << shift
            excluded.extend(powers)
    excluded = np.unique(excluded)
    digest = sha256()
    previous = -1
    removed = 0
    histogram = np.zeros((2, 16), dtype=np.int64)
    cubes = []
    for start in range(0, len(packed), 65536):
        batch = packed[start:start+65536]
        distinct = batch[np.r_[batch[0] != previous, batch[1:] != batch[:-1]]]
        previous = batch[-1]
        d = distinct >> 5
        assert np.all(d[1:] > d[:-1])
        eligible = ~np.isin(d, excluded, assume_unique=True)
        removed += np.count_nonzero(~eligible)
        keys = distinct[eligible]
        digest.update((keys >> 1).astype("<u8").tobytes())
        values = keys >> 5
        residues = (values << 4) % q
        for _ in range(23):
            residues = residues**2 % q
        assert np.array_equal(residues == q-1, keys & 1)
        exponent = (keys >> 1) & 15
        cubes.append(values[exponent >= 3])
        histogram[0] += np.bincount(exponent, minlength=16)
        histogram[1] += np.bincount(exponent[residues != q-1], minlength=16)
    assert removed == 200
    assert digest.hexdigest() == "fb2025bf13251b63d363dfd6c42fe9eb068a26f99c750561ff29b09b31de039b"
    counts = histogram[:, ::-1].cumsum(axis=1)[:, ::-1]
    print("Raw and after first position", counts[:, 2:])
    return counts, np.concatenate(cubes), support


def prime_cores(cubes, support):
    """Enumerate the short integer t ranges in the enclosing strip, then intersect."""
    strip = []
    counts = []
    for shift in range(7):
        before = len(strip)
        for c in support:
            start = int(iroot((LOW-1)//(c << shift), 3)[0])+1
            end = int(iroot(HIGH//(c << shift), 3)[0])
            strip.extend(((c*t**3) << shift, shift, c)
                         for t in range(start | 1, end+1, 2) if t % 3)
        counts.append(len(strip)-before)
    assert len(set(d for d, _, _ in strip)) == len(strip)
    rows = np.array(strip, dtype=np.int64)
    kept = rows[np.isin(rows[:, 0], cubes)]
    by_shift = np.bincount(kept[:, 1], minlength=7).tolist()
    by_core = Counter(kept[:, 2].tolist())
    print("Strip and primitive grid by shift", counts, by_shift)
    print("Cores, largest group, distinct, digest", len(by_core), max(by_core.values()),
          len(kept), grid.digest(np.sort(kept[:, 0])))
    assert counts == [1333, 1077, 857, 677, 545, 420, 325]
    assert by_shift == [36, 60, 60, 102, 50, 22, 12]
    assert len(by_core) == 151 and max(by_core.values()) == 7
    outside = [prime_count(HIGH//t**3)-prime_count((LOW-1)//t**3) for t in (5, 7, 11)]
    print("Unrestricted prime c counts", outside, sum(outside))
    assert outside == [1_804_745, 692_909, 192_440]


def relative_limit(m, coefficient, cutoff):
    base_log = LENGTH*arb(LENGTH).log()
    disc = m*base_log+LENGTH*(m*arb(m).log()+(m-1)*arb(coefficient).log())
    return (log_tail_bound(m*LENGTH, disc, 0, cutoff)
            + log_tail_bound(LENGTH, base_log, 0, cutoff)).exp()


def cubic_limit(coefficient, x, h):
    """One nontrivial cubic Hecke character over Q(zeta_{6L})."""
    degree = 2*LENGTH
    d = arb(9*LENGTH*coefficient).log()/2
    c = kernel(d, h, True)
    zeros = degree*c/(x.sqrt()*x.log())
    strip = (h.exp()-1)/3+degree/x
    trivial = degree/(2*x*x.log()*(1-1/x))
    squares = 2*degree/x+2/x.sqrt()
    root = x.root(3)
    higher = degree*(2/(3*root**2)+1/(3*(root-1)**2))
    remainder = (3*LENGTH)**2/(2*(x-3*LENGTH))
    return (zeros+strip+trivial+squares+higher+remainder).exp()


def prices(counts):
    cutoffs = 2**79, 5 << 81
    quarter = 83+(arb(5)/4).log()/arb(2).log()
    early = nominal(HEIGHTS[0], 44)
    late = nominal(HEIGHTS[0], quarter)
    for m in range(2, 16):
        count = int(counts[0, m])
        ceiling = 16*HIGH//5**m
        bounds = [relative_limit(m, ceiling, x) for x in cutoffs]
        assert all(r < arb("1.01") for r in bounds)
        print("Order, raw supply, 44 and quarter union, Euler ratios", m, count,
              *(v.str(10) for v in (count*early, count*late, *bounds)))
    best = int(counts[1, 2])*early
    assert best < arb(".5")
    remaining = int(counts[1, 2])
    print("First-position union, minimum multiplier", best.str(14), (1/(2*best)).str(14))
    print("First-position iid, minimum multiplier", (1-(1-early)**remaining).str(14),
          ((1-(-arb(2).log()/remaining).exp())/early).str(14))
    log_sum = sum(arb(j).log()/j**2 for j in range(2, 129))+(1+arb(128).log())/128
    assert log_sum*6/arb.pi()**2 < arb.pi().log()/2
    for x, h in zip(cutoffs, (arb(".00002"), arb(".000004")), strict=True):
        for bound in (2017, HIGH):
            coarse = relative_limit(3, 4*bound, x)
            sharp = cubic_limit(4*bound, arb(x), h)
            assert 1 < sharp < coarse
            print("Cubic cutoff, c cap, order and Hecke", x, bound, coarse.str(14), sharp.str(14))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable inventory checks")
    counts, cubes, support = inventory()
    prime_cores(cubes, support)
    with ctx.workprec(192):
        prices(counts)
