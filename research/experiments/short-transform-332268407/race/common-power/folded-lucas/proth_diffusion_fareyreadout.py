"""Use the binary digits of the coefficient index for the last group queries."""

from hashlib import sha256
from math import comb, prod
from time import process_time

from flint import arb, ctx, fmpz, nmod_poly

from proth_diffusion_fareydouble import FIRST, N, SIZE, mask, np, even, singleton, tails
from proth_diffusion_fareyraw import ELIGIBLE, SQUARES
from proth_diffusion_fareyternary import support

BITS = 17
WORDS = 1 << BITS
PERIOD = 4*WORDS
WIDTH = SIZE//8


def word(i, first, bits):
    s = (first+6*i) % (8 << bits)
    return ((29*s*s-5)//8) % (1 << bits)


def recover(target, first, bits):
    """Invert the square one bit at a time. There are four resulting index classes."""
    roots = [1, 3, 5, 7]
    scale = 8
    residue = (8*target+5)*pow(29, -1, 8 << bits) % (8 << bits)
    for _ in range(bits):
        roots = [r+carry for r in roots for carry in (0, scale)
                 if ((r+carry)**2-residue) % (2*scale) == 0]
        scale *= 2
    return sorted(((r-first)//2)*pow(3, -1, scale//2) % (scale//2) for r in roots)


def census(live):
    pattern = word(np.arange(PERIOD, dtype=np.int64), FIRST, BITS)
    assert np.all(np.bincount(pattern, minlength=WORDS) == 4)
    order = np.argsort(pattern, kind="stable").reshape(WORDS, 4)
    for t in (0, 1, 2, 13, 76543, WORDS-1):
        assert recover(t, FIRST, BITS) == order[t].tolist()
    table = np.zeros((8, WORDS), dtype="<u2")
    for b, counts in enumerate(table):
        for pos in range(b*WIDTH, (b+1)*WIDTH, PERIOD):
            flags = np.frombuffer(live, dtype=np.uint8, offset=pos, count=PERIOD)
            counts += flags[order].sum(axis=1, dtype=np.uint16)
    assert table.sum() == N and table.max() <= 64
    print("Census digest", sha256(table).hexdigest())
    totals = table.sum(axis=1).tolist()
    for k in (10, 11, 12):
        caps = np.minimum(table, k).sum(axis=1).tolist()
        print("K, available, covered, total covered", k, totals, caps, sum(caps))
        yield list(zip(totals, caps, strict=True))


def error_charge():
    # The initial 17-bit classification covers every raw contribution.
    v = arb("1.6e-7")
    l = tails(17)
    return SQUARES*v+(ELIGIBLE+SQUARES)*(l*l/2+l/(1 << 34)+v*l+tails(64))


def routed(counts, low, high):
    # Compute joint probabilities for success and success with odd total.
    nodes = []
    for length, kept in counts:
        assert length*high < 1
        good = singleton(length, low)*kept/length
        nodes.append((length, good, good))
    while len(nodes) > 1:
        level = []
        for (a, sa, ta), (b, sb, tb) in zip(nodes[::2], nodes[1::2], strict=True):
            ea, eb = even(a, high), even(b, high)
            level.append((a+b, ta+ea*sb, eb*ta+ea*tb))
        nodes = level
    return nodes[0][1]


def estimates(counts):
    cost = error_charge()
    print("Whole-pool charge", cost.str(14))
    for mean in ("1.5", "1.78825", "2.2"):
        p = arb(mean)/N
        value = routed(counts, p, p)
        print("Mean, singleton, raw", mean, value.str(14), (value-cost).str(14))
    interval = arb(1)
    for j in range(700):
        lower = arb(1500+j)/1000/N
        upper = arb(1501+j)/1000/N
        interval = interval.min(routed(counts, lower, upper))
    print("Whole-range guarantee", (interval-cost).str(14))


def binary_products():
    # Compute both products explicitly at reduced heights, then apply Hasse projections.
    trials = 0
    for r, count in ((0, 8), (1, 8), (2, 4)):
        ks = [29*((1+6*i) << r)**2 for i in range(count)]
        limit = max(ks)
        def polynomial(positions):
            cells = [0]*(limit+1)
            for j in positions:
                cells[j] = 1
            return nmod_poly(cells, 2)
        tri, sq, odd, double = map(polynomial, support(limit))
        for series in (tri*sq, odd*double):
            for lo, hi in ((0, count), (1, count), (0, count//2), (count//2, count)):
                top = ks[hi-1]
                rev = polynomial([top-k for k in ks[lo:hi]])
                expected = 0
                parity = 0
                for i in range(lo, hi):
                    tau = prod(e+1 for _, e in fmpz(1+8*ks[i]).factor())
                    if (tau//2) % 2:
                        expected ^= word(i, 1, 5)
                        parity ^= 1
                assert int((rev*series)[top]) == parity
                got = 0
                for j in range(5):
                    step = 1 << (2*r+3+j)
                    marked = polynomial([k for k in ks[lo:hi] if int(series[k]) and
                                         (comb(k, step) % 2 if step <= k else False)])
                    got |= int((rev*marked)[top]) << j
                assert got == expected
                trials += 1
    print("Raw series, parity and five Hasse bits", trials)
    checked = 0
    for bits in range(1, 10):
        for t in range(1 << bits):
            roots = recover(t, FIRST, bits)
            assert len(set(roots)) == 4 and all(word(i, FIRST, bits) == t for i in roots)
            checked += 1
    print("All small inverse classes", checked)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    binary_products()
    ready = process_time()
    live = mask()
    screen = process_time()
    records = list(census(live))
    scanned = process_time()
    for k, counts in enumerate(records, 10):
        print("Terminal budget", k)
        estimates(counts)
    print("CPU for controls, mask, counts, probability and total", ready-start,
          screen-ready, scanned-screen, process_time()-scanned, process_time()-start)
