"""Small replay for the Hamming cuts and the dominance-gate price."""

from decimal import Decimal as R, getcontext
from itertools import product
from math import comb, perm


getcontext().prec = 50
PI_MIN = R("3.1415926535897932384626433832795028841971")
PI_MAX = PI_MIN + R("1e-40")


def edge_bounds(m, t):
    """Scale by 2^40 and enclose the two-sided tail strictly beyond t."""
    midpoint = R(m) + R(".5")
    cubic = R(t*t*(2*t*t-1))/(12*midpoint**3)
    linear = R(t*t)/midpoint
    error_ratio = (t/midpoint)**2
    low = (-linear-cubic/(1-error_ratio)).exp()/(PI_MAX*midpoint).sqrt()
    high = (-linear-cubic).exp()/(PI_MIN*m).sqrt()
    # All later terms are positive multiples of this edge probability.
    relative = R(1)
    total = R(0)
    stop = 54000
    for j in range(t, stop):
        relative *= R(m-j)/(m+j+1)
        total += relative
    rest = relative*(m-stop)/(2*stop+1)
    scale = 2**40
    edge = low*scale, high*scale
    tail = 2*total*edge[0], 2*(total+rest)*edge[1]
    return edge, tail


def log_factorial(n, upper):
    pi = PI_MAX if upper else PI_MIN
    return ((n+R(".5"))*R(n).ln()-n + (2*pi).ln()/2
            + R(1)/(12*n+int(not upper)))


def log_binomial(n, k, upper):
    return (log_factorial(n, upper) - log_factorial(k, not upper)
            - log_factorial(n-k, not upper))


def physical_bounds():
    b, t = 110730962, 37585
    m, gap = b//2, 2*t
    edge, tail = edge_bounds(m, t)
    # Keep 186 of the 256 eight-bit prefixes on the lower boundary.
    kept = sum(perm(m-t, x.bit_count()) * perm(m+t, 8-x.bit_count())
               for x in range(186))
    fraction = R(kept)/perm(b, 8)
    assert R(".726960") < fraction < R(".726961")
    loss = tail[1] + (1-fraction)*edge[1]
    excess = tail[0] + edge[0] - 1
    far = 2*R(2)**40*(-R(2)*50001**2/b).exp()
    assert R(".999809") < tail[0] < tail[1] < R(".999810")
    assert loss < R(".999999")
    assert excess > R(".000501") and far < R(".000000054")
    print("scaled edge, symmetric loss", float(edge[0]), float(tail[1]))
    print("prefix share, scaled loss, excess, far", *map(float, (fraction, loss, excess, far)))
    cells = 56*4*32768
    omission = R(cells)/2**40
    net = R(".500027405556") - omission
    assert net > R(".5000207298")
    print("omission debit, conditional net", float(omission), float(net))

    log2 = R(2).ln()
    for z, base in ((1, 824352), (2, 899522)):
        ratio = R(2*gap)/(z*(b-gap+1))
        lower = (R(".0005").ln() - 40*log2 + gap*R(z).ln()
                 + log_binomial(m+t, gap, False))/log2
        upper = (log_binomial(b, gap, True) + gap*(R(z)/2).ln()
                 - (PI_MIN*(m-t)).ln()/2
                 + (fraction + (1-ratio)**-2 - 1).ln())/log2
        assert base+R(".2267") < lower < upper < base+R(".2411")
        assert (2**(upper-lower)) < R("1.01")
        print("z, log2 lower, upper, ratio", z, float(lower), float(upper),
              float(2**(upper-lower)))
    for rank, free in ((2**67, 112), (75171, 61)):
        floor = R(24*4*32768)*R(".99998")*(1-R(2)**-40)**2/rank
        assert floor*2**free < 2**67 < floor*2**(free+1)
    print("untested bit limits", 112, 61)


def chains(bits):
    """Symmetric chains by the product-with-a-two-chain construction."""
    parts = [[0]]
    for j in range(bits):
        new = []
        for chain in parts:
            new.append(chain + [chain[-1] | (1 << j)])
            if len(chain) > 1:
                new.append([x | (1 << j) for x in chain[:-1]])
        parts = new
    return parts


def chain_checks():
    counts = 0
    for b in range(1, 9):
        pieces = chains(b)
        assert sorted(x for chain in pieces for x in chain) == list(range(2**b))
        for chain in pieces:
            assert chain[0].bit_count()+chain[-1].bit_count() == b
            for x, y in zip(chain, chain[1:]):
                assert x & y == x and (x ^ y).bit_count() == 1
        for length in range(1, b+2):
            ranks = sorted((comb(b, j) for j in range(b+1)), reverse=True)
            assert sum(min(length, len(c)) for c in pieces) == sum(ranks[:length])
        # Test the largest possible simultaneous chain probability for
        # each fixed pair of ranks, after permuting coordinate positions.
        for lo in range(b+1):
            for hi in range(lo, b+1):
                same = sum(c[0].bit_count() <= lo and c[-1].bit_count() >= hi
                           for c in pieces)
                pairs = comb(b, hi)*comb(hi, lo)
                assert same*comb(max(hi, b-lo), hi-lo) <= pairs
                counts += 1
    print("chain rank pairs", counts)


def rank(rows):
    basis = {}
    for row in rows:
        while row:
            top = row.bit_length()-1
            if top not in basis:
                basis[top] = row
                break
            row ^= basis[top]
    return len(basis)


def rank_checks():
    checked = 0
    for rows in product(range(16), repeat=4):
        diag = sum((row >> i) & 1 for i, row in enumerate(rows))
        assert rank(rows)*sum(row.bit_count() for row in rows) >= diag**2
        checked += 1
    # Every unconstrained entry below the comparable-pair gate is free.
    # Check the minimum completion rank for every retained family
    # in the two-bit cube, including the empty family.
    minima = []
    for family in range(16):
        words = [i for i in range(4) if family >> i & 1]
        free = [(i, j) for i in words for j in words if i & j != i]
        best = len(words)
        for entries in range(1 << len(free)):
            rows = [1 << i if i in words else 0 for i in range(4)]
            for k, (i, j) in enumerate(free):
                rows[i] |= ((entries >> k) & 1) << j
            best = min(best, rank(rows))
        longest = max(sum(i in words for i in chain)
                      for chain in ((0, 1, 3), (0, 2, 3)))
        assert best == longest
        minima.append(best)
    print("binary matrices, completion families", checked, len(minima))


def gate_checks():
    pairs = failures = 0
    for b in range(2, 9, 2):
        for t in range(1, b//2+1):
            admitted = [i for i in range(1 << b) if abs(i.bit_count()-b//2) <= t]
            union = incidence = 0
            for x, y in product(admitted, repeat=2):
                # Compute the auxiliary constant term by integer binomial
                # coefficients, independently of the submask test.
                dominates = comb(y, x) % 2
                assert dominates == (x & y == x)
                assert dominates * (x.bit_count() == y.bit_count()) == (x == y)
                if dominates:
                    union += 1
                    incidence += 2**(y.bit_count()-x.bit_count())
                    failures += (y-x != 0 and (y.bit_count()-x.bit_count()) % (2*t) == 0)
                pairs += 1
            for z, direct in ((1, union), (2, incidence)):
                formula = sum(comb(b, d)*z**d*sum(comb(b-d, i)
                              for i in range(b//2-t, b//2+t-d+1))
                              for d in range(2*t+1))
                assert direct == formula
    assert failures
    print("gate pairs, short weight-period errors", pairs, failures)


def rotated_checks():
    # Test a finite signed band with genuine rotated quadratics.
    xs = [36*w*w+21*w for w in range(-26, 27)]
    ys = [2*z*z+z for z in range(-80, 81)]
    sites = [((x+y)//27, x, y) for x, y in product(xs, ys) if (x+y) % 27 == 0]
    comparisons = missed = extra = 0
    for b, odd in product((2, 4, 6), (1, 5)):
        period = 2**b
        inverse = pow(27*odd, -1, period)
        for start in range(32, 223, 19):
            direct = [0]*4
            answer = [0]*4
            unchecked = [0]*4
            for site, x, y in sites:
                rank_index, residue = divmod(site-start, odd*period)
                if residue == 0 and 0 <= rank_index < 4:
                    direct[rank_index] ^= 1
                if (site-start) % odd:
                    continue
                delta = ((start-site)//odd) % period
                i = (site-start+odd*delta)//(odd*period)
                if not 0 <= i < 4:
                    continue
                a = (7+inverse*(x-27*start)) % period
                c = (7-inverse*y) % period
                assert (c-a) % period == delta
                if a.bit_count() == c.bit_count():
                    answer[i] ^= comb(c, a) % 2
                    unchecked[i] ^= 1
                if delta and comb(c, a) % 2:
                    extra += 1
            assert direct == answer
            missed += sum(x != y for x, y in zip(direct, unchecked))
            comparisons += 4
    assert missed and extra
    print("rotated comparisons, unchecked errors, excess dominated sites",
          comparisons, missed, extra)


if __name__ == "__main__":
    chain_checks()
    rank_checks()
    gate_checks()
    rotated_checks()
    physical_bounds()
