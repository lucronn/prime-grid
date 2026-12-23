"""Shared mixed-index masks, small endpoint readers and conditional table sizes."""

from collections import Counter
from fractions import Fraction as Fr
from functools import reduce
from math import ceil, isqrt
from operator import xor
from unittest.mock import patch

from prime_norm_half_lottery_linear import HI, LO
from prime_norm_half_lottery_period import positive_count
from prime_norm_half_lottery_pull import encode, first, recover, second
from prime_norm_prefix import H, LOSS
from theta_decode import Field, MODULI


def nearest(num, den):
    return (2*num+den)//(2*den)


def location(v, branch, t, size, grid, step, origin):
    """Integer approximation to (S-origin)/step in units of one grid denominator."""
    x = nearest(grid*(12*v+6*branch-1), 12*size)
    y = nearest(grid*(16*t+3), 16*size)
    c = nearest(256*size**2, step)
    d = nearest(256*(96*origin+31), 96*step)
    return c*(6*x*x+8*y*y)-d*grid**2, 256*grid**2


def unaries(limit):
    bound = isqrt(limit//6)+2
    axis = range(-bound, bound+1)
    left = [(first(v, e), v, e) for e in (0, 1) for v in axis if first(v, e) <= limit]
    right = [(second(t), t) for t in axis if second(t) <= limit]
    return left, right


def raw_polynomial(left, right):
    binary = reduce(xor, (1 << g for g, _ in right), 0)
    return reduce(xor, (binary << f for f, _, _ in left), 0)


def mixed_points(left, right, origin, step):
    lookup = {g % step: (g, t) for g, t in right}
    assert len(lookup) == len(right)
    for f, v, branch in left:
        partner = lookup.get((origin-f) % step)
        if partner is not None:
            g, t = partner
            yield f, v, branch, g, t


def tiny():
    stats = Counter()
    field = Field(4)
    tags = [encode(field, [j], 3) for j in range(8)]
    with patch.dict(MODULI, {4: 0x9}):
        wrap = Field(4)
    for size in (128, 256, 512, 1024, 2048):
        for n in (4, 8):
            u = size//(8*n)+1
            stride = 4*size*u
            length = n*stride
            base = 49*size**2//64
            for origin in range(base+1, base+21):
                if (96*origin+31) % 5 != 2:
                    continue
                clip = origin+length-1
                left, right = unaries(clip)
                assert max(f for f, _, _ in left) <= clip
                assert origin < 2*length and 2*clip-origin < 4*length
                stats["clip at least two periods"] += clip >= 2*length
                poly = raw_polynomial(left, right) if size <= 512 else None
                for odd in (1, 5):
                    h, rem = divmod(u, odd)
                    if rem or h <= 1:
                        continue
                    step = 4*size*odd
                    inverse = pow(h, -1, n)
                    cells = Counter()
                    stats["panels"] += 1
                    for f, v, branch, g, t in mixed_points(left, right, origin, step):
                        z = (f+g-origin)//step
                        slot, start = divmod(z, h)
                        j = z % n
                        r = (j-start)*inverse % n
                        lo = 4*size
                        res = (f//lo-(origin-g)//lo)*pow(odd, -1, n) % n
                        assert j == res and r == slot % n
                        bad = (f//lo+(g-origin)//lo)*pow(odd, -1, n) % n
                        stats["dropped carry"] += bad != j
                        stats["dropped inverse"] += (j-start) % n != r
                        stats["low cut"] += (z % (4*n) < n) != (0 <= slot < n)
                        alpha = f//step
                        beta = -((origin-g)//step)
                        assert alpha+beta == z
                        assert (alpha+h-1-start)//h + beta//h == slot
                        assert f//stride-((origin+start*step-g)//stride) == slot
                        num, den = location(v, branch, t, size, 64*n, stride, origin)
                        half = int(2*start >= h)
                        predicted = nearest(num-(1+2*half)*(den//4), den)
                        assert predicted == slot
                        stats["wrong half"] += nearest(num-den//4, den) != slot
                        coarse, scale = location(v, branch, t, size, 128, length, origin)
                        lower = 1 if r >= n//2 else -1
                        assert (lower*scale <= 4*coarse < (lower+4)*scale) == (0 <= slot < n)
                        stats["real checks"] += 1
                        if 0 <= z < n*h:
                            cells[start, j] += 1
                            stats["in range"] += 1
                    for start in range(h):
                        e = origin+start*step
                        word = [0]*4
                        direct = Counter()
                        for f, _, _, g, _ in mixed_points(left, right, e, stride):
                            slot = f//stride-((e-g)//stride)
                            assert -2*n <= slot < 4*n
                            direct[slot] += 1
                            if 0 <= slot < n:
                                j = (start+h*slot) % n
                                word = [x ^ y for x, y in zip(word, tags[j])]
                        expected = [j for j in range(n) if cells[start, j] % 2]
                        assert encode(field, expected, 3) == word
                        stats["words"] += 1
                        stats["nonzero words"] += any(word)
                        limit = e+(n-1)*stride
                        short = (113*length+31)//32
                        assert short > limit and short+e > 2*limit
                        for i in range(n):
                            j = (start+h*i) % n
                            assert cells[start, j] == direct[i]
                            target = e+i*stride
                            assert direct[i] == positive_count(target)
                            stats["labels"] += 1
                            if poly is None:
                                continue
                            # Compute the entire twist at this target from the raw XOR product.
                            value = plain = 0
                            for turn in range(-2, 4):
                                index = target+turn*length
                                coeff = (poly >> index) & 1 if index >= 0 else 0
                                assert coeff == direct[i+turn*n] % 2
                                if coeff:
                                    value ^= wrap.power(2, turn)
                                    plain ^= 1
                            assert value & 1 == direct[i] % 2
                            stats["plain wrap"] += plain != value & 1
                            stats["quartic projections"] += 1
                        if poly is not None:
                            if short+e > 2*clip:
                                restricted = poly
                            else:
                                restricted = raw_polynomial(*unaries(limit))
                            folded = restricted ^ (restricted >> short)
                            for i in range(n):
                                assert folded >> (e+i*stride) & 1 == direct[i] % 2
                                stats["short cycle"] += 1
    print("mixed and single-start checks", dict(stats))
    for key in ("dropped carry", "dropped inverse", "low cut", "wrong half", "plain wrap"):
        assert stats[key] > 0


def binary_rank(rows):
    pivots = {}
    for row in rows:
        while row:
            pivot = row.bit_length()-1
            if pivot not in pivots:
                pivots[pivot] = row
                break
            row ^= pivots[pivot]
    return len(pivots)


def ranks():
    stats = Counter()
    with patch.dict(MODULI, {4: 0x9}):
        field = Field(4)
    assert field.power(2, 4) == 9
    assert [field.power(2, j) & 1 for j in range(-3, 5)] == [1, 0, 0, 1, 0, 0, 0, 1]
    # The trace pairing supplies the linear constant-coordinate projection.
    def trace(x):
        return reduce(xor, (field.power(x, j) for j in (1, 2, 4, 8)))

    dual, = [b for b in range(16)
             if all(trace(field.mul(b, x)) == x & 1 for x in range(16))]
    print("trace dual", dual)
    for n in (4, 8, 16, 32, 64):
        offset = 49*n//32
        for factor in (1, 3, 5):
            size = n*factor
            begin = 49*size//32
            rows = [((1 << size)-1) << (begin+size-1-k) >> (size-1)
                    for k in range(size+begin)]
            assert binary_rank(rows) == size+begin
            for k in (0, begin, size+begin-1):
                assert rows[k] == sum(1 << (l+begin) for l in range(-begin, size)
                                      if 0 <= k+l < size)
            stats["full ranks"] += 1
        root = field.power(2, pow(n, -1, 15))
        factors = [field.power(root, j) for j in range(15)]
        weights = [field.mul(dual, factors[-j % 15]) for j in range(n)]
        traces = [trace(x) for x in range(16)]
        for k in range(n+offset):
            for l in range(-offset, n):
                r = (k+l) % n
                term = field.mul(factors[k % 15], factors[l % 15])
                actual = traces[field.mul(term, weights[r])]
                assert actual == int(0 <= k+l < n)
                stats["scalar entries"] += 1
        for d in {offset-n, 2, n//4}:
            if d < 2:
                continue
            blocks = []
            for s, t in ((0, 0), (0, 1), (d-1, 0), (d-1, 1)):
                block = [sum(int(n+d <= (p+q)*n+s+t < 2*n+d) << (2-p) for p in range(3))
                         for q in range(3)]
                blocks.append(block)
            assert blocks[:3] == [[1, 2, 4]]*3
            assert blocks[3] == [2, 4, 0] and binary_rank(blocks[3]) == 2
            stats["nilpotent panels"] += 1
    print("complete masks", dict(stats))


def decoder():
    stats = Counter()
    with patch.dict(MODULI, {25: 0x9}):
        for width, capacity in ((23, 3), (24, 5), (25, 10)):
            field = Field(width)
            n = 2**width
            for h in (3, n-1, 3*n+17):
                for a in (0, h//2, h-1):
                    for slots in ((), (0,), (n-1,), (0, n-1),
                                  (*range(capacity-1), n-1), tuple(range(n-capacity, n))):
                        positions = [(a+h*i) % n for i in slots]
                        decoded = recover(field, encode(field, positions, capacity))
                        assert decoded is not None
                        assert tuple(sorted((j-a)*pow(h, -1, n) % n for j in decoded)) == slots
                        stats["round trips"] += 1
    print("physical addresses", dict(stats))


def leading_slot(xbin, ybin, n, correction, half):
    """Shared prefix reader. The large positive terms are unsigned 64-bit."""
    grid = 64*n
    x, y = 2*xbin+1, 2*ybin+1
    radius = 3*(x*x//2)+1+2*y*y
    assert 0 <= radius < 2**64
    # Both divisions by powers of two are rounded shifts.
    coarse = nearest(radius, grid*grid//1024)-784
    base = nearest(radius, 8*n)-392*n
    signed = base-nearest(correction*coarse, 1024)-64*(1+2*half)
    # A second evaluation uses a bias for the residual correction and slot.
    u = abs(x)//2
    v = abs(y)//2
    assert 6*u*(u+1)+8*v*(v+1)+3 == radius
    shifted = (correction*(coarse+784)+131072-784*correction+512)//1024
    biased = (base+392*n+120*n+256-shifted-64*(1+2*half))//256
    assert biased == nearest(signed, 256)+2*n
    return signed


def sharp_grid():
    stats = Counter()
    ratio = Fr(1, 2**27)
    # Bound the midpoint radius error by weighted Cauchy on the clipped inputs.
    assert 14*Fr("2.534") < Fr("5.96")**2
    assert Fr("5.96")+Fr(4, 64*2**23) < 6
    assert Fr("2.535")*(64*2**25)**2 < 2**64
    error = Fr(1, 4)+Fr(12, 64)+(Fr("6.36")*Fr("1.8")+1+Fr(86, 2048))/256
    assert error+Fr(1, 2**20) < Fr(".487")
    print("shared mask error upper", float(error+Fr(1, 2**20)))
    maximum = Fr(0)
    for width in (23, 24, 25):
        n = 2**width
        grid = 64*n
        for wheel in (Fr(1, 3*2**56), Fr(1, 3*2**55)):
            theta = 8192*n*n*wheel
            tau = round(theta)
            assert 0 <= tau <= 86 and theta <= Fr(256, 3)
            for eighth in range(8):
                correction = nearest(tau*(2*eighth+1), 16)
                for end in (eighth, eighth+1):
                    delta = 16*n*wheel*end/8
                    exact = 512*n*delta/(1+delta)
                    assert delta <= ratio and abs(exact-correction) < Fr("6.36")
                    stats["slope endpoints"] += 1
                    for j in range(-8, 9):
                        for k in range(-8, 9):
                            xb, yb = grid*j//16, grid*k//16
                            xx = 6*(2*xb+1)**2
                            yy = 8*(2*yb+1)**2
                            if max(xx, yy) > (Fr(49, 64)+(1+delta)/2)*4*grid**2:
                                continue
                            midpoint = Fr(xx+yy, 4*grid**2)
                            true = 2*n*(midpoint-Fr(49, 64))/(1+delta)
                            for half in (0, 1):
                                proposed = leading_slot(xb, yb, n, correction, half)
                                diff = abs(Fr(proposed, 256)+Fr(1+2*half, 4)-true)
                                assert diff < Fr(".05")
                                maximum = max(maximum, diff)
                                stats["midpoint checks"] += 1
                                other = leading_slot(xb, yb, n, correction, 1-half)
                                stats["half changes rounded slot"] += nearest(proposed, 256) != nearest(other, 256)
        # Lower-left corner unperturbed phase, then the linear increment at 19/64.
        assert (14*19**2-49*64)*2*n % 64**2 == 0
        residues = {57*p % 256 for p in range(256)}
        assert len(residues) == 256
        # The unknown base phase is arbitrary. Choose a residue within 1/512 of .49.
        drift = Fr(12*256**2, 32**2*n) + Fr(57*256, 256)*ratio + Fr(1, 2**40)
        assert drift < Fr(".0001")
        for phase in range(256):
            p = (125-phase)*pow(57, -1, 256) % 256
            assert (phase+57*p) % 256 == 125
            stats["phase cells"] += 1
        # Opposite corners of side 1/256 of the cell on each axis.
        span = Fr(133, 256)
        low, high = Fr(".49")-Fr(1, 512)-drift, Fr(".49")+Fr(1, 512)+drift
        assert 0 < low and high+span/256 < Fr(1, 2)
        assert low+span*255/256 > 1 and high+span < Fr(3, 2)
        # Both corner tiles are much larger than the mixed error.
        assert 117_522_230-2*(width+5+8)-4 > 107_335_393
    print("prefix and obstruction", dict(stats), "largest sampled midpoint error", float(maximum))


def occupancy():
    n = 2**25
    d, qbits = 117_521_287, 214_670_570
    gap = H-qbits-d
    assert gap == 983
    assert 2*(170+321) < gap and 2*(203+288) < gap
    assert 2**50*(Fr(1, 2**288)+Fr(1, 2**321)) < Fr(1, 2**237)
    # n address intervals, two total intervals, one averaged pair and one extra bound.
    exceptional = (n+2)*Fr(1, 2**(2*(321-40))) + Fr(1, 2**(2*(237-40))) + Fr(1, 2**(2*(314-40)))
    assert exceptional < Fr(1, 2**380)
    assert Fr(H, 20)+29*1024+2**19 < 17_200_000
    assert 117_522_230-1-17_200_000 == 100_322_229
    assert H-220_000_000+3_000_000+2 == 115_192_842
    assert 115_192_842+128 < 117_522_230
    assert (48_574_163//20 + 2**19) < 3_000_000
    prob_lo = 1/(Fr(".03240017180909")*(H-33)*HI)
    prob_hi = 1/(Fr(".03240017066179")*(H-34)*LO)
    ratio = 1+Fr(1, 2**27)
    eps = Fr(1, 2**40)
    mu_lo = (n*prob_lo-eps)/ratio
    mu_hi = n*prob_hi*ratio+eps
    nu_hi = n*(n-1)*prob_hi**2+eps
    assert (prob_lo-eps)/ratio > Fr(1, 2**23)
    assert mu_lo > Fr("4.49765") and mu_hi < Fr("4.51") and nu_hi < Fr("20.2291")
    extra = n*prob_hi*ratio*(H-34)/(H-290)/2**25+eps+Fr(n, 2**126)
    assert extra < Fr(1, 2**22)
    for z in range(65):
        assert (z-4)*(z-5) >= 0
        assert z*(22-z) <= 121*int(1 <= z <= 21)
        assert z*(11-z) <= 30*int(1 <= z <= 10)
    upper = (nu_hi-8*mu_lo+20+121*extra)/(13*mu_lo+20-Fr(121, 10))
    assert 1-upper > Fr(".9359")
    print("mu brackets, nu upper, extra, slope fraction lower",
          *(float(value) for value in (mu_lo, mu_hi, nu_hi, extra, 1-upper)))
    # Reproduce the existing price using the same error allowances as the sampler.
    u, v = prob_lo-Fr(1, 2**201), prob_hi+Fr(1, 2**201)
    debit = n*(v*(H-34)/(H-290)/2**25+Fr(1, 2**127))
    gross = (10*n*u-n*(n-1)*(v*v+Fr(1, 2**222)))/30
    net = gross-LOSS-debit-Fr(1, 2**89)-Fr(1, 2**128)
    assert net > Fr(".82291974")
    raw = 4*Fr(81, 32)*Fr(".999992314219386400")/Fr("3.14159")+Fr(1, 2**70)
    assert raw < Fr("3.22287")
    depth, tail = H-d-34, d-2
    squares, linear = 2*depth+tail, 3*depth+tail
    assert (squares, linear) == (546_864_323, 761_535_842)
    fixed = (365-75)*86400-10800-2*squares*Fr(".0066899224")-Fr(2*n+251, 1000)
    budgets = (fixed-12049-Fr(2*linear, 1000), fixed-2411)
    print("raw upper, uncapped floor and seconds", float(raw), float(net), [int(b) for b in budgets])
    for cap in (2**29, 10*n, 11*n):
        score = net-Fr("3.22287")*n/cap
        assert score > Fr(".5")
        print("raw cap, conditional floor, residual seconds", cap, float(score),
              [int(b-Fr(cap, 200)) for b in budgets])


def partial_starts():
    stats = Counter()
    for size in (128, 256, 512):
        for n in (4, 8):
            u = size//(8*n)+1
            stride = 4*size*u
            base = 49*size**2//64
            for origin in range(base+1, base+11):
                if (96*origin+31) % 5 != 2:
                    continue
                left, right = unaries(origin+n*stride-1)
                for odd in (1, 5):
                    h, rem = divmod(u, odd)
                    if rem or h <= 1:
                        continue
                    step = 4*size*odd
                    indexed = []
                    for f, _, branch, g, _ in mixed_points(left, right, origin, step):
                        z = (f+g-origin)//step
                        slot, a = divmod(z, h)
                        indexed.append((slot, 2*a//h, a, branch))
                        stats["negative"] += slot < 0
                    # Direct integer degrees, grouped by the containing real half.
                    # Avoid recomputing all unmatched pairs for each bit depth.
                    halves = Counter()
                    for f, _, branch in left:
                        for g, _ in right:
                            degree = f+g-origin
                            turn, residual = divmod(degree, stride)
                            if (degree-turn*stride) % step == 0:
                                halves[turn, 2*residual//stride, degree, branch] += 1
                    for r in range(1, 6):
                        count = 1 << r
                        expected = Counter((i, side, a % count, branch) for i, side, a, branch in indexed)
                        actual = Counter()
                        for (i, side, degree, branch), mult in halves.items():
                            for a0 in range(count):
                                good = (degree-step*(a0+i*h)) % (count*step) == 0
                                if good:
                                    actual[i, side, a0, branch] += mult
                                    stats["low mistaken for exact"] += mult*int(degree != step*(a0+i*h))
                                wrong = (degree-step*a0) % (count*step) == 0
                                stats["omitted slot shift"] += mult*int(wrong != good)
                        assert expected == actual
                        stats["partial panels"] += 1
                        stats["occupied groups"] += len(actual)
    assert min(stats[key] for key in ("negative", "omitted slot shift", "low mistaken for exact")) > 0
    print("partial start controls", dict(stats))

    r = 6_790_000
    bits = 214_670_565+r
    assert bits < 2**28
    main = 2*166_096_400-bits-240-4
    error = (bits+1)//2+110
    assert main-error > 1500
    area = Fr("3.14159")/(16*Fr("1.7321"))-Fr(1, 2**80)
    assert area > Fr(".113")
    grid = 64*2**25
    cells = int(Fr(".113")*grid**2)
    seconds = int(Fr(cells*251, 8*320*10**9))
    assert seconds > 365*86400
    print("tile main lower, error upper, gap, occupied cells lower, floor seconds",
          main, error, main-error, cells, seconds)


if __name__ == "__main__":
    tiny()
    ranks()
    decoder()
    sharp_grid()
    occupancy()
    partial_starts()
