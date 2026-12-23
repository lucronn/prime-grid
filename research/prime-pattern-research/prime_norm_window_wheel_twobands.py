"""Unwrapped short directions, Fourier interpolation and signed dyadic masks."""

from bisect import bisect_left, bisect_right
from cmath import exp
from collections import Counter, defaultdict
from decimal import Decimal as D
from fractions import Fraction as F
from functools import reduce
from itertools import product
from math import comb, isqrt, pi
from operator import xor

from prime_norm_window_guarded_rows import prime
from prime_norm_window_wheel_panels import HI, LO
from prime_norm_window_wheel_wrap import COST, P1_HI, YEAR


R_BITS = 166_096_404+128
V_BITS = R_BITS+112
WHEEL_BITS = 48_402_918
LENGTH = 2**19
COUNT = 16*LENGTH
WIDTH = 2*166_096_404-4
A_BITS = 110_730_963


def population(bits):
    start = D(2)**bits
    return 2*start/(2*start).ln()-D("1.25506")*start/start.ln()


def calendar():
    # No physical shifts or wheels are materialized.
    assert WIDTH-A_BITS-R_BITS == 55_365_309
    assert A_BITS+WHEEL_BITS+V_BITS+2 < WIDTH
    assert 2**81 < 3_317_044_064_679_887_385_961_981
    assert V_BITS-R_BITS-20 == 92
    assert R_BITS+61 < 60*2**22
    assert population(60) > 2**54
    assert 3+D(2).ln()*R_BITS*2 < 2**30
    assert 6*(1-D(1)/32)**2048 + 102*D(2)**-86 < D(2)**-78
    assert 2**23*D(24).sqrt()*(-D(2)*178000**2/(V_BITS+3*WHEEL_BITS)).exp() < D(2)**-259
    cap = (V_BITS+WHEEL_BITS)//2+178000+6
    savings = (110_880_932-cap)*D(".005")
    old_proofs = COST-75*86400-1
    new_proofs = old_proofs-savings
    free = YEAR-COST+savings-9400-D(".0010003")*COUNT
    tape = (V_BITS+4096*79+34*166+7)//8
    assert 4096*79+34*166 < 6*2048*59+102*147
    print("cap, T4 proof seconds, saved, percent, factor", cap, new_proofs,
          savings, 100*savings/old_proofs, old_proofs/new_proofs)
    print("tape bytes, savings vs wrapped, per bit and total remaining",
          tape, 100*(1-D(tape)/28_202_904), free/23, free)
    print("charge if all 16 setups, six-prime tape bytes", free-15*9400,
          (V_BITS+6*2048*59+102*147+7)//8)
    assert (1-2*population(80)/2**80)**4096+34*D(2)**-85 < D(2)**-78
    assert ((3*LENGTH+1)*2**81).bit_length() <= 102
    print("shared band widths", ((3*LENGTH-2)*2**81).bit_length(),
          ((2*LENGTH-1)*2**81).bit_length())


def bias(bits):
    # Real-frequency errors. Keep mean absolute and root mean square separate.
    count = population(bits)
    factors = (R_BITS+bits+1)//bits
    rms = 2*(D(4)*factors/count).sqrt()+D(5)/2**bits
    absolute = 2*(3+D(2**(bits+1)).ln())*factors/count+D(5)/2**bits
    return rms, absolute


def credit(rms, absolute):
    lower = LENGTH*LO
    upper = LENGTH*HI
    error = COUNT*rms*(2*HI).sqrt()
    pair = HI**2*(1+D(2)**-92)+2*HI*absolute
    factorial = LENGTH*(LENGTH-1)*pair
    even = (1+(1-2*upper)**8)/2
    gross = 8*(1+even)*(lower-factorial)*(1-upper)**7
    loss = D(".002002")+COUNT*P1_HI*D(2)**-23+D(2)**-59+D(2)**-259
    return gross-error-loss, gross-9*error-loss, error, pair


def estimates():
    for bits in (80, 72):
        rms, absolute = bias(bits)
        net, coarse, mean, pair = credit(rms, absolute)
        print("tent exponent, RMS, first, main, coarse, mean debit, pair",
              bits, *(f"{x:.12g}" for x in (rms, absolute, net, coarse, mean, pair)))
        if bits == 80:
            assert net > D(".51")
    for delta in (D(0), D(2)**-60):
        print("uniform and short comparison", delta, credit(delta, delta)[:2])


def tangent_params():
    x = LENGTH*LO
    h = 4*(1-x)**7*(3+(1-2*x)**8)
    derivative = -7*h/(1-x)-64*(1-x)**7*(1-2*x)**7
    slope = h+x*derivative
    assert slope > 0
    return x, h*x, slope


def tangent(rounded):
    x, y, slope = tangent_params()
    prices = []
    for alpha in range(176, 1025):
        constant = alpha*x*x-y+slope*x
        assert constant > 0
        beta = slope+2*alpha*x-2*(alpha*constant).sqrt()+D("1e-40")
        assert beta > 0 and (slope+2*alpha*x-beta)**2 < 4*alpha*constant
        assert y+slope*(D(".5")-x)-alpha*(D(".5")-x)**2 < 0
        assert slope-2*alpha*(D(".5")-x) < 0
        prices.append((alpha, beta))
    first = {}
    for bits in range(54, 81):
        divisors = (R_BITS+1+bits)//bits
        rho = population(bits)
        if rounded:
            weight = D("1.00001")*divisors/rho
            rms = 2*weight.sqrt()+D(5)/2**bits
            absolute = 2*weight+D(5)/2**bits
        else:
            rms = 2*(D("3.468")*divisors/rho).sqrt()+D(5)/2**bits
            absolute = bias(bits)[1]
        assert (1-2*rho/2**bits)**4096+51*D(2)**-85 < D(2)**-78
        band = HI*(1+D(2)**-91)
        norm = LENGTH*(HI-LO+rms*band.sqrt())
        pairs = LENGTH*(LENGTH-1)*(HI+absolute)*band
        debit = D(".002002")+COUNT*P1_HI*D(2)**-23+D(2)**-59+D(2)**-259
        best, alpha, beta = max((y-a*norm**2-b*pairs-debit, a, b) for a, b in prices)
        for target in (D(".5"), D(".51")):
            if best >= target and target not in first:
                first[target] = bits
        if rounded and bits == 61:
            assert alpha == 250 and beta < D('8.361452')
            net = y-alpha*norm**2-D('8.361452')*pairs-debit
            assert net > D('.51069252')
            print('61-bit lower endpoint, rounded debit, net', net)
        if 58 <= bits <= 63:
            print("exponent, tangent, alpha, beta, RMS norm, pair moment",
                  bits, *(f"{a:.12g}" for a in (best, alpha, beta, norm, pairs)))
    print("random rounding, first crossings", rounded, first)
    assert len(first) == 2
    return first[D(".51")]


def tangent_laws(stats):
    x, y, slope = tangent_params()
    alpha, beta = 270, D("8.33")
    for n in range(1, 41):
        for empty in range(n+1):
            for one in range(n+1-empty):
                p0, p1 = D(empty)/n, D(one)/n
                p2 = 1-p0-p1
                mean = p1+2*p2
                observed = 8*p1*p0**7*(1+(1+(1-2*p1)**8)/2)
                linear = y+slope*(mean-x)-beta*2*p2
                assert observed >= linear-alpha*(mean-x)**2
                stats["dropped quadratic"] += linear > observed
                stats["tangent laws"] += 1


def sample_checks(bits, stats):
    for q in range(3, 300, 2):
        assert prime(q) == all(q % j for j in range(2, isqrt(q)+1))
        stats["prime tests"] += 1
    for q in (3, 5, 11, 13, 31):
        counts = Counter(i+j+1 for i in range(q//2) for j in range(q//2+1))
        assert all(counts[h] == min(h, q-h) for h in range(q))
        stats["tent samples"] += sum(counts.values())
    for end in (bits, 63, 80):
        q = next(t for t in range(2**end+1, 2**end+2000, 2) if prime(t))
        for h in (1, 2, q//2, q-1):
            rem = (-h*pow(2, R_BITS, q)) % q
            assert 0 < rem < q
            assert rem+(LENGTH-1)*(q+2*rem) < 2**(end+22)
            stats["endpoint residues"] += 1


def squared_checks(stats):
    cutoff = 1 << 20
    rad = D(4)*(cutoff+1)/2**54
    assert 1/(1-rad**2/6)**2+D(2)/cutoff < D("1.00001")
    for size, q in product((8, 16, 32, 64), (3, 5, 7)):
        base = [i*pow(q, -1, size) % size for i in range(q)]
        rounded = [(h*size+b)//q for h in range(q) for b in range(q)]
        assert Counter(rounded) == Counter((i-j) % size for i in base for j in base)
        for k in range(size):
            points = [exp(2j*pi*k*j/size) for j in range(size)]
            left = sum(points[i] for i in rounded)
            right = abs(sum(points[i] for i in base))**2
            assert abs(left-right) < 1e-10
            stats["squared modes"] += 1
        for h, b in product(range(1, q), range(q)):
            t = (h*size+b)//q
            residue = t*q-h*size
            assert -q < residue < q
            assert 0 < residue+q < 2*q and 0 < 2*residue+3*q < 5*q
            stats["rounded offsets"] += 1


def average(weights, theta):
    return sum(weight*exp(2j*pi*theta*x) for x, weight in enumerate(weights))


def interpolation(stats):
    for size in (8, 16, 32):
        tent = [4*min(j, size-j)/size for j in range(size)]
        weights = Counter(1+a+b for a in range(size//2) for b in range(size//2))
        assert all(weights[x] == tent[x]*size/4 for x in range(size))
        for t in range(4*size):
            theta = t/(4*size)
            coefficients = [average(tent, theta-k/size)/size for k in range(size)]
            total = sum(map(abs, coefficients))
            assert abs(total-2) < 1e-11
            ones = [1/size]*size
            uniform = sum(abs(average(ones, theta-k/size)) for k in range(size))
            stats["flat norm over two"] += uniform > 2+1e-9
            stats["interpolations"] += 1
            for q in (3, 5, 7):
                raw = [0.0]*size
                for b in range(q):
                    raw[b*pow(q, -1, size) % size] += 1/q
                target = [0.0]*size
                for h in range(q):
                    point = (h*size+q-1)//q
                    assert point*q % size < q
                    target[point] += 4*min(h, q-h)/(q*q-1)
                weighted = [a*b for a, b in zip(raw, tent)]
                assert sum(abs(x-y) for x, y in zip(target, weighted)) <= 5/q
                actual = average(weighted, theta)
                interpolated = sum(ck*average(raw, k/size) for k, ck in enumerate(coefficients))
                assert abs(actual-interpolated) < 1e-11
                stats["rounded distributions"] += 1
        for q, p in product((3, 5, 7), repeat=2):
            first = [i*pow(q, -1, size) % size for i in range(q)]
            second = [i*pow(p, -1, size) % size for i in range(p)]
            sums = [(a+b) % size for a in first for b in second]
            for k in range(size):
                points = [exp(2j*pi*k*j/size) for j in range(size)]
                lhs = sum(points[i] for i in sums)
                rhs = sum(points[i] for i in first)*sum(points[i] for i in second)
                assert abs(lhs-rhs) < 1e-10
                stats["product modes"] += 1


def panel_law(stats):
    # Exhaust two short panels per arm, with arbitrary flags on the first eight levels.
    for q in (3, 5):
        offsets = [(h*4+q-1)//q for h in range(1, q)
                   for _ in range(min(h, q-h))]
        for flags in range(256):
            for v, d in product(range(2), offsets):
                def flag(index):
                    return flags >> index & 1

                hits = [flag(v+a)+flag(v+a+2*d+1) for a in offsets]
                mean = F(sum(hits), len(hits))
                pairs = F(sum(k*(k-1) for k in hits), len(hits))
                counts = Counter(x+y for x in hits for y in hits)
                single = F(counts[1], len(hits)**2)
                even = F(sum(n for k, n in counts.items() if k % 2 == 0), len(hits)**2)
                observed = (1+even)*single
                ideal = F(1, 3)
                predicted = 2*(1-ideal)*(ideal-pairs)*(1+(1+(1-2*ideal)**2)/2)
                assert observed >= predicted-4*abs(ideal-mean)
                stats["clamp laws"] += 1


def tags(x, a, radix):
    t, bottom = divmod(x, a)
    high, middle = divmod(t, radix)
    return bottom, middle, high


def decoded(x, y, offset, slope, length, radix, upper, stats):
    if x[0] != y[0]:
        return []
    start, step = offset[0], slope[0]
    matches = []
    for borrow, wrap in product((0, 1), repeat=2):
        lo = x[1]-y[1]+borrow*radix-start
        if not 0 <= lo < length*step or lo % step:
            continue
        hi = x[2]-y[2]-borrow+wrap*upper-offset[1]
        if step*hi == slope[1]*lo:
            matches.append(lo//step)
            stats["middle borrow"] += borrow
            stats["final wrap"] += wrap
            stats["no middle borrow"] += 1-borrow
            stats["no final wrap"] += 1-wrap
        stats["missing borrow"] += bool(borrow and step*(hi+borrow) == slope[1]*lo)
        stats["lost high"] += step*hi != slope[1]*lo
    return matches


def range_index(vertical, slope):
    index = defaultdict(list)
    g, h = slope
    for tags_at_middle in vertical.values():
        for low, mid, top in tags_at_middle:
            index[low, mid % g, h*mid-g*top].append(mid)
    for group in index.values():
        group.sort()
    return index


def range_ranks(horizontal, index, offset, slope, length, radix, upper, stats):
    ranks = Counter()
    g, h = slope
    for low, mid, top in horizontal:
        for borrow, wrap in product((0, 1), repeat=2):
            a = mid+borrow*radix-offset[0]
            b = top-borrow+wrap*upper-offset[1]
            group = index.get((low, a % g, h*a-g*b), ())
            start = bisect_left(group, a-(length-1)*g)
            end = bisect_right(group, a)
            for y in group[start:end]:
                ranks[(a-y)//g] += 1
            stats["indexed ranges"] += 1
    return ranks


def scalar_checks(stats):
    # Expand the grouped sites and compare actual neighbors of the centered order.
    for period in (128, 256, 512):
        for a, width, odd in product((2, 4), (2, 4, 8), (1, 3, 5)):
            order = period-1-a*(width-1)
            for diff in range(period):
                row = period-1-pow(odd, -1, period)*diff % period
                hit = comb(row, order) & 1
                address = sum((hit ^ (comb(row, order+a*j) & 1))*j
                              for j in (1, 2, 4) if j < width)
                selected = [i for i in range(width) if a*odd*i % period == diff]
                assert (hit, address) == (len(selected), sum(selected))
                stats["expanded coefficients"] += 1


def signed_checks(stats, rounded):
    radix, upper, a, wheel, length = 256, 256, 2, 5, 4
    period = radix*upper*a
    edge = isqrt(period//2)+1
    left = [2*x*x+x for x in range(-edge, edge+1) if 2*x*x+x < period//2]
    right = [9*z*z-2*z for z in range(-edge, edge+1) if 9*z*z-2*z < period//2]
    sites = Counter(f+g for f in left for g in right)
    for q in (3, 5, 7):
        for direction in range(1, q):
            w = 1+2*((direction*radix+q-1)//q)
            if rounded:
                w = 3+2*((direction*radix+(direction+1) % q)//q)
            step = q*w % radix, q*w//radix
            contraction = q*pow(wheel, -1, period) % period
            inverse = pow(wheel*w, -1, period)
            slope = a*wheel*w
            for v in (0, 9):
                base = 17+a*wheel*v
                horizontal = [tags(contraction*(f-base) % period, a, radix) for f in left]
                vertical = defaultdict(list)
                for g in right:
                    tag = tags(-contraction*g % period, a, radix)
                    vertical[tag[:2]].append(tag)
                index = range_index(vertical, step)
                groups = [[], []]
                for h in range(1, q):
                    off = (h*radix+q-1)//q
                    if rounded:
                        off = 1+(h*radix+(h+direction) % q)//q
                    start = base+a*wheel*off
                    shift = q*off % radix, q*off//radix
                    assert shift[1] == h and shift[0] < (2 if rounded else 1)*q
                    assert shift[0]+(length-1)*step[0] < radix
                    assert shift[1]+(length-1)*step[1] < upper
                    assert start+slope*(length-1) < period
                    true = [sites[start+i*slope] for i in range(length)]
                    wrong = [sites[17+a*wheel*((v+off+i*w) % radix)] for i in range(length)]
                    stats["wrapped slots"] += sum((x-y) & 1 for x, y in zip(true, wrong))
                    recovered = Counter()
                    for x in horizontal:
                        for rank in range(length):
                            middle = (x[1]-shift[0]-rank*step[0]) % radix
                            for y in vertical.get((x[0], middle), ()):
                                for i in decoded(x, y, shift, step, length, radix, upper, stats):
                                    recovered[i] += 1
                    assert true == [recovered[i] for i in range(length)]
                    assert recovered == range_ranks(horizontal, index, shift, step, length,
                                                    radix, upper, stats)
                    hits = [i for i, count in enumerate(true) if count & 1]
                    par, address = len(hits) % 2, reduce(xor, hits, 0)
                    centered = [inverse*(s-start) % period for s, count in sites.items() if count & 1]
                    retained = [c for c in centered if c & (period-1-a*(length-1)) == 0]
                    assert len(retained) % 2 == par
                    assert reduce(xor, retained, 0)//a == address
                    stats["signed panels"] += 1
                    stats["sites"] += sum(true)
                    stats["cancellations"] += sum(count//2 for count in true)
                    groups[h % 2].append(hits)
                for arm in groups:
                    ranks = [j*length+i for j, hits in enumerate(arm) for i in hits]
                    word = reduce(xor, (reduce(xor, hits, 0) ^ (j*length if len(hits)&1 else 0)
                                        for j, hits in enumerate(arm)), 0)
                    assert word == reduce(xor, ranks, 0)
                    stats["zero singleton"] += ranks == [0]
                    stats["arm words"] += 1


if __name__ == "__main__":
    stats = Counter()
    calendar()
    estimates()
    tangent(False)
    bits = tangent(True)
    sample_checks(bits, stats)
    squared_checks(stats)
    for end in sorted({bits, 59, 61, 63}):
        print("rounded power, input bytes, two bands", end,
              (V_BITS+4096*(end-1)+51*166+7)//8,
              ((5*LENGTH-3)*2**(end+1)).bit_length(),
              ((2*LENGTH-1)*2**(end+1)).bit_length())
    tangent_laws(stats)
    interpolation(stats)
    panel_law(stats)
    scalar_checks(stats)
    signed_checks(stats, False)
    signed_checks(stats, True)
    print(dict(stats))
    assert all(stats[key] for key in ("flat norm over two", "middle borrow", "final wrap",
                                      "no middle borrow", "no final wrap", "lost high",
                                      "missing borrow", "wrapped slots", "cancellations",
                                      "zero singleton", "dropped quadratic"))
