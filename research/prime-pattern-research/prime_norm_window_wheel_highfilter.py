"""A rank-dependent high-bit wheel with a fixed shared low lattice."""

from collections import Counter
from decimal import Decimal as D
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, gcd, isqrt, prod

import prime_norm_window_wheel_binaryline as line
import prime_norm_window_wheel_prefix as prefix
import prime_norm_window_wheel_skipblocks as blocks


V_BITS = 110_730_954
K = 2*V_BITS-prefix.M_BITS
N = line.W-prefix.S-K
M = 48_403_200
LOW = N-M
CAPS = line.words.ordered.C
UNIT = (2*line.R+1)*line.LN2/3
GAIN_LO = CAPS.P0*UNIT
GAIN_HI = CAPS.P1*UNIT
BASE = D(".002002")+2*D(2)**-32+D(2)**-800
EPS = D(2)**-120


def physical():
    assert K == 1945 and N == 110730890
    assert M-48402919 >= 280 and LOW > 62000000
    assert N+2*V_BITS == line.K-4
    assert 2**18 < line.N < 2**19
    assert 10 < GAIN_LO < GAIN_HI < 11
    assert line.PL-D(2)**-280 > D(2)**-27
    assert 11*D(2)**-905*line.N*512 < D(2)**-800
    print("K n m low", K, N, M, LOW)
    print("wheel interval", f"{GAIN_LO:.13f}", f"{GAIN_HI:.13f}")


def affine(a, b, i, bits, cut):
    return ((a+i*b) % (1 << (bits+cut))) >> cut


def paired():
    cases = uncropped = 0
    for bits, cut, ranks in ((2, 2, 8), (3, 2, 8), (3, 3, 9)):
        for i, j in combinations(range(ranks), 2):
            full = range(1 << (bits+cut))
            pairs = Counter((affine(a,b,i,bits,cut), affine(a,b,j,bits,cut))
                            for a, b in product(full, repeat=2))
            assert len(pairs) == 1 << (2*bits)
            assert set(pairs.values()) == {1 << (2*cut)}
            short = range(1 << bits)
            wrong = {(affine(a,b,i,bits,0), affine(a,b,j,bits,0))
                     for a, b in product(short, repeat=2)}
            assert (len(wrong) < len(pairs)) == ((i-j) % 2 == 0)
            uncropped += len(wrong) < len(pairs)
            cases += 1
    print("pairs, uncropped failures", cases, uncropped)


def selected(start, scale, bits, m, primes, draw, shifted=True):
    modulus = prod(primes)
    units = prod(p-1 for p in primes)
    periods = (1 << m)//modulus
    raw, low = divmod(draw, 1 << (bits-m))
    high, rank = divmod(raw % (periods*units), units)
    residue = 0
    for p in primes:
        rank, digit = divmod(rank, p-1)
        factor = modulus//p
        residue += (digit+1)*factor*pow(factor, -1, p)
    origin = 17+72*(start+scale*low)
    step = 72*scale*(1 << (bits-m))
    target = (residue-int(shifted)*origin)*pow(step, -1, modulus) % modulus
    return low+((high*modulus+target) << (bits-m))


def wheel():
    cases = failed = omitted = 0
    for bits, m, primes in ((5, 4, (5,)), (7, 6, (5, 7)), (9, 8, (5, 7))):
        period = prod(primes)
        high = (1 << m)//period*period
        for start in range(1, 10):
            choices = Counter(selected(start, 128, bits, m, primes, x)
                              for x in range(1 << (bits+2)))
            passed = {x for x in range(1 << bits) if gcd(17+72*(start+128*x), period) == 1}
            assert set(choices) == {x for x in passed if x >> (bits-m) < high}
            assert max(choices.values())-min(choices.values()) <= 1
            omitted += len(passed-set(choices))
            for x in range(len(choices)):
                wrong = selected(start, 128, bits, m, primes, x, False)
                failed += wrong not in passed
            cases += 1
    assert failed and omitted
    print("wheel cases, wrong CRT, omitted viable", cases, failed, omitted)


def scores():
    checks = 0
    for j in range(12):
        for later in (0, Q(2, 3)):
            actual = 1 if j in (1, 2) else later if j in (0, 3) else 0
            assert later+(1-later)*(j-comb(j, 2)) <= actual
    for count in range(2, 6):
        for rates in product((0, Q(1, 64), Q(1, 16)), repeat=count):
            pairs = sum(x*y for x, y in combinations(rates, 2))
            assert pairs <= (count-1)*sum(rates)*Q(1, 32)
            checks += 1
    print("scores, nonuniform pair checks", 24, checks)


def small(shifted):
    sizes = ((1024, 20, 5, 4, (5,)), (4096, 36, 7, 6, (5, 7)))
    if shifted:
        sizes = ((2048, 24, 5, 4, (5,)), (8192, 48, 7, 6, (5, 7)))
    for v, width, bits, m, primes in sizes:
        stride = (1 << (bits+shifted))*v*v
        common = 7+v*(v//8+1)+3*v*v*shifted
        low_words = (0, 1, 2, 3, 1)
        starts = [common+(v*v//4)*c for c in low_words]
        ranks = 4
        labels = []
        for c, start in zip(low_words, starts):
            positions = []
            for i in range(ranks):
                draw = affine(47+17*c, 313+11*c, i, bits+3, 1)
                origin = start+i*stride
                high = selected(origin, v*v, bits, m, primes, draw)
                positions.append(origin+high*v*v)
            labels.append(positions)
        assert labels[1] == labels[-1]
        assert 2*width**2 < v and 4*stride <= (width*v//2)**2*2-width*v//2
        assert 4*stride <= (width*v//4)**2*9-2*(width*v//4)
        expected, actual = Counter(), Counter()
        for j, positions in enumerate(labels):
            for i, target in enumerate(positions):
                value = 17+72*target
                assert gcd(value, prod(primes)) == 1 and target//stride == i
                for first in (2, 16):
                    for y in range(first, isqrt(value//2)+1, 18):
                        square = value-2*y*y
                        x = isqrt(square)
                        if x > 0 and x*x == square:
                            expected[j, i, x, y] += 1
        stats = Counter()
        for z0 in range(v):
            _, _, query = blocks.setup(v, v//4, width, common, z0)
            for j, low in enumerate(low_words):
                for x, z in query(low):
                    stats["lifts"] += 1
                    target = blocks.norm(x, z)
                    i, remainder = divmod(target, stride)
                    if i >= ranks:
                        continue
                    assert (remainder-starts[j]) % (v*v) == 0
                    if target == labels[j][i]:
                        mask = (1 << (bits-m))-1
                        stats["unshifted miss"] += ((remainder//(v*v)) & mask) != (
                            ((remainder-starts[j])//(v*v)) & mask)
                    if remainder == labels[j][0] and i:
                        stats["frozen false"] += target != labels[j][i]
                    if (target-labels[j][i]) % ((v*v) << (bits-m)):
                        stats["low reject"] += 1
                        continue
                    stats["high tests"] += 1
                    if target == labels[j][i]:
                        stats["frozen miss"] += remainder != labels[j][0]
                        stats["first"] += i == 0
                        stats["last"] += i == ranks-1
                        stats["copies"] += j == len(labels)-1
                        actual[j,i,abs(12*x+3),abs(18*z-2)] += 1
        assert expected == actual
        print("blocks", v, "hits", sum(actual.values()), dict(stats))
        assert stats["frozen miss"]+stats["frozen false"] > 0
        if shifted:
            assert stats["unshifted miss"] == sum(actual.values()) > 0


def costs(g, h):
    room, old, powers = line.schedule(g, h)
    tape = (prefix.S+g*(K+2*(N+128+18))+7)//8
    room += D(old-tape)*(D(1)/10**9+D(1)/line.TRANSPORT)-9400
    return room, tape, powers


def inputs(wheel_on):
    lo, hi = (GAIN_LO, GAIN_HI) if wheel_on else (D(1), D(1))
    rate = line.PL*lo*(1-EPS)-D(2)**-240
    cap = 6*hi*(1+EPS)/(N*line.LN2)
    false_marks = line.PU/2**25+D(2)**-60+D(2)**-200 if wheel_on else line.UNION
    debit = hi*(1+EPS)*(false_marks+D(2)**-67+D(2)**-293)
    return rate, cap, debit


def floor_at(g, h, rate, pair, debit):
    credit = h*rate-comb(h, 2)*pair
    gross = min(D(2)/3, 1-(1-credit)**g)
    return gross-BASE-g*h*debit


def grid():
    for wheel_on, scaled in product((False, True), (False, True)):
        rate, cap, debit = inputs(wheel_on)
        pair = rate*cap if scaled else cap*cap
        print("wheel", wheel_on, "proportional", scaled, "rate, cap, debit",
              *(f"{x:.14g}" for x in (rate, cap, debit)))
        best = []
        for g in range(1, 513):
            def chance(h):
                return floor_at(g, h, rate, pair, debit)
            top = min(line.N, int(rate/pair)+1)
            if chance(top) < D(".5"):
                # Near a vertex the tiny debit can move the best integer.
                if chance(top-1) >= chance(top):
                    lo, hi = 0, top
                    while hi-lo > 1:
                        mid = (hi+lo)//2
                        if chance(mid+1) > chance(mid):
                            lo = mid
                        else:
                            hi = mid
                    top = hi
                if chance(top) < D(".5"):
                    continue
            lo, hi = 0, top
            while hi-lo > 1:
                mid = (hi+lo)//2
                if chance(mid) < D(".5"):
                    lo = mid
                else:
                    hi = mid
            assert chance(lo) < D(".5") <= chance(hi)
            room, tape, powers = costs(g, hi)
            best.append((room/(g*hi), g, hi, room, tape, chance(lo), chance(hi)))
        first = best[0]
        print("first", first[1:3], "net", *(f"{x:.13f}" for x in first[-2:]))
        price, g, h, room, tape, before, after = max(best)
        print("best", g, h, g*h, "price", f"{price:.10f}", "room", f"{room:.6f}",
              "tape", tape, "proof", f"{powers:.6f}", "net", f"{before:.13f}", f"{after:.13f}")
        if not (wheel_on and scaled):
            continue
        print("12 max", f"{floor_at(12,line.N,rate,pair,debit):.13f}")
        for cell in (first, best[16-first[1]], max(best)):
            allowance, count, width, fund, data, low, high = cell
            # W=128 T/V. Divide gW²/2 by V and apply the Markov multiplier.
            exponent = 13+2*line.R-3*V_BITS
            bound = D(count)*D(2)**(exponent+32)
            print("work", count, width, count*width, data, f"{allowance:.10f}",
                  f"{low:.13f}", f"{high:.13f}", f"{fund:.7f}",
                  "long/V", bound, "CRT/V log2 upper", exponent+32-LOW+count.bit_length())
            for ref in (D(".3387950633764"), D("3.828599722718")):
                saving = fund-ref*count*width
                print("same price", ref, f"{saving:.5f}", f"{100*saving/line.YEAR:.6f}",
                      f"{line.YEAR/(line.YEAR-saving):.8f}")
            print("panels saved", f"{100*(110-count)/110:.6f}", f"{110/count:.6f}")


if __name__ == "__main__":
    physical()
    paired()
    wheel()
    scores()
    small(False)
    small(True)
    grid()

