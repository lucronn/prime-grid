"""Order-preserving masks, raw parity windows and their conditional cost."""

from collections import Counter
from decimal import Decimal as D
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import ceil, comb, gcd, isqrt

import prime_norm_window_wheel_parityblocks as shuffled
import prime_norm_window_wheel_twooffsets as draw


G = draw.G
C = draw.offset.caps
YEAR = C.YEAR
TRANSPORT = draw.repack.TRANSPORT
OLD = D("5.320855180035")
LOSS = draw.offset.BASE_DEBIT + D("1.60e-19")
# Inverting the stopping floor on 16 conditionally independent panels.
TARGET = 1-(D(".5")-LOSS)**(D(1)/G)
FIRST = C.PL-D(2)**-60
PAIR = C.PU**2*draw.offset.draw.PADDING


def sharp_survival():
    # Integrate the explicit RH prime-counting error for the full product at z.
    z = D(2)**36
    a = 1/(8*D("3.14159265358979"))
    b = 2*a+6/z.ln()
    error = (3*a*z.ln()+3*b+4*a)/z.sqrt()+1/z
    scale = D(2*C.R+1)/36
    lower = C.P0*scale*(-D(".5772156649015329")-error).exp()-D("1e-40")
    upper = C.P1*scale*(-D(".5772156649015328")+error).exp()+D("1e-40")
    return lower, upper


def physical():
    terms = 2**20
    mass = D(342000)*D(".37")
    assert -(draw.repack.survival(36)[0]).ln() < D(".37")
    assert 36*terms+2+2*mass/D(2).ln() < draw.T_BITS-1-1000000
    assert 2+terms*(2*D(1).exp()*mass/terms).ln()/D(2).ln() < -500000
    assert G*342000 < C.N
    assert draw.T_BITS-1 > 166096531
    print("theta", *[f"{x:.14f}" for x in sharp_survival()], "net debit", f"{LOSS:.15g}")


def pieces(start, size):
    while size:
        power = 4**((size.bit_length()-1)//2)
        yield start, power
        size -= power
        start += power


def plan(live, width, cap, last):
    # Clip only the last nominal interval. Keep struck slots inside each range.
    indices = [i for i, bit in enumerate(live) if bit]
    stop = indices[cap] if len(indices) > cap else len(live)
    spent = 0
    for first in range(0, stop, width):
        end = min(stop, first+width)
        while first < end:
            limit = (cap-spent+1)//2
            if last and spent+limit < len(indices):
                end_here = min(end, indices[spent+limit])
            else:
                end_here = end
            if end_here == first:
                assert spent == cap
                return
            for left, length in pieces(first, end_here-first):
                count = sum(live[left:left+length])
                if count:
                    yield left, length
                    spent += count
            first = end_here
    assert spent == min(cap, len(indices))


def traverse(live, queries, parity, sort=True):
    usage = Counter()
    def read(i, n):
        assert n == isqrt(n)**2 and n & (n-1) == 0
        usage["raw"] += n
        usage["live"] += sum(live[i:i+n])
        usage["shifts"] += isqrt(n)
        usage["calls"] += 1
        return parity(i, n)
    for first, size in queries:
        if not read(first, size):
            continue
        while size > 1:
            size //= 4
            children = [first+j*size for j in range(4)]
            if sort:
                children.sort(key=lambda j: sum(live[j:j+size]))
            first = children[-1]
            for j in children[:-1]:
                if read(j, size):
                    first = j
                    break
        return first, usage
    return None, usage


def bounds(h, d, panels=G):
    width = 4**d
    groups = (h+width-1)//width
    # One partial group per panel, at most 2d additional cuts on the last one.
    partials = panels+4*d
    full = panels*(groups-1)
    return dict(calls=full+3*d*(partials+1), raw=panels*h+width-1,
                shifts=full*2**d+3*(2**d-1)*(partials+1))


def check_paths():
    tests = Counter()
    for h in (4, 7, 9):
        d = 1 if h <= 7 else 2
        width = 4**d
        maximum = bounds(h, d, 1)
        for mask in product((0, 1), repeat=h):
            positions = [i for i, x in enumerate(mask) if x]
            for k in range(1, h+1):
                queries = list(plan(mask, width, k, True))
                covered = [j for i, n in queries for j in range(i, i+n) if mask[j]]
                assert covered == positions[:k]
                max_marks = len(covered) if h == 4 else min(2, len(covered))
                for count in range(1+max_marks):
                    for hits in combinations(covered, count):
                        def ask(i, n):
                            return sum(i <= x < i+n for x in hits) % 2
                        result, usage = traverse(mask, queries, ask)
                        assert usage["live"] <= k
                        assert all(usage[r] <= maximum[r] for r in maximum)
                        assert result is None or result in hits
                        expected = any(sum(i//width == j for i in hits) % 2
                                       for j in range((h+width-1)//width))
                        assert not expected or result in hits
                        tests["cases"] += 1
                        tests["refinement wins"] += bool(count and not expected and result is not None)
    # A heavy first child can cost twice if visited first and then re-read.
    mask = [1]*4+[0]*12
    ask = lambda i, n: int(i <= 2 < i+n)
    assert traverse(mask, [(0, 16)], ask, False)[1]["live"] > 7
    assert traverse(mask, [(0, 16)], ask)[1]["live"] <= 7
    assert traverse([1]*4, [(0, 4)], ask)[1]["live"] > 4
    assert traverse([1]*4, list(plan([1]*4, 4, 4, True)), ask)[1]["live"] <= 4
    mask = [int(i % 47 < 15) for i in range(1024)]
    for k in (79, 145, 267):
        queries = list(plan(mask, 1024, k, True))
        indices = [i for i, x in enumerate(mask) if x][:k]
        for target in indices:
            found, used = traverse(mask, queries, lambda i, n: int(i <= target < i+n))
            assert found == target and used["live"] <= k
            assert all(used[r] <= maximum for r, maximum in bounds(1024, 5, 1).items())
            tests["long cut"] += 1
    print("budget checks", dict(tests))


def anchor_checks():
    cases = 0
    for mod, h in ((35, 4), (77, 6)):
        for k in range(1, h+1):
            total = squared = credit = 0
            for a, t in product(range(mod), repeat=2):
                live = [i for i in range(h) if gcd(a+i*(1+2*t), mod) == 1]
                total += len(live)
                squared += len(live)**2
                credit += min(len(live), k)
            theta = F(sum(gcd(i, mod) == 1 for i in range(mod)), mod)
            mean = h*theta
            assert total == mean*mod**2 and squared == (mean**2+mean*(1-theta))*mod**2
            for anchor in range(mod):
                if gcd(anchor, mod) != 1:
                    continue
                selected = 0
                for i, t in product(range(h), range(mod)):
                    count = sum(gcd(anchor+(j-i)*(1+2*t), mod) == 1 for j in range(i))
                    selected += count < k
                assert F(selected, mod) == F(credit, mod**2)/theta
                cases += 1
    print("ordered anchor equalities", cases)


def cube(top, stride, n):
    translations = [0]
    scale = stride
    while n > 1:
        translations += [s+scale for s in translations]
        scale *= 4
        n //= 4
    support = set()
    for shift in translations:
        support.symmetric_difference_update(shift+x*x for x in range(1, isqrt(top-shift)+1))
    return sum(top-2*y in support for y in support) % 2


def direct_controls():
    for start in (0, 2056):
        tests = Counter()
        for a, step in product(range(start, start+70, 7), (1, 5, 11)):
            stride = step*72
            first = 17+72*a
            values = [first+stride*i for i in range(16)]
            live = [gcd(n, 5*7*11*13) == 1 for n in values]
            counts = [sum(isqrt(n-2*y*y)**2 == n-2*y*y for y in range(1, isqrt(n//2)+1))
                      for n in values]
            for x, n in zip(counts, values):
                prime = all(n%d for d in range(2, isqrt(n)+1))
                if x % 2 != prime:
                    assert any(n%(p*p) == 0 for p in range(2, isqrt(n)+1))
                    tests["repeats"] += 1
            squares = [i*i for i in range(1, isqrt(values[-1])+1)]
            table = set(squares)
            def ask(i, length):
                literal = sum(counts[i:i+length]) % 2
                series = sum(v-2*w in table for v in values[i:i+length] for w in squares) % 2
                assert cube(values[i+length-1], stride, length) == literal == series
                masked = sum(counts[j] for j in range(i, i+length) if live[j]) % 2
                tests["filled difference"] += literal != masked
                tests["calls"] += 1
                return literal
            for b in (1, 4, 16):
                for x in range(0, 16, b):
                    ask(x, b)
            traverse(live, list(plan(live, 16, 8, True)), ask)
        print("direct controls", start, dict(tests))
        assert tests["filled difference"]


def pair_cost(h, d):
    width = 4**d
    full, rest = divmod(h, width)
    return PAIR*(comb(h, 2)+full*comb(width, 2)+comb(rest, 2))


def net(h, d, k=None, interval=None):
    mass = D(h)
    if k is not None:
        def estimate(theta):
            mean = h*theta
            variance = mean*(1-theta)
            return (mean+k-((mean-k)**2+variance).sqrt())/(2*theta)
        mass = min(map(estimate, interval))
    score = FIRST*mass-pair_cost(h, d)
    return 1-(1-score)**G-LOSS


def minimum(h, d, interval):
    need = (TARGET+pair_cost(h, d))/FIRST
    if need >= h:
        return None
    k = ceil(max(t*need+h*(1-t)/(4*(h-need)) for t in interval))
    return k if k <= h else None


@lru_cache(None)
def budget(masked):
    n = C.N
    cash, _ = draw.offset.draw.calendar(G, 1, False)
    tape = (draw.offset.draw.V_BITS+draw.R_BITS+G*(4096*62+6*166)+7)//8
    cash -= D(tape)/10**9+D(tape+8*n+n//8+3*G)/TRANSPORT+n*D("1e-6")
    if masked:
        jobs = draw.offset.cost(G, 36, False, False)[4]
        per_batch = D("8.015529")+65536*(3*D(".000009622")+2*G*D(".000001"))+D(tape)/TRANSPORT
        cash -= jobs*per_batch+G
    print("budget masked", masked, "tape", tape, "cash", cash)
    return cash


def profile(h, d, k, quote, masked=True):
    work = bounds(h, d)
    calls, raw = work["calls"], work["raw"]
    visits = G*k if masked else raw
    room = budget(masked)-quote*calls-D(visits+raw)/10**6-D(raw+calls)/TRANSPORT
    return room/visits, h, d, k, room


def show(label, cell, interval=None):
    rate, h, d, k, room = cell
    masked = interval is not None
    if masked:
        lower, upper = (net(h, d, n, interval) for n in (k-1, k))
    else:
        lower, upper = net(h-1, d), net(h, d)
    assert lower < D(".5") <= upper
    work = bounds(h, d)
    visits = G*k if masked else work["raw"]
    saving = room-visits*OLD
    print(label, "H d K", h, d, k, "cost", work, "total", visits,
          "net", f"{lower:.15f}", f"{upper:.15f}")
    print("rate, raw, shift, saved, pct, ratio", f"{rate:.12f}", f"{room/work['raw']:.10f}",
          f"{room/work['shifts']:.9f}", f"{saving:.4f}", f"{100*saving/YEAR:.8f}",
          f"{YEAR/(YEAR-saving):.9f}")


def ordered(interval):
    grid = [(h, d, minimum(h, d, interval)) for h in range(315000, 342001, 250) for d in range(2, 9)]
    for price in map(D, (".01", 1, 10, 100)):
        best = max(profile(h, d, k, price) for h, d, k in grid if k)
        _, h, d, _, _ = best
        local = [(x, minimum(x, d, interval)) for x in range(h-250, h+251)]
        winner = max(profile(x, d, k, price) for x, k in local if k)
        show(f"grid {price}", winner, interval)


def same_shuffle(interval):
    # Recompute the old padded and full-record variants at matched precision.
    low, high = interval
    length = draw.RAW
    assert 36*2**21+2 < draw.T_BITS-1-1000000
    mass = D(".37")*length
    assert 2+2**21*(2*D(1).exp()*mass/2**21).ln()/D(2).ln() < -50000
    prime = length*FIRST
    mu = 1+(length-1)*(high+draw.repack.EPS)
    var = (length-1)*low*(1-low)+3*length**2*draw.repack.EPS
    lower = 2+(length-2)*(low-D(1)/(2**25-1)-draw.repack.EPS)
    # Use the 128-term, two-anchor estimate with a looser variance bound.
    var_pair = D(length-2)/4+4*length**2*draw.repack.EPS
    def floor(k, pad):
        mass = D(k)/high if not pad else D(k)/pad
        if pad:
            excess = mu-pad
            mass = k/(pad+(excess+(excess*excess+var).sqrt())/2)
            fraction = D(k*(k-1))/(pad*(pad-1))
        else:
            assert lower > k
            mass -= length*(1-low)/(4*(length*low-k))
            correction = D(k-1)**-3-D(k)**-3
            fraction = k*(k-1)*(1/(lower*(lower-1))+var_pair*correction)
            mass /= length
        collision = D(shuffled.repeats(k, 174))/(k*(k-1))
        score = prime*mass-PAIR*comb(length, 2)*fraction*(1+collision)
        return 1-(1-score)**G-LOSS
    def search(pad):
        lo, hi = 220000, 235000
        while hi-lo > 1:
            k = (lo+hi)//2
            if floor(k, pad) < D(".5"):
                lo = k
            else:
                hi = k
        assert floor(lo, pad) < D(".5") <= floor(hi, pad)
        return hi, pad, floor(lo, pad), floor(hi, pad)
    pads = [ceil(length*high+j*var.sqrt()) for j in range(-4, 5)]
    for k, pad, before, after in (min(map(search, pads)), search(0)):
        largest = shuffled.lengths(k, 174)[0]
        room = shuffled.budget()-174*G-D(G*k+largest)/10**6-D(G*(k+174))/TRANSPORT
        print("shuffle pad K net rate", pad, k, f"{before:.15f}", f"{after:.15f}",
              f"{room/(G*k):.12f}")


def unmasked():
    winners = []
    for d in range(2, 9):
        low, high = 315000, 342000
        while high-low > 1:
            middle = (low+high)//2
            if net(middle, d) >= D(".5"):
                high = middle
            else:
                low = middle
        assert net(low, d) < D(".5") <= net(high, d)
        winners.append(profile(high, d, high, D(1), False))
        print("unmasked d and minimum", d, high)
    show("raw-only winner", max(winners))


if __name__ == "__main__":
    physical()
    check_paths()
    anchor_checks()
    direct_controls()
    ordered(draw.repack.survival(36))
    ordered(sharp_survival())
    same_shuffle(draw.repack.survival(36))
    same_shuffle(sharp_survival())
    unmasked()
