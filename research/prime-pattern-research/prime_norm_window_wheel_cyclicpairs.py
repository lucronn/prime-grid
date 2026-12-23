"""Conditional pair estimates for cyclic blocks on a padded live list."""

from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import ceil, factorial, gcd, isqrt, prod

import prime_norm_window_wheel_parityblocks as blocks


draw = blocks.draw
caps = draw.offset.caps
G, L, Y, Z = draw.G, draw.RAW, 2**25, 2**36
REPLIES = 174
EPS = draw.repack.EPS
LAMBDA = 1 + D(2)**-59
DEBIT = D(".002002192036") + D("1.60e-19")


def survival():
    """Enclose the survival product on (2^25,2^36] under Dirichlet GRH."""
    with localcontext() as ctx:
        ctx.prec = 72
        log_z = D(Z).ln()
        a = 1 / (8 * D("3.14159265358979"))
        b = 2*a + 6/log_z
        error = (3*a*log_z + 3*b + 4*a)/isqrt(Z) + D(1)/Z
        scale = D(2*caps.R + 1) / 36
        lower = caps.P0*scale*(-D(".5772156649015329") - error).exp()
        upper = caps.P1*scale*(-D(".5772156649015328") + error).exp()
        return lower - D("1e-40"), upper + D("1e-40")


def anchor_checks():
    checks = wrong = 0
    for length, primes in ((5, (7, 11)), (6, (11, 13))):
        period = prod(primes)
        for i, j in combinations(range(length), 2):
            slopes = [1+2*t for t in range(period)
                      if gcd(1+30*(j-i)*(1+2*t), period) == 1]
            assert len(slopes) == prod(p-1 for p in primes)
            others = set(range(length)) - {i, j}
            for k in (1, 2):
                ideal = prod(F(p-1-k, p-1) for p in primes)
                single_anchor = prod(F(p-k, p) for p in primes)
                for subset in combinations(others, k):
                    count = sum(all(gcd(1+30*(t-i)*w, period) == 1 for t in subset)
                                for w in slopes)
                    assert F(count, len(slopes)) == ideal
                    wrong += F(count, len(slopes)) != single_anchor
                    checks += 1
    assert wrong == checks
    print("CRT moments, single-anchor errors", checks, wrong)


def arc_checks():
    checks = missing = slack = 0
    for length in range(2, 8):
        for mask in range(1 << length):
            live = [i for i in range(length) if mask >> i & 1]
            for padding in {1, length}:
                slots = live + [None]*max(0, padding-len(live))
                size = len(slots)
                for b in range(2, size+1):
                    count = Counter()
                    for start in range(size):
                        segment = (slots+slots)[start:start+b]
                        count.update(combinations((x for x in segment if x is not None), 2))
                    for i, j in combinations(live, 2):
                        missing += count[j, i] > 0
                        for left, right in ((i, j), (j, i)):
                            gap = (right-left) % length
                            interior = sum(0 < (k-left) % length < gap for k in live)
                            bound = max(0, b-1-interior)
                            assert count[left, right] <= bound
                            slack += count[left, right] < bound
                            checks += 1
    assert missing and slack
    print("directed arcs, dropped wraps, loose bounds", checks, missing, slack)


def recover(slots, raw, plan):
    """Return a raw rank, live charges, interval replies and raw width."""
    def width(row):
        return row[-1] - row[0] + 1

    def odd(row):
        return sum(raw[row[0]:row[-1]+1]) % 2

    used = calls = visits = 0
    for b in plan:
        real = [x for x in slots[used:used+b] if x is not None]
        used += b
        if not real:
            continue
        seam = next((k for k in range(1, len(real)) if real[k] < real[k-1]), None)
        runs = [real[:seam], real[seam:]] if seam else [real]
        calls += len(runs)
        visits += sum(map(width, runs))
        flags = list(map(odd, runs))
        if sum(flags) % 2 == 0:
            continue
        row = runs[flags.index(1)]
        while len(row) > 1:
            take = len(row)//2
            probe, other = row[:take], row[take:]
            if width(row[-take:]) < width(probe):
                probe, other = row[-take:], row[:-take]
            used += take
            calls += 1
            visits += width(probe)
            row = probe if odd(probe) else other
        return row[0], used, calls, visits
    return None, used, calls, visits


def descent_checks():
    checks = found = seam = 0
    for length in range(2, 7):
        for raw in product((0, 1, 2), repeat=length):
            live = [i for i, x in enumerate(raw) if x]
            bits = [int(x == 2) for x in raw]
            for padding in {1, length}:
                slots = live + [None]*max(0, padding-len(live))
                size = len(slots)
                for start in range(size):
                    row = slots[start:]+slots[:start]
                    plan = blocks.lengths(size, min(3, size))
                    index, used, calls, visits = recover(row, bits, plan)
                    shuffled = [bits[x] if x is not None else 0 for x in row]
                    reference = blocks.descend(shuffled, plan)[0]
                    assert (index is None) == (reference is None)
                    assert index is None or bits[index]
                    assert used <= size and calls <= len(plan)+1 and visits <= 2*length-1
                    checks += 1
                    found += index is not None
                    seam += calls > len(plan)
    assert found and seam
    print("descents, nominees, seam costs", checks, found, seam)


def norm_checks():
    for start in (60, 300):
        raw, live, false, witnesses = [], [], [], 0
        for i in range(64):
            n = 17+72*(start+i)
            prime = all(n % d for d in range(2, isqrt(n)+1))
            count = sum(isqrt(n-2*y*y)**2 == n-2*y*y for y in range(1, isqrt(n//2)+1))
            if gcd(n, 19*37) == 1:
                live.append(i)
            else:
                assert not prime
            raw.append(count % 2)
            if count % 2 != prime:
                assert not prime and any(n % (d*d) == 0 for d in range(2, isqrt(n)+1))
                false.append(i)
        for a, b in combinations(live, 2):
            parity = sum(raw[a:b+1]) % 2
            masked = sum(raw[i] for i in live if a <= i <= b) % 2
            if parity != masked:
                assert any(a < i < b and i not in live for i in false)
                witnesses += 1
        assert witnesses
        print("range, live, false marks, changed intervals", start, len(live), false, witnesses)


def positive_part(r, mean, variance):
    gap = r-mean
    return (gap+(gap*gap+variance).sqrt())/2


@lru_cache(None)
def arc_sum(b, d, c, length=L):
    """Upper bound the sum over every directed raw arc length."""
    if b <= 1:
        return D(0)
    r = D(b-1)
    assert 0 < c < 4*r*d
    h = r-c/(2*d)
    k = r*r-h*h
    end = D(length-2)

    def primitive(u):
        root = (u*u+k).sqrt()
        return (u*root+k*(u+root).ln())/2

    curved = (primitive(d*end-h)-primitive(-h))/d
    return r+(r*end-d*end**2/2+curved)/2+D("1e-30")


def moment_checks():
    moments = integrals = 0
    for i, j in combinations(range(8), 2):
        for p in (D(".25"), D(".5"), D(".75")):
            mean = i*p+j*(1-p)
            variance = (j-i)**2*p*(1-p)
            for r in range(8):
                actual = p*max(r-i, 0)+(1-p)*max(r-j, 0)
                assert actual <= positive_part(r, mean, variance)
                moments += 1
    for d in (D(".53"), D(".69"), D(".91")):
        c = d*(1-d)
        for length in (5, 13, 37, 67):
            for b in range(2, length+1):
                explicit = sum(positive_part(b-1, d*n, c*n) for n in range(length-1))
                assert explicit <= arc_sum(b, d, c, length) <= explicit+b-1
                integrals += 1
    print("positive-part inequalities, integral checks", moments, integrals)


def shuffle_reciprocal(u, var, pad):
    return 1/(u*(u-1)) + var*(D(pad-1)**-3-D(pad)**-3)


def reciprocal_checks():
    checked = broken = 0
    for a, b in combinations(range(2, 10), 2):
        u, var = D(a+b)/2, D((a-b)**2)/4
        for pad in range(2, int(u)+1):
            left, right = D(max(a, pad)), D(max(b, pad))
            shuffled = (1/(left*(left-1))+1/(right*(right-1)))/2
            assert shuffled <= shuffle_reciprocal(u, var, pad)
            for x, y in product((0, a-2), (0, b-2)):
                for r in range(1, 5):
                    first, second = max(0, r-x), max(0, r-y)
                    observed = (first/left+second/right)/2
                    naive = (first+second)/(2*u)+r*var/(pad*u*u)
                    broken += observed > naive+D("1e-50")
                    assert observed <= naive+var.sqrt()*abs(x-y)/(2*u*u)+D("1e-50")
                    checked += 1
    assert broken
    print("reciprocal checks, covariance omissions", checked, broken)


def endpoint_checks():
    def atan_bound(q, terms):
        return sum(F((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(terms))

    assert 16*atan_bound(5, 12)-4*atan_bound(239, 3) > F("3.14159265358979")
    n = D(128)
    gamma = sum(D(1)/i for i in range(1, 129))-n.ln()-1/(2*n)
    gamma += 1/(12*n**2)-1/(120*n**4)+1/(252*n**6)
    assert D(".5772156649015328") < gamma-1/(240*n**8) < gamma < D(".5772156649015329")
    lower, upper = survival()
    old_lo, old_hi = draw.repack.survival(36)
    assert old_lo < lower < upper < old_hi
    assert 110730965 + 5 + 48402918 + 20 + 128*36 < 160000000
    assert 8 + 128*37 + caps.R + 33 + 23 + 121 < draw.T_BITS-1
    assert 2*(1+D(1)/Y)*(-old_lo.ln()) < 1
    assert D(1)/factorial(128) < EPS/2
    _, _, loss, error = draw.constants()
    assert loss < D(".002002192036")
    assert G*(D(2)**-80+D(2)**-88)+120*(error/4)**2 < D("1.60e-19")
    print("survival", lower, upper)


def calendar():
    _, _, _, tape, jobs = draw.offset.cost(G, 36, False, False)
    tape += G*498//8
    saved = 16*(G*L-G)
    credit = D(saved)/10**9+D(saved*(jobs+1))/draw.repack.TRANSPORT
    print("tape shuffled, cyclic, credit s", tape, tape-saved, f"{credit:.9f}")
    return blocks.budget(), credit


def grid(bounds, cash, credit, old, refine=False):
    low, high = bounds
    mean = 1+(L-1)*(high+EPS)
    variance = (L-1)*low*(1-low)+3*L**2*EPS
    d = low*(1-D(1)/(Y-1))-EPS
    c = d*(1-d)+3*L*EPS
    u = 2+(L-2)*d
    var = (L-2)*c
    covariance = 2*(c*var*(L-1)**3).sqrt()/(3*u*u)
    pads = {ceil(L*high+j*variance.sqrt()) for j in range(-4, 5)}
    pads.add(draw.PAD)
    if refine:
        pads.add(235000)
    print("original endpoints" if old else "GRH endpoints", "Taylor" if refine else "pad")
    for cyclic in (False, True):
        results = []
        for pad in sorted(pads):
            denominator = pad+positive_part(mean, D(pad), variance)
            first = L*(caps.PL-D(2)**-60)/denominator
            multiplier = L*LAMBDA*caps.PU**2/pad
            assert first > 4*L*multiplier
            assert first > 4*235000*multiplier*(L-1)/(2*(pad-1))
            refined = refine and pad <= u
            factor = D(1)/(pad-1)
            if refined:
                factor = min(factor, pad*shuffle_reciprocal(u, var, pad))

            def arcs(b):
                raw = arc_sum(b, d, c)
                if not refined or b <= 1:
                    return raw
                corrected = pad*(raw/u+covariance)+(L-1)*(b-1)*var/(u*u)
                return min(raw, corrected)

            def net(n):
                if cyclic:
                    total = arcs(n)
                    total += sum(count*arcs(b) for b, count in blocks.partition(n, REPLIES))
                else:
                    total = factor*(n*(n-1)+blocks.repeats(n, REPLIES))*(L-1)/2
                score = first*n-multiplier*total
                return 1-(1-score)**G-DEBIT

            lo, hi = 220000, 235000
            assert net(lo) < D(".5") <= net(hi)
            while hi-lo > 1:
                mid = (lo+hi)//2
                if net(mid) < D(".5"):
                    lo = mid
                else:
                    hi = mid
            assert net(lo) < D(".5") <= net(hi)
            largest = max(blocks.lengths(hi, REPLIES))
            calls = G*(REPLIES+cyclic)
            free = cash+credit*cyclic-calls-D(G*hi+largest)/10**6
            free -= D(G*hi+calls)/draw.repack.TRANSPORT
            rate = free/(G*hi)
            values = (rate, pad, hi, net(lo), net(hi), free, largest)
            if pad == draw.PAD:
                report("fixed", cyclic, values)
                if old and not cyclic:
                    assert hi == 226514
            if pad in (363099, 235000):
                report("matched", cyclic, values)
            results.append(values)
        report("best", cyclic, max(results))


def report(tag, cyclic, row):
    rate, pad, n, previous, net, free, largest = row
    print(tag, "cycle" if cyclic else "shuffle", pad, n, largest,
          f"{previous:.15f}", f"{net:.15f}", f"{rate:.12f}", f"{free:.6f}",
          "margin", f"{free-G*n*D('5.320855180'):.6f}")
    if cyclic:
        print("raw service s/visit", f"{free/((G+1)*L-1):.12f}")


if __name__ == "__main__":
    anchor_checks()
    arc_checks()
    descent_checks()
    norm_checks()
    moment_checks()
    reciprocal_checks()
    endpoint_checks()
    budget, saving = calendar()
    grid(draw.repack.survival(36), budget, saving, True)
    grid(survival(), budget, saving, False)
    grid(draw.repack.survival(36), budget, saving, True, True)
    grid(survival(), budget, saving, False, True)
