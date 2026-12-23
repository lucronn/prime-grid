"""Shared short offsets and two wrapped address replies."""

from collections import Counter
from cmath import exp
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from functools import reduce
from itertools import product
from math import isqrt, pi, prod
from operator import xor

from prime_norm_window_wheel_additive import code, multiply, orbit_checks
from prime_norm_window_wheel_wrap import COST, P1_HI, P1_LO, YEAR


getcontext().prec = 60
M = 173058889
WIDTH = 2**22
LO = P1_LO*(1-D("1e-6"))
HI = P1_HI*(1+D("1e-6"))


def balanced(n, g):
    return [(n+j)//g for j in range(g)]


def floor(a, b, biased=True):
    n = sum(a)+sum(b)
    pair = HI*(HI+D(2)**-65*biased)
    even = (1+prod(1-2*t*HI for t in a))/2

    def single(arm):
        return sum((t*LO-t*(t-1)*pair)*prod(1-u*HI for j, u in enumerate(arm) if i != j)
                   for i, t in enumerate(arm))

    loss = D(".002002")+n*P1_HI/2**23+D(2)**-59+D(2)**-259
    if biased:
        loss += n*HI.sqrt()/2**35+D(2)**-108
    return single(a)+even*single(b)-loss


def fewer_panels():
    """Upper envelope of the chosen certificate, with every layout allowed."""
    maximum = WIDTH*HI
    peak = D(0)
    for ga in range(1, 7):
        gb = 7-ga
        y = min(maximum, D(gb)/(gb+1))
        second = y*(1-y/gb)**gb
        for j in range(512):
            low, high = maximum*j/512, maximum*(j+1)/512
            x = min(high, max(low, D(ga)/(ga+1)))
            upper = x*(1-x/ga)**ga + (1+(1-2*low/ga)**ga)*second/2
            peak = max(peak, upper+2*WIDTH*HI**2-D(".002002"))
    assert peak < D(".5")
    print("at most seven certificate upper", peak)


def calendar():
    assert all(M % i for i in range(2, isqrt(M)+1))
    assert 2*M+1 > WIDTH
    assert M-1+48402916 >= 221461804
    assert M+48402918 <= 221461838
    assert 24*2**24*(-D(2)*150000**2/221461838).exp() < D(2)**-259
    assert (M+48402918)//2+150000+6 <= 110880932
    unit = 2**100
    primes = 2*unit/D(2*unit).ln()-D("1.25506")*unit/D(unit).ln()-2**21
    assert primes > D(unit)/100 > 2**93
    assert (M+101) < 100*2**21
    assert 3+D(2*unit).ln() < 128
    assert D(".98")**4096 < D(2)**-119
    assert 4096*D(4)**-64+(16384+17)*D(2)**-128+D(2)**-119+D(2)**-8064 < D(2)**-108
    fewer_panels()
    for ga, gb in ((3, 5), (4, 4), (5, 3), (6, 2), (8, 4), (8, 8)):
        a, b = balanced(WIDTH-1, ga), balanced(WIDTH-1, gb)
        print("panels, uniform, short", ga, gb, round(floor(a,b,False), 14), round(floor(a,b), 14))
        if (ga, gb) in ((5, 3), (8, 8)):
            count = ga+gb
            tape = M+48402918+86+4096*99+229*(16384+count+1)
            free = YEAR-COST-D(".0010003")*(2*WIDTH-2)
            print("input bits, bytes, allowances once, per panel, per bit",
                  tape, (tape+7)//8, free-9400, free-count*9400, (free-9400)/23)
    for bits in range(3, 9):
        a, b = ([k << (22-bits) for k in balanced(1 << bits, g)] for g in (5, 3))
        a[-1] -= 1
        b[-1] -= 1
        net = floor(a, b)
        print("layout bits, net", bits, round(net, 14))
        assert (bits >= 4) == (net > D(".5"))


def coupled(flags, sizes, starts, period):
    """Remove excess nonempty mass and compare both one-panel bounds."""
    laws = []
    for n in sizes:
        hits = [sum((v+i*w) % period in flags for i in range(n)) for v, w in starts]
        freq = Counter(hits)
        den = len(hits)
        p = F(n*len(flags), period)
        mean = F(sum(hits), den)
        pairs = F(sum(k*(k-1) for k in hits), den)
        mass = 1-F(freq[0], den)
        cut = max(0, mass-p)
        single = max(0, F(freq[1], den)-cut)
        assert cut <= max(0, mean-p)
        assert single >= p-pairs-max(0, p-mean)
        if p <= F(1, 2):
            counts = Counter(x+y for x, y in product(hits, repeat=2))
            success = F(counts[1], den**2)
            even = F(sum(count for k, count in counts.items() if k % 2 == 0), den**2)
            first = 2*(p-pairs)*(1-p)
            lower = first*(1+(1+(1-2*p)**2)/2)-4*abs(mean-p)
            assert success*(1+even) >= lower
        laws.append((mean, pairs))
    return laws


def small_laws(stats):
    period, primes = 7, (3, 5)
    for mask in range(1 << period):
        flags = {i for i in range(period) if mask >> i & 1}
        p = len(flags)/period
        unconditional = Counter()
        for v, w in product(range(period), repeat=2):
            unconditional[v, (v+w) % period] += 1
        assert len(unconditional) == period**2 and max(unconditional.values()) == 1
        stats["uniform pairs"] += len(unconditional)
        if len(flags) == 1:
            assert sum(v in flags and v in flags for v in range(period))/period > p*p
            stats["fixed slope failures"] += 1
        eps = max(sum(abs(sum(exp(2j*pi*k*b*pow(q, -1, period)/period)
                              for b in range(q))/q)**2 for q in primes)/len(primes)
                  for k in range(1, period))
        variance = collision = 0
        for q in primes:
            h = pow(q, -1, period)
            for v, d in product(range(period), range(q)):
                starts = [((v+h*b) % period, h*d % period) for b in range(q)]
                mean, pairs = coupled(flags, (2,), starts, period)[0]
                weight = 1/(len(primes)*q*period)
                variance += weight*(float(mean)-2*p)**2
                collision += weight*float(pairs)/2
                stats["clamp laws"] += 1
        assert variance <= 4*p*(1-p)*eps+1e-12
        assert collision <= p*p+p*(1-p)*eps**.5+1e-12
        stats["Fourier controls"] += 1


def product_terms(b, d, size, factor, bits):
    """Coefficient map of the finite geometric product, including repeated shifts."""
    out = Counter()
    cursor = 0
    for power in range(size.bit_length()):
        if not size >> power & 1:
            continue
        terms = {b+d*cursor: code(factor*cursor, bits)}
        for j in range(power):
            expanded = Counter(terms)
            weight = code(factor*(1 << j), bits)
            for k, coeff in terms.items():
                expanded[k+d*(1 << j)] ^= multiply(weight, coeff, bits)
            terms = expanded
        for pos, coeff in terms.items():
            out[pos] ^= coeff
        cursor += 1 << power
    return out


def masks(stats):
    period, q, bits = 31, 5, 3
    h = pow(q, -1, period)
    base, scale = 11, 2
    radius = isqrt(base+scale*period)+2
    levels = Counter()
    for x, z in product(range(-radius, radius+1), repeat=2):
        levels[2*x*x+x+9*z*z-2*z] += 1
    tape = [levels[base+scale*i] for i in range(period)]
    terms = {(b,d,l,f): product_terms(b,d,l,f,bits)
             for b,d,l,f in product(range(q), range(q), (3,4), range(2))}
    for left, right in product(range(period), repeat=2):
        for b, d in product(range(q), range(1, q)):
            rank, rem = divmod((left-right) % period-b, d)
            direct = code(rank, bits) if not rem and 0 <= rank < 4 else 0
            received = 0
            for lifted in (left, left+period):
                if lifted-b-3*d <= right <= lifted-b and right % d == (lifted-b) % d:
                    received ^= multiply(code((lifted-b)//d, bits), code(-(right//d), bits), bits)
            assert direct == received
            stats["range checks"] += 1
            stats["missing carry"] += left < right and direct != 0
    for v, d in product(range(period), range(q)):
        transformed = [tape[(v+h*k) % period] % 2 for k in range(period)]
        for b0, b1 in product(range(q), repeat=2):
            tags = []
            for off, b, n in ((0, b0, 4), (4, b1, 3)):
                for i in range(n):
                    loc = (v+h*(b+i*d)) % period
                    if tape[loc] % 2:
                        tags.append(code(off+i, bits))
                    stats["cancelled"] += tape[loc]//2
                    stats["lost wrap"] += v+h*(b+i*d) >= period
            expected = len(tags) % 2, reduce(xor, tags, 0)
            received = []
            for f in (0, 1):
                value = 0
                for off, b, n in ((0, b0, 4), (4, b1, 3)):
                    for k, coeff in terms[b,d,n,f].items():
                        if transformed[k]:
                            value ^= multiply(code(f*off, bits), coeff, bits)
                received.append(value)
            assert tuple(received) == expected
            stats["mask arms"] += 1
            stats["singletons"] += len(tags) == 1
            stats["zero slope"] += d == 0
    for a, b in product(range(1<<7), repeat=2):
        chosen = a if a.bit_count() % 2 else b
        word = reduce(xor, (code(i, bits) for i in range(7) if chosen >> i & 1), 0)
        if chosen.bit_count() == 1:
            assert word == code(chosen.bit_length()-1, bits)
        stats["decisions"] += 1
        stats["zero tag"] += not word


if __name__ == "__main__":
    stats = Counter()
    small_laws(stats)
    masks(stats)
    print(dict(stats))
    assert all(stats[key] for key in ("cancelled", "lost wrap", "singletons",
                                     "zero tag", "missing carry"))
    orbit_checks()
    calendar()
