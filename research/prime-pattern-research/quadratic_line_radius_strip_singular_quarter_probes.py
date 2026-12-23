"""Zero transcripts at affine addresses of the weighted Euler sections."""

from collections import Counter
from fractions import Fraction as F
from math import prod

from flint import fmpz

from quadratic_line_radius_strip_cofactor import combine
from quadratic_line_radius_strip_riesel import half_ladder, trace_ladder
from quadratic_line_radius_strip_singular_hecke import divisor_mark
from quadratic_line_radius_strip_singular_riesel_window import gap
from quadratic_line_radius_strip_ternary_line import log_interval

A, L, U = 110_730_945, 332_192_807, 332_192_831
J_BITS, B_BITS = 171_000_000, 170_524_288
N, Y = 7_460_379, 2**25
LOG_LO, LOG_HI = log_interval(3)
P_LIMIT = 2**31
CASES = (((1, 1, 0, 0), (0, 1, 1, 0)), ((1, 2, -1, 2), (2, 3, 1, 4)))


def production():
    # pi(2x) - pi(x) minus the interval Brun-Titchmarsh bound at 7 mod 24.
    x = P_LIMIT
    ln24_hi = 3*LOG_HI+log_interval(2)[1]
    eligible = 2*x/(32*LOG_HI)-F("1.25506")*x/(31*LOG_LO)-2*x/(8*(31*LOG_LO-ln24_hi))
    forbidden = F(A+2*U+4, 31)
    assert eligible > 38_000_000 and forbidden < 25_010_000
    assert eligible-forbidden > 65_538
    print("Prime pool lower, divisor ceiling", int(eligible), int(forbidden)+1)
    for budget, stride_bits, visible in ((65_536, B_BITS, 200_000), (6, 166_097_000, 0)):
        loss = 64*budget+visible
        j, b = J_BITS-loss, stride_bits-loss
        assert b+(N-1).bit_length()+300 < j
        assert (U+1)//2+30+120 < b
        assert j > (U+1)//2+30+120+60+64
        assert 159_305_108+loss+23 < L
        assert 159_305_108+J_BITS+4+300 < L
        eps = F(1, 2**120)
        lo = F(".999983458842")
        hi = F("1.000016474534")/(1-F(budget, x))
        assert F(1, F(".03239948080246"))/(1-F(budget, x)) < 31
        tail = F(4, 25*Y)+F(1, Y**2-1)
        debit = N*(F(62, j-120)/LOG_LO*tail+F(1, 2**60)+2*eps)+N*N*eps
        excess = lo**2/(2*N)-max(1-lo, hi-1)**2/2-debit
        print("Budget, J and B bits, mean ceiling, debit, excess",
              budget, j, b, float(hi), float(debit), float(excess))
        assert excess > F("4e-8")
    print("Random bytes, remaining after fixing one more prime",
          (J_BITS+B_BITS)//8, J_BITS-64*65_537-200_000)


def constants(h, probes):
    D = 8*4**h
    selected = []
    for d, g, c, _ in probes:
        K = g-4**d+D*(3*c+1-g)
        p = next(q for q in (11, 13, 17, 19, 23) if q not in selected and g*K % q)
        selected.append(p)
    spare = next(q for q in (11, 13, 17, 19) if q not in selected)
    return D, selected, spare


def progression(h, probes, low_u, low_b, scale):
    D, primes, spare = constants(h, probes)
    m = 15*D
    size = 4*prod(p*p for p in primes)
    length = size*spare**2*scale
    X = 2*length*m
    initial = X+D*(2*pow(D, -1, 15) % 15)-1
    base_step = 2*X+m
    assert initial+m*(length-1) < base_step
    assert initial+4*base_step+5*m*(length-1) < D**3//4
    start, step, mod = low_u, low_b, 4
    for (d, g, c, _), p in zip(probes, primes):
        K = g-4**d+D*(3*c+1-g)
        u = ((p-K)*pow(g, -1, p*p)-initial)*pow(m, -1, p*p)
        b = -base_step*pow(m, -1, p*p)
        start = combine(start, mod, u, p*p)
        step = combine(step, mod, b, p*p)
        mod *= p*p
    assert mod == size and start % 4 == low_u and step % 4 == low_b
    return initial+m*start, base_step+m*step, m*size, primes, spare


def query(h, first, step, spec, p, stats):
    d, g, c, t = spec
    D = 8*4**h
    last = first+4*step
    v = (last+1-D)//(3*D)
    K = g-4**d+D*(3*c+1-g)
    index = g*v+c+t*(step//(3*D))
    shift = 4**d*step//(3*D)
    support = []
    for r in range(index//shift+1):
        label = D//4**d*(3*(index-r*shift)+1)-1
        assert label % 24 == 7
        assert label*4**d == g*last+K+(t-r*4**d)*step
        if p:
            assert label*4**d % (p*p) == p
            assert not divisor_mark(label)
            stats["forced terms"] += 1
        elif divisor_mark(label):
            support.append(r)
    return support


def ramp(base, stride, q, residue):
    return base+stride*((residue-base)*pow(stride, -1, q*q) % (q*q))


def transcript(h, first, step, probes, primes, wanted, stats):
    for spec, p in zip(probes, primes):
        assert not query(h, first, step, spec, p, stats)
    assert query(h, first, step, (0, 1, 0, 0), None, stats) == wanted
    assert query(h, first, step, (1, 4, 1, 0), None, stats) == wanted
    stats["transcripts"] += 1


def recoverable(h, first, step, stride, probes, primes, q, stats):
    empty = ramp(first, stride, q, q)
    silent = ramp(step, stride, q, 0)
    transcript(h, empty, silent, probes, primes, [], stats)
    for t in range(q*q):
        start = first+t*stride
        labels = [start+i*step for i in range(5)]
        assert all(v % 24 == 7 and v % 5 == 1 for v in labels)
        winners = [i for i, val in enumerate(labels) if fmpz(val).is_prime()]
        if not 1 <= len(winners) <= 2:
            continue
        if any(divisor_mark(v) != (i in winners) for i, v in enumerate(labels)):
            continue
        transcript(h, start, step, probes, primes, sorted(4-i for i in winners), stats)
        for i in winners:
            label = labels[i]
            a = 3+2*h
            k = (label+1) >> a
            assert not half_ladder(a, k, label) and not trace_ladder(a, k, label)
            assert gap(a, k)
        stats["recovered primes"] += len(winners)
        stats["largest start count"] = max(stats["largest start count"], t+1)
        return
    raise AssertionError("missing real hit")


def same_stride(h, first, step, stride, probes, primes, q, stats):
    fixed = ramp(step, stride, q, q)
    transcript(h, ramp(first, stride, q, q), fixed, probes, primes, [], stats)
    for i in range(5):
        initial = ramp(first, stride, q, -i*fixed)
        for t in range(512):
            start = initial+t*stride*q*q
            prime = (start+i*fixed)//(q*q)
            if fmpz(prime).is_prime() and prime != q:
                assert prime*q*q == start+i*fixed
                transcript(h, start, fixed, probes, primes, [4-i], stats)
                stats["planted singletons"] += 1
                stats["largest cofactor count"] = max(stats["largest cofactor count"], t+1)
                break
        else:
            raise AssertionError("missing cofactor prime")


def controls(heights):
    stats = Counter()
    for h in heights:
        for probes in CASES:
            for u in range(4):
                for b in range(4):
                    data = progression(h, probes, u, b, 1)
                    recoverable(h, *data[:3], probes, *data[3:], stats)
                    dual = progression(h+3, probes, u, b, 512)
                    same_stride(h+3, *dual[:3], probes, *dual[3:], stats)
    print("Heights", heights, dict(stats))


if __name__ == "__main__":
    production()
    controls((8, 9))
    controls((10, 11))
