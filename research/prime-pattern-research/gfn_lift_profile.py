"""Positive strata and GRH envelopes for the dyadic and joint GFN lift products."""

from collections import Counter
from itertools import product

from flint import arb, ctx

from structure import primes_through


def controls():
    """Count exact strikes conditional on each low-power observation."""
    primes = units = buckets = failed_extensions = joint = 0
    for j in (3, 4, 5, 7):
        for q in primes_through(4096):
            k, rem = divmod(q-1, 2 << j)
            if rem:
                continue
            primes += 1
            units += q-1
            r = (k & -k).bit_length()
            e = 0
            while k % (3**(e+1)) == 0:
                e += 1
            hits = [b for b in range(1, q) if pow(b, 1 << j, q) == q-1]
            assert len(hits) == 1 << j
            earlier = set(range(1, q))
            for depth in range(1, r+1):
                for exponent in sorted({0, e}):
                    w = (1 << depth)*3**exponent
                    observed = [pow(b, (q-1)//w, q) for b in range(1, q)]
                    sizes = Counter(observed)
                    strikes = Counter(observed[b-1] for b in hits)
                    assert len(sizes) == w and set(sizes.values()) == {(q-1)//w}
                    expected = q-1 if depth == r else 1
                    assert strikes == {expected: 1 << j}
                    compatible = set()
                    for b, symbol in enumerate(observed, 1):
                        if symbol == expected:
                            compatible.add(b)
                        if depth == r:
                            split = pow(b, (q-1)//(w//2), q) == 1
                            assert (split and symbol != 1) == (symbol == expected)
                        assert 2*k*strikes[symbol] == w*sizes[symbol]*(symbol == expected)
                    buckets += len(sizes)
                    if exponent:
                        joint += len(sizes)
                    else:
                        assert compatible <= earlier
                        failed_extensions += len(earlier-compatible)
                        earlier = compatible
    assert joint and failed_extensions
    print("Progression pairs, units, buckets, joint buckets, lost compatibility",
          primes, units, buckets, joint, failed_extensions)


def kernel(d, h, sharp):
    """Normalized upper bound for the zero sum before endpoint scaling."""
    two = arb(2)
    log_t = (40/h).log()
    integral = (3*d*(2*two.sqrt()).atan()+(d+two.log()/2)*log_t+log_t**2/4)/arb(20).atan()
    direct = d*max(arb("4.5"), 2/h+h)
    if sharp:
        direct *= two/3
    return min(integral, direct)


def bounds(mixed, *, sharp=False):
    two = arb(2)
    a = 1 << 24
    log2 = two.log()
    start = 79*log2
    end = 160_000_000*log2
    mass = (arb(166_600_000)/79).log()
    remote = two**512
    pole = zeros = trivial = powers = arb(0)
    weight_sum = arb(0)
    h0 = two**(-12 if sharp else -13)
    xs = two**79*(-h0).exp()
    area = 2 if sharp else 1
    pole += h0/((start-h0)*area)+h0/(end*area)
    assert 23*log2/2+arb("1.2")+arb("1.5")/(a//2) < 10

    def endpoints(x, h, d, norm):
        nonlocal zeros, trivial
        c = kernel(d, h, sharp)
        for z in (x, remote):
            zeros += norm*c/(z.sqrt()*z.log())
            trivial += norm/(z*z.log()*(1-1/z))

    endpoints(xs, h0, arb(10), arb(a//2))
    for r, e in product(range(1, 29), range(19 if mixed else 1)):
        w = (1 << r)*3**e
        m = w//2
        weight = 1/arb(w)
        if mixed and not e:
            weight /= 2
        weight_sum += weight
        d = 27+arb(m).log() if mixed else arb(24+r)
        log_conductor = (66*log2+2*arb(m).log()+(arb(27).log() if mixed else 0))
        assert log_conductor/2+arb("1.2")+arb("1.5")/(a//2) < d
        if sharp:
            x = two**(79+max(0, 4*r-22))
            h = two**(2*r-11) if r <= 3 else arb(".5")
        else:
            x = two**79*(arb(max(32, w))/32)**4
            h = min(arb(1), arb(w*w)/8192)
        assert x < remote
        if sharp:
            pole += weight*((x.log()/start).log()+h/(2*x.log())+h/(2*(end-h)))
        else:
            pole += weight*((x.log()-start+h)/start+h/(end-h))
        norm = arb(a//2)*w
        if e:
            norm *= arb(4)/3
        endpoints(x, h, d, norm)
        powers += norm*(3/x.root(3)**2+2/(a*x.sqrt())+84/x)
    omitted = two**-28
    if mixed:
        omitted += (1-omitted)/(2*arb(3)**18)
    assert (1-weight_sum-omitted).abs_upper() < two**-130
    tail = omitted*mass
    correction = two**-53
    total = pole+tail+zeros+powers+trivial+correction
    cap = ".0305" if mixed else (".005371" if sharp else ".0071")
    print("Mixed, sharp, pole, tail, zeros, powers, trivial, total, multiplier",
          mixed, sharp, *(v.str(13) for v in (pole, tail, zeros, powers, trivial, total, total.exp())))
    assert total < arb(cap)
    if sharp:
        for floor in (0, 1, 4, 8):
            bound = total+two**(1-floor)*mass/3
            chance = 15*arb("1.781072417990198")*79/332192807*bound.exp()
            print("Adaptive minimum, log, gain and 15-test ceiling", floor,
                  *(v.str(13) for v in (bound, bound.exp(), chance)))
            assert chance < arb(".11")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the local order controls")
    ctx.prec = 192
    controls()
    bounds(False)
    bounds(True)
    bounds(False, sharp=True)
