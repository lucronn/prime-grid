"""Finite guarded Fourier window with integer prefix streams and toy-address replay."""

from collections import Counter
from math import comb
from random import Random

from flint import acb, arb, ctx

from prime_norm_window_heat import Row, count_signed, packet, select, word
from prime_norm_window_moments_grid import theta
from prime_norm_window_turns import H, WIDTHS, positive, proof, trial


def nearest(num, den):
    return (2*num+den)//(2*den)


def chebyshev_inputs(d, eta, bits):
    """Twice the unnormalized coefficients, in units of 2^-bits.

    Move one index at a time by a two-moment transfer. The exact formula
    for the signed step also works on the half past the center.
    """
    unit = 1 << bits
    with ctx.workprec(bits+240):
        scaled = eta*d*d*2**(bits+190)
        assert scaled.rad() < arb(".25")
        h = int((scaled.mid()+arb(".5")).floor().unique_fmpz())
    den = d*d*2**(bits+190)
    mass, moment = unit, 0
    yield unit
    for y in range(2*d-1):
        x = 2*d-y
        a = x-y-1
        new_mass = mass+nearest(a*(h*x*mass+(den-h)*moment), den*x*(y+1))
        new_moment = moment+nearest(h*a*(x*mass-moment), den*x)
        mass, moment = new_mass, new_moment
        yield max(0, nearest(2*d*moment, (x-1)*(y+1)))
    yield unit


def window(d, b, eta, bits):
    """Convolve the Chebyshev weights with four normalized rectangles."""
    sources = [chebyshev_inputs(d, eta, bits) for _ in range(5)]
    accum = [[0]*4 for _ in sources]
    for index in range(2*d+4*(b-1)+1):
        for i, source in enumerate(sources):
            if index < i*b:
                continue
            state = accum[i]
            state[0] += next(source, 0)
            for j in (1, 2, 3):
                state[j] += state[j-1]
        yield sum((-1)**i*comb(4, i)*v[3] for i, v in enumerate(accum))


def direct_window(theta, d, b, alpha):
    cosine = alpha.cos()
    if theta.is_zero():
        return arb(1)
    ratio = (b*theta).sin()/(b*theta.sin())
    return (theta.cos()/cosine).chebyshev_t(2*d)/(1/cosine).chebyshev_t(2*d)*ratio**4


def coefficient_controls():
    checks = angles = 0
    for d, b in ((1, 1), (4, 3), (13, 2), (25, 6), (90, 7)):
        alpha = arb.pi()/31
        eta = alpha.sin()**2
        bits = 136
        for y, value in enumerate(chebyshev_inputs(d, eta, bits)):
            x = 2*d-y
            exact = arb(1)
            if min(x, y):
                exact = 2*d*sum(eta**k*comb(x-1, k-1)*comb(y-1, k-1)/k
                                for k in range(1, min(x, y)+1))
            assert abs(arb(value)/2**bits-exact) < arb(2)**-85
            checks += 1
        weights = list(window(d, b, eta, bits))
        degree = d+2*(b-1)
        assert len(weights) == 2*degree+1 and min(weights) >= 0
        for k in range(32):
            theta = k*arb.pi()/61
            series = sum(a*(2*(j-degree)*theta).cos() for j, a in enumerate(weights))
            target = direct_window(theta, d, b, alpha)
            assert abs(series/sum(weights)-target) < arb(2)**-81
            angles += 1
    print("transfer checks", checks, "trigonometric checks", angles)


def spectrum(period, gap, start, step, labels, beta):
    """Create an explicit periodic gap on a small, otherwise full histogram."""
    allowed = [True]*period
    for i in range(labels):
        m = start+i*step
        for h in range(1, gap):
            allowed[m+h] = allowed[m-h] = False
    full = [arb(0)]*period
    for n, value in enumerate(count_signed(3*period)):
        if value:
            full[n % period] += value*(-beta*n).exp()
    masked = [w if keep else arb(0) for w, keep in zip(full, allowed)]
    return acb.dft(masked), acb.dft(full)


def miniature():
    labels, start, step = 13, 541, 1512
    period = 2*labels*step
    gap = 384
    beta = 96*arb(2).log()/period
    pi = arb.pi()
    d = (16*period+gap-1)//gap
    b = (3*period+4*gap-1)//(4*gap)
    degree = d+2*(b-1)
    bits = 170+220+(2*d+1).bit_length()*2
    with ctx.workprec(bits+240):
        eta = (arb.pi()*gap/period).sin()**2
    masked, full = spectrum(period, gap, start, step, labels, beta)
    # Share one transform of the input across the thirteen possible sites.
    bins = [acb(0)]*(2*labels)
    raw = [acb(0)]*(2*labels)
    denominator = 0
    for k, weight in enumerate(window(d, b, eta, bits), -degree):
        assert weight >= 0
        j = k % len(bins)
        factor = weight*acb(beta*start, 2*pi*k*start/period).exp()
        bins[j] += factor*masked[k % period]
        raw[j] += factor*full[k % period]
        denominator += weight
    assert denominator > 0
    growth = [(beta*step+acb(0, 2*pi*j/len(bins))).exp() for j in range(len(bins))]
    counts = [positive(start+i*step, 4) for i in range(labels)]
    wrong = 0
    for i, target in enumerate(counts):
        read = sum(w*v**i for w, v in zip(bins, growth))/denominator
        other = sum(w*v**i for w, v in zip(raw, growth))/denominator
        assert abs(read-8*target) < arb(2)**-65
        wrong += int(abs(other-8*target) > arb(".25"))
    assert wrong > 0

    rng = Random(786)
    stats = Counter()
    for _ in range(80):
        rows = []
        for degree_bits in (3, 2, 1):
            width = 2**degree_bits-1
            stride = rng.choice((1, 2))
            offset = rng.randrange(labels-(width-1)*stride)
            rows.append(Row(offset, stride, degree_bits))
        value = sum(w*packet(rows, 6, lambda n: v**(-n)) for w, v in zip(bins, growth))
        value /= denominator
        packed = sum(w*counts[k] for k, w in word(rows, 6))
        assert value.imag.contains(0)
        answer = (value.real+arb(0, arb(2)**-8)).unique_fmpz()
        assert answer is not None and answer == 8*packed
        i, index = select(rows, int(answer)//8, 6)
        stats["row "+str(i+1)] += 1
        if index is None:
            stats["empty"] += 1
        else:
            n = start+index*step
            assert proof(n, 3) == trial(n)
            stats["pass" if trial(n) else "reject"] += 1
    print("toy period", period, "degree", degree, "centers", labels,
          "ungapped errors", wrong, "decoded", dict(stats))


def natural_gaps():
    """No masking. Select by the seven neighbors on each side only."""
    period = 32768
    gap = 8
    beta = 24*arb(2).log()/period
    hist = count_signed(period//2+gap)
    labels = [m for m in range(4093, period//2, 24)
              if all(hist[m-j] == hist[m+j] == 0 for j in range(1, gap))]
    d, b = 3*period//(2*gap), period//(2*gap)
    degree = d+2*(b-1)
    bits = 140+220+2*(2*d+1).bit_length()
    with ctx.workprec(bits+240):
        eta = (arb.pi()*gap/period).sin()**2
    # Coalesce conjugate contributions. The real parts of the full circular
    # sum need one evaluation of the infinite modular theta per nonnegative k.
    weights = list(window(d, b, eta, bits))
    sums = [arb(0) for _ in labels]
    for k in range(degree+1):
        weight = weights[degree+k]+(weights[degree-k] if k else 0)
        term = weight*theta(acb(beta, 2*arb.pi()*k/period))
        for index, m in enumerate(labels):
            phase = acb(arb(2*((k*m) % period))/period).exp_pi_i()
            sums[index] += (term*phase).real
    worst = 0.
    for m, total in zip(labels, sums):
        result = total*(beta*m).exp()/sum(weights)
        assert hist[m] == 8*positive(m, 4)
        assert abs(result-hist[m]) < arb(".25")
        worst = max(worst, float(abs(result-hist[m]).upper()))
    assert min(hist[m] for m in labels) == 0 and max(hist[m] for m in labels) > 8
    print("natural", len(labels), "nonzero", sum(hist[m]>0 for m in labels),
          "peak error", worst, "calls", degree+1, "full", period//2+1)


def physical():
    gap = 4_210_802
    ln2 = arb(2).log()
    assert 1+(2*arb(gap)).log() < 17
    # Sum 2^-3j (17+j) exactly for the first ranges, overbounding by infinity.
    local = arb("1.01")*4*(arb(4)/9)**4*(17*arb(8)/7+arb(8)/49)
    assert (local+arb(2)**-180)*gap < 2**24
    assert 1+(H+3)*ln2/2 < 2**27-1
    assert H//2+2-166_100_000 < -3500
    suppression = 2*(-32*arb.pi()).exp()
    assert suppression < arb(2)**-144
    leakage = sum(WIDTHS)*2**30*2*(suppression*2**24+2*arb(2)**-192)
    assert leakage*4 < arb(2)**-64
    assert (arb(gap)/35) > 120300
    assert 2*arb.pi()*18/gap < arb(2)**-15
    assert 28*arb.pi()*arb("1.00001") < 133*ln2
    # P≥4Y>2^(H-28); d≥16P/G, d+2(b-1)<17.5P/G+1.
    log_calls = H-28+4-arb(gap).log()/ln2
    assert log_calls > 332_192_793
    print("sidelobe log2", float(suppression.log()/ln2),
          "loss log2", float((4*leakage).log()/ln2),
          "theta call ratio limit", gap/35, "calls log2 lower", float(log_calls))


if __name__ == "__main__":
    with ctx.workprec(360):
        coefficient_controls()
        physical()
    with ctx.workprec(250):
        miniature()
        natural_gaps()
