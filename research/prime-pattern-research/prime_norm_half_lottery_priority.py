"""Ordered selection on the deeper path via a polynomial of the prefix mass."""

from collections import Counter
from fractions import Fraction as Fr
from itertools import product
from math import ceil, comb, exp, floor, gcd, lcm, log, log2, pi, prod, sqrt

import numpy as np
from flint import arb, ctx, fmpz_poly

from prime_norm_half_lottery_votes import unit_ratio
from prime_norm_half_lottery_weights import gates


def evaluate(poly, x):
    y = 0
    for c in reversed(poly):
        y = x*y+c
    return y


def kernel(n, epsilon):
    # R_j(x) = Legendre_j(1-2x). Its squared integral is 1/(2j+1).
    coeff = [Fr(0)]*(n+1)
    for j in range(n+1):
        row = [(-1)**k*comb(j, k)*comb(j+k, k) for k in range(j+1)]
        endpoint = evaluate(row, epsilon)
        assert endpoint > 0
        # Consecutive absolute derivative terms decrease on the entire interval.
        for k in range(1, j):
            assert (k+1)*abs(row[k+1])*epsilon < k*abs(row[k])
        for k in range(j+1):
            coeff[k] += (2*j+1)*endpoint*row[k]
    norm = evaluate(coeff, epsilon)
    poly = [Fr(0)]*(2*n+1)
    for i, a in enumerate(coeff):
        for j, b in enumerate(coeff):
            poly[i+j] += a*b/norm**2
    integral = sum(c/(k+1) for k, c in enumerate(poly))
    assert integral == 1/norm and evaluate(poly, epsilon) == 1
    return poly, integral


def variation(poly, partitions=128):
    # Integral of the negative part of P' on each interval, bounded from above.
    total = 0
    for j in range(partitions):
        for k in range(1, len(poly)):
            c = sum(poly[i]*comb(i, k)*j**(i-k)/partitions**i
                    for i in range(k, len(poly)))
            total += max(0, -c)
    return total


def polynomials():
    result = {}
    for epsilon in (Fr(6, 1000), Fr(56, 10000)):
        for n in range(2, 7):
            poly, integral = kernel(n, epsilon)
            down = variation(poly)
            size = sum(map(abs, poly))
            assert size < 2**32
            result[epsilon, n] = integral, down
            print("kernel", float(epsilon), n, float(integral), float(down), float(size))
    return result


def prefix_panels():
    eps = Fr(56, 10000)
    poly, integral = kernel(4, eps)
    down = variation(poly)
    stats = Counter()
    for s in (2, 4, 8, 32, 128):
        # Test the exact telescoping variant with a larger leakage endpoint.
        if s >= 32:
            widened, wide_mass = kernel(4, eps+Fr(1, s))
            anti = [Fr(0)]+[c/(k+1) for k, c in enumerate(widened)]
            previous = Fr(0)
            total = 0
            for i in range(s):
                x = Fr(i, s)
                assert evaluate(anti, x) == previous
                current = evaluate(anti, Fr(i+1, s))
                assert current >= previous
                if x <= eps:
                    assert s*(current-previous) >= 1
                total += current-previous
                previous = current
                stats["increments"] += 1
            assert total == wide_mass
            print("widened", s, float(wide_mass), "Riemann", float(integral+down/s))
        for step in (Fr(1), Fr(1, 2), eps, Fr(0)):
            quadrature = sum(step*evaluate(poly, step*i/s) for i in range(s))
            assert quadrature <= s*integral+down
            stats["rational rows"] += 1
    coefficients = list(map(float, poly))
    for s in (3, 5, 17, 128):
        for z in range(20):
            margins = ([-1]*s, [z-10]*s, [1 if i == z % s else -4 for i in range(s)],
                       [(i+z) % 3-1 for i in range(s)], [1 if i < z else -1 for i in range(s)],
                       [-1 if i < z else 1 for i in range(s)])
            for panel in margins:
                prefix = weighted = 0.
                for i, value in enumerate(panel):
                    _, g, h = gates(Fr(2*value+1, 8))
                    charge = h*evaluate(coefficients, prefix/s)
                    winner = value >= 0 and max(panel[:i], default=-1) < 0
                    assert charge+g-h >= int(winner)-1e-10
                    weighted += charge
                    prefix += h
                assert weighted <= s*float(integral)+float(down)+1e-10
                stats["prefix panels"] += 1
    # Common, disjoint and partly overlapping exceptional events of the same mass.
    for offset in (0, 1, 4):
        joint = sum(j < 4 and (j+offset) % 32 < 4 for j in range(32))
        stats[f"shared count at shift {offset}"] = joint
        if offset == 0:
            assert Fr(joint, 32) > Fr(4, 32)**2
    # A dense chain of near ties can have almost no shifted losses on either side.
    near = Fr(1, 10000)
    losses = (gates(near)[2]+gates(-near)[2])/2
    assert losses < float(eps) and evaluate(coefficients, losses) >= 1
    print("prefix and dependence", dict(stats), "mean shifted losses", losses)


def compare_norms():
    stats = Counter()
    for p, q in ((3, 5), (4, 7), (5, 11)):
        for e, f in ((7, 11), (13, 17), (3, 13)):
            if gcd(p*q, e*f) != 1:
                continue
            period = p*q*e*f
            tvalues = [(1+1j*(j % p)-2*((j+1) % q)) for j in range(p*q)]
            svalues = [2-3*(j % e == 0)+(j % f == 0) for j in range(e*f)]
            t2 = sum(int((v*v.conjugate()).real) for v in tvalues)
            s2 = sum(v*v for v in svalues)
            vals = [svalues[j % (e*f)]*tvalues[j % (p*q)] for j in range(period)]
            squares = [int((v*v.conjugate()).real) for v in vals]
            assert sum(squares) == t2*s2
            assert sum(svalues[j % (e*f)]*vals[j] for j in range(period)) == s2*sum(tvalues)
            stats["complete CRT"] += 1
            spacing = max(e, f)**2*p*q
            for length in (period-1, 113, 53*period+73, 1234*period+23):
                cycles, rest = divmod(length, period)
                partial = cycles*sum(squares)+sum(squares[:rest])
                err = abs(Fr(partial*period, length*t2*s2)-1)
                assert float(err) <= spacing*(1+log(spacing))/length
                stats["partial CRT"] += 1
    # Both kernels use the same prime. The unweighted reference no longer factors.
    v = [int(j % 5 == 0) for j in range(5)]
    assert sum(x**4 for x in v)*len(v) != sum(x**2 for x in v)**2
    print("norm transfers", dict(stats))


def dense_census():
    x = 2**24
    odd = np.ones(x//2, dtype=np.bool_)
    odd[0] = False
    for p in range(3, 4097, 2):
        if odd[p//2]:
            odd[p*p//2::p] = False
    bits = 1
    square_sum = 0
    count = 1
    for k in range(2, 25):
        begin = 2**(k-2)
        indices = np.flatnonzero(odd[begin:2*begin])
        count += len(indices)
        bits += k*len(indices)
        if k >= 23:
            primes = (indices+begin)*2+1
            primes = primes[primes > 2**22+1]
            square_sum += int(((primes*primes) >> 16).sum())
    assert count == 1077871 and bits == 24678266 and square_sum == 1448478819328368
    small = 1+int(odd[:2048].sum())
    assert small == 564
    initial = bits+24*small+24*(2**18-Fr(square_sum, 2**32))
    print("census", count, bits, square_sum, "lcm bits", float(initial))
    return ceil(initial)


def period_controls():
    stats = Counter()
    for exponents in product(range(5), repeat=5):
        terms = [p**k for p, k in zip((2, 3, 5, 7, 11), exponents) if k]
        q = prod(terms)
        if terms:
            terms.remove(max(terms))
        assert sum(t*t for t in terms) <= q
        stats["power lists"] += 1
    periods = (4, 8, 9, 12, 45, 75, 75, 105, 350)
    disclosed = lcm(2, 3, 5, 7)
    blocks = [q//gcd(q, disclosed) for q in periods]
    assert all(v == 1 or len([p for p in (2, 3, 5, 7) if v % p == 0]) == 1 for v in blocks)
    for a in range(lcm(*periods)):
        for q, block in zip(periods, blocks):
            reduced = a % disclosed+disclosed*((a//disclosed) % block)
            assert reduced % q == a % q
            stats["period lookups"] += 1
    print("overlap reduction", dict(stats))


def leakage():
    # The upper endpoint is used only on the increasing part of sin².
    upper = 0.
    for j in range(1000, 1500):
        lo = arb(j)/1000
        bound = (lo+arb(1)/1000).sin_pi()**2/(6*arb.pi()**2*lo**3)
        assert bound < arb(".0056")
        upper = max(upper, float(bound))
    assert 1/(6*arb.pi()**2*arb("1.5")**3) < arb(".0056")
    # The phase metric of a single lattice jump need not grow linearly.
    assert 1/sqrt(2) > .5
    print("leakage", upper)


SLOTS = 1024*32767
DENSITY = Fr(11, 100)


def interval(x):
    return arb(x.numerator)/x.denominator


def proposal(model, n, m, budget, integral, down, excess):
    _, initial, unit, dense = model
    gates_used = 2*n+1
    mu = ceil(m*log(float(unit)))
    clean = ceil(mu/(1-2*m/2**22))
    target = gates_used*116+180
    t = 20*ceil(exp(1)*mu/20)
    while t*log(t/(exp(1)*mu)) < clean+(target+4)*log(2):
        t += 20
    saving = (target+48)*log(2)+mu+clean
    variance = budget**2+4*mu
    degree = ceil((sqrt(saving)+sqrt(saving+variance))**2)
    order = 2*degree+m+t
    bits = order*(66-log2(order)) if dense else 64*order
    level = floor((166096762-initial-bits-100000)/2)
    if level <= 0:
        return None
    charge = float(integral)+float(excess)*sqrt(2*pi)*gates_used/budget
    position = SLOTS*charge+float(unit*down)*(SLOTS/m+1/float(DENSITY))
    mean = 3*position/(log(2)*level)
    return mean, n, m, budget, level, degree, mu, clean, t


def certify(model, selected, integral, down, excess, charge_override=None):
    _, initial, unit, dense = model
    _, n, m, budget, level, degree, mu, clean, t = selected
    gates_used = 2*n+1
    assert budget >= 25*gates_used
    log_two = arb(2).log()
    target = gates_used*116+180
    assert m*interval(unit).log() < mu
    assert mu/(1-2*arb(m)/2**22) < clean
    remainder = t*((arb(t)/mu).log()-1)
    assert remainder-clean > (target+4)*log_two
    variance = budget**2+4*mu
    assert degree > variance
    saving = arb((degree-variance)**2)/(4*degree)
    assert saving-mu-clean > (target+48)*log_two
    order = 2*degree+m+t
    bits = order*(66-arb(order).log()/log_two) if dense else arb(64*order)
    slack = 166096762-initial-bits-2*level
    assert slack >= 100000
    assert 1+166096762*log_two < 2**28
    assert level > 1000000
    price = 3/(level*log_two)
    extra = interval(excess)*(2*arb.pi()).sqrt()*gates_used/budget
    if charge_override is not None:
        extra = charge_override
    charge = interval(integral)+extra+arb(2)**-60
    delta = interval(DENSITY)
    edge = interval(unit*down)
    worst = price/delta*(3800000*interval(unit)*charge+edge*(arb(3800000)/m+1))
    assert worst < 1
    mean = price*(SLOTS*charge+edge*(arb(SLOTS)/m+1/delta))
    assert 0 < mean < 1
    paired = 1-(1-mean)**2+arb(2)**-100
    return paired, charge, mean, worst, slack


def optimize(model, bounds, epsilon, excess=Fr(3, 2)):
    winners = []
    for m in (128, 512, 1024, 2048):
        offers = []
        for n in range(2, 7):
            integral, down = bounds[epsilon, n]
            for budget in range(350, 701, 2):
                bid = proposal(model, n, m, budget, integral, down, excess)
                if bid is not None:
                    offers.append(bid)
        winner = min(offers)
        winners.append(winner)
        best = certify(model, winner, *bounds[epsilon, winner[1]], excess)
        assert best[0] < 1
    winner = min(winners)
    best = certify(model, winner, *bounds[epsilon, winner[1]], excess)
    print("certified", model[0], "parameters", winner[1:], "pair, A, mean, cap, slack", best)
    return best[0]


def old_method(model):
    # Grant the old rule zero leakage and zero other overhead at each B.
    name, initial, _, dense = model
    outcomes = []
    for budget in range(350, 701, 2):
        order = 2*budget**2
        bits = order*(66-log2(order)) if dense else 64*order
        level = (166096762-initial-bits)/2
        charge = 2*sqrt(1.5*sqrt(2*pi)/budget)
        mean = 3*SLOTS*charge/(level*log(2))
        outcomes.append((mean, budget))
    mean, budget = min(outcomes)
    print("relaxed multiplication", name, budget, mean, 1-(1-mean)**2)
    assert 1-(1-mean)**2 > .5


def shifted_gate():
    rho = arb(".85")
    gamma = arb(".01544")
    y = 2*rho-arb("1.5")
    extra = rho.sin_pi()**2*(y+arb(".5"))**2/(6*(y+rho)**3*(1-4/(81*rho)))
    assert extra < gamma
    assert rho.sin_pi()**2/(6*arb.pi()**2*rho**3) < arb(".006")
    for j in range(-180, 181):
        x = Fr(j, 20)
        h = gates(x-Fr(17, 20))[0]
        g = gates(x)[1]
        k = (interval(x)-arb(".5")).sinc_pi()**2
        assert g+float(gamma*k) >= h-1e-12
        if j == -20:
            assert g < h
    print("shift correction", extra)


def spectral_mass(n, low, scale, budget):
    # Upper rectangles in frequency. The coefficients are rounded UP before
    # convolution, so the discarded tail uses only exact integer operations.
    poly, _ = kernel(n, Fr(".006"))
    denominator = 2**60
    weights = [0]*201
    weights[low] = 3*denominator//2
    for j in range(low+1, 201):
        u = arb(j-1)/200
        f = (1-u)*u.cos_pi()/u.sin_pi()+1/arb.pi()
        w = int((denominator*f/200).ceil().unique_fmpz())
        assert f > 0 and 200*arb(w)/denominator >= f
        weights[j] = w
    limit = 200*budget//scale
    mass = fmpz_poly(weights)
    current = fmpz_poly([1])
    omitted = 0
    for k, coefficient in enumerate(poly, 1):
        current *= mass
        tail = sum(int(x) for x in current.coeffs()[limit+1:])
        omitted += abs(coefficient)*Fr(tail, denominator**k)
    print("spectral tail", low, scale, budget, limit, float(omitted))
    return interval(omitted)


def spectral_controls():
    # The spectral integral is removable at zero and continuous at one.
    nodes, weights = np.polynomial.legendre.leggauss(128)
    u = (nodes+1)/2
    density = (1-u)/np.tan(pi*u)+1/pi
    envelope = .5*(1-u)+(1-u)*np.cos(pi*u)+np.sin(pi*u)/pi
    assert np.all(np.diff(density) < 0) and density[-1] > 0
    assert np.all(envelope <= np.minimum(1.5, 1.625*(1-u)))
    for j in range(-100, 101):
        z = Fr(j, 7)
        direct = .5+.5*weights @ (density*np.sin(2*pi*u*(float(z)-1)))
        assert abs(direct-gates(z)[2]) < 1e-11
    max_peak = 0.
    for cycles in range(1, 33):
        for delta in (-.1, -.01, 0., .01, .5):
            angle = (cycles+delta)*pi
            spacing = pi/angle
            samples = np.linspace(0., spacing, 65)
            folded = sum(np.maximum(0, 1-np.abs(samples+k*spacing))
                         for k in range(-cycles-3, cycles+4))
            assert max(folded) <= folded[0]+1e-10
            max_peak = max(max_peak, folded[0]/angle)
    assert max_peak < .359
    # Small lattice case of the linear-frequency binary test.
    for j in range(-12, 13):
        assert gates(Fr(2*(j+1)))[2] == int(j >= 0)
    print("spectral gates", 201, "folds", 160, "peak", max_peak)


def unit_prices():
    assert unit_ratio(46) < arb("2.138976")
    assert 33000000+64*2**42 < 2**49
    assert unit_ratio(49) < arb("2.3")
    x = arb(2)**36
    dense = arb(".110454")*arb("1.782")*x.log()/3*(1+1/(2*x.log()**2))
    dense *= (arb(2)**66/(x*(x-1))).exp()
    assert dense < arb("1.664295")
    print("unit ratios", unit_ratio(46), dense, unit_ratio(49))


def cap_panels():
    # Each pair encodes (jump size, total independent-copy weight).
    stats = Counter()
    scale, cap = 68, 2.5
    for first in (1, 11, 37):
        for mass in (5, 750, 1000, 4000, 100000):
            for other in (0, 1, 300, 5000):
                data = [(first, mass), (101, other)]
                if (mass+other)*cap**2 < scale**2:
                    assert sqrt(mass+other) <= scale/cap
                    stats["exact"] += 1
                    continue
                lo, hi = 0., 2*cap
                for _ in range(60):
                    mid = (lo+hi)/2
                    size = sum(w*min((jump*mid/2)**2, cap**2) for jump, w in data)
                    if size < scale**2:
                        lo = mid
                    else:
                        hi = mid
                freq = np.linspace(0., 1., 501)
                phase = sum(w*np.sin(freq*hi*jump/2)**2 for jump, w in data)
                assert np.all(phase <= (scale*np.maximum(freq, 1/cap))**2+1e-9)
                stats["crossing"] += 1
                stats["above pi"] += hi > pi
    assert stats["above pi"] and stats["exact"]
    print("capped differences", dict(stats))


def capped_error():
    center = arb(1)/4
    angle = arb("2.8")
    cap = arb("2.5")
    scale = arb(68)
    root = (2*arb.pi()).sqrt()
    assert angle.sin() > center.sin()
    assert 2/arb.pi()-arb(2).cos() < arb("1.125")
    assert (arb(1)+arb(1)/4).sqrt() < arb("1.125")
    assert max(1/angle, arb("1.125")/arb.pi()) < arb(".359")
    assert arb("1.625")*arb(".359")*cap < arb("1.5")
    tail = (-(scale/cap*center.sin())**2/2).exp()
    inner = arb("1.5")*96/95*root/scale+3*tail
    outer = arb("1.625")*arb(".359")*(96*root*cap/(95*scale)+arb.pi()*tail)
    assert max(inner, outer) < arb(".05588")
    print("capped correction", inner, outer)
    return max(inner, outer)


def multiscale(model, bounds, corrections):
    integral, down = bounds[Fr(".006"), 5]
    selected = proposal(model, 5, 1024, 450, integral, down, Fr(3, 2))
    for name, charge in corrections.items():
        result = certify(model, selected, integral, down, Fr(3, 2), charge)
        print("multiscale", name, model[0], selected[1:], result)
        assert result[0] < arb(".5")


def main():
    ctx.prec = 96
    bounds = polynomials()
    leakage()
    prefix_panels()
    compare_norms()
    initial = dense_census()
    period_controls()
    unit_prices()
    shifted_gate()
    spectral_controls()
    cap_panels()
    binary_tail = spectral_mass(5, 4, 80, 450)
    cap_tail = spectral_mass(5, 80, 68, 450)
    assert binary_tail < arb(".00045") and cap_tail < arb(".000375")
    corrections = {
        "binary": arb(".42")*3*arb.pi()/80+2*binary_tail,
        "general": capped_error()+2*cap_tail,
    }
    for model in (("original", 8388634, Fr("2.138976"), False),
                  ("explicit", initial, Fr("1.664295"), True),
                  ("general", 33000000, Fr("2.3"), False)):
        old_method(model)
        optimize(model, bounds, Fr(".006"))
        value = optimize(model, bounds, Fr(".0056"))
        optimize(model, bounds, Fr(".006"), Fr("1.36544"))
        multiscale(model, bounds, corrections)
        if model[0] != "general":
            assert value < arb(".5")


if __name__ == "__main__":
    main()

