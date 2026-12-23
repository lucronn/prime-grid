"""Controls for log-grid aliases, the reflected phase and address compression."""

from collections import Counter
from fractions import Fraction as F
from math import comb
from random import Random

import numpy as np
from flint import acb, arb, ctx

from prime_norm_window_heat import H, Row, count_signed
from prime_norm_window_mellin import B0, real, response, spectrum
from prime_norm_window_wide import WIDTH


def address_parts(row, bit):
    """Shorter of the two progressions in the periodic one-based mask."""
    if bit < 0:
        yield row.start, row.step, row.width
        return
    width = 1 << bit
    groups = 1 << (row.degree-bit-1)
    first = row.start+(width-1)*row.step
    if width <= groups:
        for j in range(width):
            yield first+row.step*j, row.step*2*width, groups
    else:
        for j in range(groups):
            yield first+row.step*2*width*j, row.step, width


def row_controls():
    stats = Counter()
    for d in range(1, 10):
        row = Row(13+24*d, 24*(d+1), d)
        for bit in range(-1, d):
            parts = list(address_parts(row, bit))
            direct = [row.start+j*row.step for j in range(row.width)
                      if bit == -1 or (j+1) >> bit & 1]
            recovered = [start+j*step for start, step, count in parts for j in range(count)]
            assert sorted(recovered) == direct
            stats["addresses"] += len(direct)
            if d > 6:
                continue
            for s in (acb(.5, 2), acb(2, 19), acb(-.25, 31)):
                exact = sum((s*arb(n).log()).exp() for n in direct)
                total = acb(0)
                for first, step, count in parts:
                    origin = arb(first)/step
                    total += (s*arb(step).log()).exp()*((-s).zeta(origin)-(-s).zeta(origin+count))
                    stats["Hurwitz calls"] += 2
                assert abs(exact-total) < arb(2)**-52
                stats["analytic masks"] += 1
    total = 0
    for d in (22, 21, 21):
        row = Row(13, 24, d)
        for bit in range(-1, d):
            parts = list(address_parts(row, bit))
            assert sum(length for _, _, length in parts) == (row.width if bit == -1 else 1 << (d-1))
            total += len(parts)
    assert total == 10237
    print("address", dict(stats), "full progression count", total)


def large_stencil():
    stats = Counter()
    for d in (1, 2, 8, 128, 1024):
        # Scale out the common scalar 4^d / binomial(2d,d).
        height = arb(4)**d/comb(2*d, d)
        assert 1 <= height <= 2*d+1
        first_mass = (arb.pi()/8).sinc()**8*height
        assert first_mass > .7
        for offset in (0, 1, 2, 3):
            u = arb.pi()/4+offset/(2*arb(d).sqrt())
            actual = (u/2).sinc()**8*(2*u).sin()**(2*d)*height
            assert 0 <= actual <= height
            if d <= 8:
                value = response(acb(1, u*32), 13, arb(1)/32, d)
                assert abs(abs(value)*real(B0)*32/13-actual) < arb(2)**-72
            stats["bands"] += 1
    d = 1 << 28
    ratio = (2*d*arb(1)+1).lgamma()-2*(arb(d)+1).lgamma()-d*arb(4).log()
    assert 1 < (-ratio).exp() < 2*d+1
    assert WIDTH*128 < 8*(d+1)
    print("stencil", dict(stats), "physical peak multiplier", (-ratio).exp())


def gamma_phase():
    stats = Counter()
    for power in range(0, 43, 3):
        t = arb(2)**power
        for eps in (arb(2)**-28, arb(1)/32):
            a = acb(1+eps, -t)
            phase = 2*a.polygamma(1).imag
            assert 1/(50*t) < phase < arb.pi()/t
            amplitude = (2*a.lgamma().real+arb.pi()*t).exp()/(2*arb.pi())
            assert 0 < amplitude <= 4*t**(1+2*eps)
            assert arb.pi()+2*a.digamma().imag > 0
            for shift in (-1, 0, 1):
                point = 2*a.digamma().real+shift
                slope = point-2*a.digamma().real
                if shift:
                    assert slope*shift > arb(1)/2
                else:
                    assert slope.contains(0)
                stats["phase slopes"] += 1
            stats["amplitudes"] += 1
    print("gamma", dict(stats))


def finite_residues():
    period = arb(5)
    step = 2*arb.pi()/period
    height = 3*step/2
    h = arb(1)/20

    def function(s):
        return spectrum(s)*response(s, 13, h, 0)

    def edge(start, stop):
        def kernel(s, analytic):
            return function(s)/(((s-acb(.5))*period).exp()-1)
        value = acb.integral(kernel, start, stop, abs_tol=1e-9, rel_tol=1e-10)
        assert value.imag.rad() < 1e-6
        return value.imag

    left, right = acb(-.25, height), acb(2, height)
    vertical = edge(acb(2), right)-edge(acb(-.25), left)
    top = edge(left, right)
    sampled = (function(acb(.5))+2*function(acb(.5, step)).real).real/period
    pole = arb.pi()*response(acb(1), 13, h, 0).real/((period/2).exp()-1)
    assert ((vertical-top)/arb.pi()-sampled-pole).contains(0)
    assert abs(top) > 1e-5 and pole > .1
    wrong = pole*(h/2).sinh()**8/(h/2)**8
    assert abs(wrong-pole) > 1e-5
    print("finite critical grid", sampled, "pole", pole)


def alias_panels():
    # Rotation moments with a finite Dirichlet series. The center grid is
    # chosen so that adjacent powers of two replicate the same mark.
    stats = Counter()
    counts = count_signed(112)
    for d in (0, 1):
        for m in (5, 13):
            h = arb(1)/(520*(1+d))
            period = arb(2).log()
            step = 2*arb.pi()/period
            # All continuations covered by this toy series are exactly centered.
            powers = []
            for j in range(-8, 8):
                center = F(m)*F(2)**j
                for n, count in enumerate(counts[1:], 1):
                    if not count:
                        continue
                    if center == n:
                        powers.append(j)
                        assert count == counts[m]
                    else:
                        assert abs((arb(n)/real(center)).log()) > 4*(1+d)*h
            assert powers == list(range(len(powers)))
            frequencies = np.nonzero(counts[1:])[0]+1
            angles = np.log(frequencies/m)
            weights = np.array(counts)[frequencies]*(m/frequencies)**2
            for shift in (0, .125, .25, .5):
                nodes = np.arange(-4096, 4097)+shift
                z = float(h)*(1+1j*float(step)*nodes)
                sinc = np.sinh(z/2)/(z/2)
                factor = float(h/real(B0)/period)*sinc**8
                if d:
                    factor *= -2*np.sinh(2*z)**2
                total = 0j
                for offset in range(0, len(nodes), 512):
                    piece = slice(offset, offset+512)
                    weighted = np.exp(-1j*float(step)*nodes[piece, None]*angles)@weights
                    total += factor[piece]@weighted
                expected = counts[m]*sum(np.exp(-2j*np.pi*shift*j)/4**j for j in powers)
                assert abs(total-expected) < 1e-6
                stats["wrong orientation"] += int(abs(total-expected.conjugate()) > .1)
                stats["unremoved replicas"] += int(abs(total-counts[m]) > .1)
                stats["rotations"] += 1
    print("replicas", dict(stats))


def recurrence_controls():
    """Verify the search for recurrent quadratic phases and the cubic remainder."""
    stats = Counter()
    random = Random(6581)
    for length in (16, 64, 256):
        den = 7879
        for _ in range(32):
            a = random.randrange(1, den)
            b = random.randrange(1, den)
            t = np.arange(1, 16*length+1)
            residues = (a*t+b*t*t) % den
            hits = np.flatnonzero(np.minimum(residues, den-residues)*length <= 2*den)
            assert len(hits)
            stats["first hits"] += 1
            stats["largest first"] = max(stats["largest first"], int(hits[0])+1)
            # Compare direct Fejer means to the weighted Fourier identity.
            order = 12
            values = np.exp(2j*np.pi*residues/den)
            kernel = abs(sum(values**i for i in range(order)))**2/order
            expanded = 1+2*sum((1-i/order)*np.mean(values**i).real for i in range(1, order))
            assert abs(kernel.mean()-expanded) < 1e-10
            stats["phases"] += len(t)
    with ctx.workprec(500):
        for power in (81, 97, 112):
            x = 2**power+19
            y = 2**(power-1)+14
            m = x*x+y*y
            step = 8*9*7*11**2
            for length in (3, 17, 111, 257):
                for multiplier in (1, 2, 7, 15):
                    scale = multiplier*step
                    for index in range(1, 10000):
                        gap = index*scale
                        linear = F(2*x*gap, length)
                        quadratic = F((m-2*x*x)*gap*gap, m*length)
                        phase = linear+quadratic
                        alias = round(phase)
                        if abs(phase-alias)*length < F(1, 4):
                            break
                    else:
                        raise AssertionError("missing scaled recurrence")
                    n = (x+gap)**2+y*y
                    logshift = m*(arb(n)/m).log()
                    error = abs(logshift-real(phase)*length)
                    assert error < gap**3/arb(m).sqrt()
                    assert abs(logshift-length*alias) < 1
                    assert alias > 0 and n % step == m % step
                    stats["translated sites"] += 1
                    stats["linear failures"] += int(abs(logshift-length*round(linear)) > 1)
    assert stats["linear failures"]
    print("quadratic", dict(stats))


def deletion_controls():
    """Delete high and low terms and avoid them at the inverse witness."""
    stats = Counter()
    hist = count_signed(1 << 16)
    for label in (13, 37, 85, 109):
        period = 8*27*7*11**2
        labels = [label+period*j for j in (4, 5, 6)]
        primary = labels[1]
        large_terms = set()
        for planted, target in ((257, labels[2]), (325, labels[0])):
            large_terms.add(round(F(primary*target, planted)))
        forbidden = set(range(1, 257)) | large_terms
        for n in range(1, 4097):
            if not hist[n] or n in forbidden:
                continue
            hits = []
            bad_dual = False
            for target in labels:
                for k in (n*target//primary, n*target//primary+1):
                    if abs(n*target-k*primary) <= 2*n:
                        hits.append((target, k))
                for large in large_terms:
                    if abs(large*n-target*primary) <= 2*primary:
                        bad_dual = True
            if bad_dual:
                stats["reciprocal hits"] += 1
            if hits == [(primary, n)] and not bad_dual:
                stats["witnesses"] += 1
            else:
                stats["excluded"] += 1
    assert stats["witnesses"] and stats["excluded"]
    print("inverse", dict(stats))


def paired_witness():
    """Enclose a real cosine test after subtracting specified coefficients."""
    m = 5
    h = arb(1)/20
    width = 4*h
    period = arb(2).log()*17
    delta = 2*arb.pi()/period
    limit = 320
    counts = count_signed(50)
    removed = (2, 4, 9, 25)
    integral = arb(0)
    for k in range(limit+1):
        s = acb(2, k*delta)
        correction = sum(counts[n]*(-s*arb(n).log()).exp() for n in removed)
        value = ((spectrum(s)-correction)*response(s, m, h, 0)).real
        integral += (1+int(k != 0))*value*(k*delta*arb(m).log()).cos()
    integral /= period
    alias = 9*(2*width).exp()*m*m/((1 << 17)-1)
    tail = 2/period*h*m**2/real(B0)*8*(2*(h/2).cosh()/(h*delta))**8/(7*limit**7)
    error = alias+tail
    # The witness at x=m receives only n=1. At 1/m the center was deleted.
    reciprocal = arb(0)
    for n in range(1, len(counts)):
        if not counts[n] or n in removed:
            continue
        y = (arb(n)/(m*m)).log()/h
        if abs(y) >= 4:
            continue
        assert abs(y) < 4
        basis = sum((-1)**j*comb(8, j)*(y+4-j)**7
                    for j in range(9) if y+4 > j)/5040
        reciprocal += counts[n]*basis/(real(B0)*n)
    target = (4*m*m+reciprocal)/2
    assert abs(integral-target) < error < arb(1)/100
    assert abs(integral-(target+arb(counts[25])/(2*25))) > error
    print("paired witness", integral, "exact target ball", target, "error bound", error)


def physical():
    assert H == 332_192_840 and WIDTH < 2**23
    bound = 221_450_000
    assert 3*bound//2-(H-30)+6100+80 < -11_600
    assert 2*bound+6100-(H-30)-3*(H-30)//4 < -100_000_000
    assert 2*166_080_000+24 < H-30
    assert 166_080_000+H//2+240 < H-30
    assert 3*(13_000_000+75*500_000)+1000 < H//2-15
    assert 2*6_197_703+40 < 13_000_000
    assert 2*2**28*4 > 2*H+6100+200
    print("continuous exponent", 3*bound//2-(H-30)+6100+80)


if __name__ == "__main__":
    with ctx.workprec(112):
        row_controls()
        large_stencil()
        gamma_phase()
        finite_residues()
        alias_panels()
        recurrence_controls()
        deletion_controls()
        paired_witness()
        physical()
