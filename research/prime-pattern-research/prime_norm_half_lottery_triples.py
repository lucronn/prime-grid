"""Compatibility of three primitive signed projections at a common dyadic precision."""

from collections import Counter
from fractions import Fraction as Fr
from itertools import product
from math import comb, isqrt
from random import Random

from flint import arb

from prime_norm_half_lottery_lifts import simple
from prime_norm_half_lottery_turns import (
    H, arcs, clipped_roots, coefficients, elliptic_moments, endpoint_checks, evaluate,
    first, fixture, integer_roots, invert, lagrange_masses, progressions, projection_line,
)


def simple_chart(v0, e, base, origin):
    t0 = invert(origin-first(v0, e), 4*base**2)
    slope = -(12*v0+6*e-1+6*base)*pow(16*t0+3, -1, 4*base) % (4*base)
    coeff = coefficients((v0, t0), (1, slope), (0, 4*base), e, base, origin)
    return t0, slope, coeff


def project(x, y, base, slope):
    shift = 2*slope*x+8*base*y
    return x, x+shift, x-shift


def local_triple(x, base, slope, coeff, modulus):
    a, b, cross, d, l, c = coeff
    constant = evaluate(a, b, c, x)
    y = simple(d//2, (l+cross*x)//2, constant//2, constant//2 % 2, modulus//2)
    assert (evaluate(d, l+cross*x, constant, y) % modulus) == 0
    return project(x, y, base, slope)


def image_checks():
    stats = Counter()
    for base, e in product((2, 4, 8), (0, 1)):
        origin = 401408*2**18+167+e
        modulus = 256
        _, slope, coeff = simple_chart(base-1, e, base, origin)
        a, b, cross, d, l, c = coeff
        hits = [project(x, y, base, slope) for x, y in product(range(modulus), repeat=2)
                if (evaluate(a, b+cross*y, c, x)+d*y*y+l*y) % modulus == 0]
        for bits in range(7):
            h = 2**bits
            actual = {tuple(z % h for z in t) for t in hits}
            expected = {tuple(z % h for z in local_triple(x, base, slope, coeff, modulus))
                        for x in range(h)}
            assert len(actual) == h and actual == expected
            stats["images"] += 1
            stats["classes"] += len(actual)
        stats["grid"] += modulus**2
    print("local images", dict(stats))


def planted():
    base, modulus = 4, 2**358
    count = 0
    for e, turn, origin, v, t in endpoint_checks():
        v0 = v % base
        t0, slope, coeff = simple_chart(v0, e, base, origin)
        x = (v-v0)//base
        y, rem = divmod(t-t0-base*slope*x, 4*base**2)
        assert not rem
        triple = project(x, y, base, slope)
        assert triple[1]+triple[2] == 2*triple[0]
        for bits in (1, 6, 40, 100, 150, 179, 195):
            h = 2**bits
            predicted = local_triple(x % h, base, slope, coeff, modulus)
            assert all((a-b) % h == 0 for a, b in zip(triple, predicted))
            count += 1
    print("planted triples", count)


def projected_rule(direction, shift, radius, residue, h, moments, degree, coeff, modulus):
    u, v = direction
    expected = [sum(comb(n, i)*u**i*v**(n-i)*moments[i, n-i] for i in range(n+1))
                for n in range(degree+1)]
    nodes = []
    for j in range(degree+1):
        # Round a high-precision proposal in primitive offset units.
        theta = arb.pi()*(2*j+1)/(2*degree+2)
        proposed = (radius*theta.cos()-shift-96*residue)/(96*h)
        nearest = (proposed+arb(1)/2).floor().unique_fmpz()
        assert nearest is not None
        offset = residue+h*int(nearest)
        assert (offset-residue) % h == 0
        poly = projection_line(coeff, u, v, offset)
        runs = progressions(*poly, modulus.bit_length()-1)
        parts = arcs(*poly, modulus, 5)
        assert runs and parts and not clipped_roots(parts, runs)
        assert not integer_roots(poly, modulus, 5)
        nodes.append(offset)
    return nodes, lagrange_masses(nodes, expected)


def false_classes():
    degree, base = 6, 4
    origin, size, point, coeff, turn = fixture(degree)
    label = 96*(origin+turn*size)+31
    modulus = size//32
    moments = elliptic_moments(point, coeff, turn, modulus, label, degree)
    last = (isqrt(label)//(144*base*(degree+1)**2)).bit_length()-1
    assert last == 179
    x0, y0 = 10, 16*point[1]+3
    r = arb(label).sqrt()
    forms = [((1, 0), x0, r), ((3, 32), x0+3*y0, 2*r), ((-1, -32), x0-3*y0, 2*r)]
    rng, stats, minimum = Random(168), Counter(), Fr(1)
    for bits in (*range(7), 40, 100, 150, last):
        h = 2**bits
        classes = range(h) if bits <= 6 else [0, h-1, *[rng.randrange(h) for _ in range(3)]]
        for x in classes:
            residues = local_triple(x, base, 1, coeff, modulus)
            rules = [projected_rule(form, shift, radius, z % h, h, moments, degree, coeff, modulus)
                     for (form, shift, radius), z in zip(forms, residues)]
            for nodes, weights in rules:
                minimum = min(minimum, min(weights))
                assert sum(weights) == 1
                stats["lines"] += len(nodes)
            bad = 0
            for x1, a, b in product(*(nodes for nodes, _ in rules)):
                discrepancy = a+b-2*x1
                assert discrepancy % h == 0
                bad += discrepancy != 0
            assert bad
            stats["incompatible"] += bad
            stats["triples"] += (degree+1)**3
            stats["classes"] += 1
    print("false couplings", dict(stats), "last", last, "minimum", float(minimum))


def physical():
    constant = (2+arb.pi()**2/(2*arb(3).sqrt()*(arb(47)/48)*(arb(5)/6).sqrt()))/12
    assert constant < arb(".434")
    k, base = H//2, 2**21+1
    for s in (1, k//3):
        # The radical factors 2^(k-30) out of the label radius.
        radius = arb(192*401408).sqrt()
        outer = arb(192*434175).sqrt()
        lower = k-30-s+int((radius/(144*base**2)).log_base(2).floor().unique_fmpz())
        upper = k-30-s+int((outer/4).log_base(2).ceil().unique_fmpz())
        assert upper < H-60-2*s and upper-lower < 50
        print("physical s, all live through, exact by, bit gap, one-bit years exponent",
              s, lower, upper, upper-lower, lower-67)


if __name__ == "__main__":
    from flint import ctx

    with ctx.workprec(300):
        image_checks()
        planted()
        false_classes()
        physical()
