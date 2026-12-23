"""Certified enclosures of the local roughness product by shared log-L moments."""

from math import cos, gcd, pi

from flint import arb, ctx, fmpq, fmpq_poly

from quadratic_line_radius_strip_singular_grid_cmspinmass import chi8, epsilon, primes


def polynomials(n):
    """Hermite interpolation with rational nodes near the cosine grid."""
    x = fmpq_poly([0, 1])
    half = fmpq(1, 2)
    nodes = [fmpq(round(8192*(1-cos(pi*j/n))), 16384) for j in range(n+1)]
    assert nodes[0] == 0 and nodes[n//2] == half and nodes[-1] == 1
    assert all(a < b for a, b in zip(nodes, nodes[1:]))
    simple = {nodes[0], half, nodes[-1]}
    full = fmpq_poly([1])
    for a in nodes:
        full *= (x-a)**(1 if a in simple else 2)

    def cardinal(a):
        if a in simple:
            basis = full//(x-a)
            return basis*(1/basis(a))
        basis = full//((x-a)**2)
        basis *= 1/basis(a)
        return basis*(1-(x-a)*basis.derivative()(a))

    lower = sum((cardinal(a) for a in nodes if a > half), fmpq_poly([]))
    upper = lower+cardinal(half)
    for poly, at_jump in ((lower, 0), (upper, 1)):
        derivative = poly.derivative()
        assert poly.degree() <= 2*n-2
        for a in nodes:
            assert poly(a) == (at_jump if a == half else int(a > half))
            if a not in simple:
                assert derivative(a) == 0
    return lower, upper


def log_moments(degree):
    residues = [a for a in range(1, 40) if gcd(a, 40) == 1]
    shifts = [arb(a)/40 for a in residues]
    moments = [arb(0)]
    for j in range(1, degree+1):
        s = 1+arb(j)/45
        values = [s.zeta(a) for a in shifts]
        weight = arb(40)**(-s)
        moment = arb(0)
        for f in (0, 1):
            for g in (0, 1):
                series = sum(chi8(a)**f*epsilon(a)**g*z for a, z in zip(residues, values))
                moment += (weight*series).log()
        moments.append(moment)
    return moments


def correction(b, small):
    powers = arb(0)
    higher = arb(0)
    for p in small:
        if p in (2, 5):
            continue
        split = chi8(p) == epsilon(p) == 1
        if split:
            higher += (arb(p+2)/(p-2)).log()-arb(4)/p
        q, e = p*p, 2
        while q <= 1 << b:
            if split or e % 2 == 0:
                powers += arb(4)/(e*q)
            q *= p
            e += 1
    return powers, higher


def price(b, polys, moments, small, cutoff):
    assert cutoff <= 1 << b
    scale = arb(2)**(arb(b)/45-1)
    scaled = [value*scale**j for j, value in enumerate(moments)]
    bottom, top = (sum(arb(c)*value for c, value in zip(poly.coeffs(), scaled))
                   for poly in polys)
    powers, higher = correction(b, small)
    left = (powers-higher-top-arb(3)/cutoff**2).exp()
    right = (powers-higher-bottom+arb(2)/cutoff).exp()
    assert 0 < left < right < 1
    if b >= 40:
        assert right/left < arb(11)/10
    print("Bits, lower, upper, ratio", b, left.str(15), right.str(15), (right/left).str(10))
    return left, right, powers


def control(b, estimate):
    value = arb(1)
    for p in primes(1 << b):
        if p > 5 and pow(2, (p-1)//2, p) == pow(-10, (p-1)//2, p) == 1:
            value *= arb(p-2)/(p+2)
    left, right, powers = estimate
    assert left < value < right
    assert right*(-powers).exp() < value
    print("Direct, omitting prime powers fails", value.str(14))


if __name__ == "__main__":
    ctx.prec = 320
    n, cutoff = 56, 4096
    polys = polynomials(n)
    moments = log_moments(2*n-2)
    small = primes(cutoff)
    for b in (12, 13, 15, 16, 40, 42, 45):
        estimate = price(b, polys, moments, small, cutoff)
        if b <= 16:
            control(b, estimate)
