"""Conditional complete-period GFN survival bounds and exact local controls."""

from collections import Counter
from math import gcd, isqrt

from flint import arb, ctx, nmod_poly

from gfn_lift_profile import kernel
from structure import primes_through


# Homogeneous coefficients in increasing order of the first coordinate.
MAPS = (
    ((0, 1), (1, 0)),
    ((1, 0), (0, 1)),
    ((0, 0, 0, 0, 0, 1), (1, 0, 0, 0, 0, 0)),
    ((1, 1, 0, 0, 0, 1), (1, 0, 1, 0, 0, 0)),
    ((16, 1), (-1, 1)),
    ((1, 2), (1, 1)),
    ((1, 81), (1, 1)),
)


def local_controls(exponents):
    """Compare direct homogeneous powers with degree-one fiber counts."""
    counts = Counter()
    examples = {}
    for q in primes_through(257)[1:]:
        x = nmod_poly([0, 1], q)
        split = x**q-x
        for d in exponents:
            roots = [z for z in range(1, q) if pow(z, d, q) == q-1]
            assert len(roots) == (d if (q-1) % (2*d) == 0 else 0)
            for index, (a, c) in enumerate(MAPS):
                numerator, denominator = nmod_poly(list(a), q), nmod_poly(list(c), q)
                affine = [(int(numerator(t)), int(denominator(t))) for t in range(q)]
                values = affine+[(a[-1] % q, c[-1] % q)]
                common = sum(pair == (0, 0) for pair in affine)
                bad = common or values[-1] == (0, 0)
                direct = [v != 0 and (pow(u, d, q)+pow(v, d, q)) % q == 0
                          for u, v in values]
                finite = infinity = regular = 0
                for z in roots:
                    fiber = numerator-z*denominator
                    points = split.gcd(fiber).degree()-common
                    finite += points
                    infinity += c[-1] % q != 0 and (a[-1]-z*c[-1]) % q == 0
                    if (not bad and fiber.degree() == len(a)-1
                            and fiber.gcd(fiber.derivative()).degree() == 0):
                        regular += points
                assert (finite, infinity) == (sum(direct[:-1]), direct[-1])
                assert regular <= finite
                counts["panels"] += 1
                counts["inputs"] += q+1
                counts["common"] += bool(bad)
                counts["infinity"] += infinity
                if not bad and finite != len(roots):
                    label = "improved" if finite < len(roots) else "worse"
                    counts[label] += 1
                    if len(a) == 6:
                        examples.setdefault(label, (d, q, index, len(roots), finite))
    assert counts["common"] and counts["infinity"]
    assert counts["improved"] and counts["worse"]
    print("Local D, counts, examples (D,q,map,native,affine)", exponents, dict(counts), examples)


def ramp_controls():
    """Exact checks in units of h/8 for both endpoints and overlapping ramps."""
    width = 8
    checks = 0
    for end in (0, 1, 4, 7, 8, 9, 12, 15, 16, 64):
        area = 0
        for point in range(-width-1, end+width+2):
            def ramp(start):
                return min(width, max(0, point-start))

            upper = ramp(-width)-ramp(end)
            lower = 0 if end < width else ramp(0)-ramp(end-width)
            assert 0 <= lower <= width*(0 < point <= end) <= upper <= width
            area += upper-lower
            checks += 1
        assert area == width*(width+min(end, width))
    print("Ramp checks", checks)


def component_controls(primes, exponents):
    """Fixed raw denominator. Count pairs directly and by scaling each direction."""
    # A, F, deg(F), k, bad primes for the displayed reductions.
    examples = (
        (lambda u, v: u, lambda u, v: v, 1, 1, ()),
        (lambda u, v: u**5, lambda u, v: v**3*(u*u+v*v), 5, 1, ()),
        (lambda u, v: u**4+v**4, lambda u, v: u*v, 2, 2, ()),
        (lambda u, v: v**5, lambda u, v: u**5+v**5, 5, 1, ()),
        (lambda u, v: v**5, lambda u, v: u**5+41*v**5, 5, 1, (41,)),
    )
    counts = Counter()
    for q in primes:
        for a, f, r, k, bad in examples:
            direct = Counter()
            scaled = Counter()
            for u in range(q):
                for v in range(q):
                    w = f(u, v) % q
                    if w not in (1, q-1):
                        continue
                    direct[w] += 1
                    for d in exponents:
                        direct[w, d] += pow(a(u, v), d, q) == q-1
            size = gcd(r, q-1)
            for u, v in [(t, 1) for t in range(q)]+[(1, 0)]:
                value = f(u, v) % q
                if not value:
                    continue
                inverse = pow(value, -1, q)
                image = a(u, v)*inverse**k % q
                for w in (1, q-1):
                    if pow(w*inverse, (q-1)//size, q) != 1:
                        continue
                    scaled[w] += size
                    for d in exponents:
                        scaled[w, d] += size*(pow(image, d, q) == q-1)
            assert direct == scaled
            cap = q+1+isqrt(q*((r-1)*(r-2))**2)
            for w in (1, q-1):
                assert (direct[w] > cap) == (q in bad)
                counts["components"] += 1
                counts["bad"] += q in bad
                counts["points"] += direct[w]
                counts["strikes"] += sum(direct[w, d] for d in exponents)
            if k == 2 and direct[1]+direct[q-1] > q+1+isqrt(36*q):
                counts["pooled failures"] += 1
    assert counts["strikes"]
    assert counts["bad"] if 41 in primes else counts["pooled failures"]
    print("Fixed components, D and counts", exponents, dict(counts))


def percent_upper(log_gain):
    """Ceiling in billionths of one percentage point."""
    units = int(((log_gain.exp()-1)*10**11).upper().ceil().unique_fmpz())
    return f"{units//10**9}.{units%10**9:09d}%"


def bounds(level, cut, percent_limit, *, fixed_denominator=False):
    d = 1 << level
    x = arb(cut)
    height = arb(2)**159
    two = arb(2)
    h = two**(-6 if fixed_denominator else -9)
    log_x = x.log()
    log_disc = (220**4*height**8/125).log()
    log_resultant = (6**5*height**10).log()
    field_degree = (25 if fixed_denominator else 5)*d
    degree = field_degree+d
    disc_sum = degree*arb(d).log()+d*log_disc
    bad_budget = log_disc+(2*height).log()+log_resultant
    geometry = 1/x
    if fixed_denominator:
        disc_sum += d*(4*log_disc+25*arb(5).log()+20*log_resultant)
        bad_budget += (two**20*(6*height**2)**4).log()
        geometry += 12*(1/x+arb(1)/d)/x.sqrt()

    # Loss at bad primes, affine-to-projective correction and native log terms.
    bad = field_degree*bad_budget/(x*log_x)
    corrections = bad+field_degree*geometry+d**2/(2*(x-d))
    c = (1/(2*arb.pi())+2/log_x)*disc_sum+field_degree
    b = degree*(1/(8*arb.pi())+2/log_x**2)
    sharp = (c+b*log_x+2*(1+1/log_x)*(c+b*(log_x+2)))/x.sqrt()+corrections

    # Both zeta functions together. Their Euler derivatives at real s>1 are negative.
    m = disc_sum/2+3
    zero_bound = degree*kernel(m/degree, h, sharp=False)
    powers = field_degree*(2/x+1/(d*x.sqrt())+3/x.root(3)**2)
    left = x*(-h).exp()
    assert 4 < left < two**256

    def endpoint(start):
        return (zero_bound/start.sqrt()+degree/(start-1))/start.log()

    fixed = corrections+powers+endpoint(left)+h/left.log()
    all_bands = fixed+endpoint(left)+h/left.log()
    remote = two**256*(-h).exp()
    long_bands = fixed+endpoint(remote)+h/remote.log()
    assert long_bands < all_bands
    assert 100*(all_bands.exp()-1) < arb(percent_limit)
    print("Fixed denominator, level, cut, sharp, smoothed, Y>=2^256", fixed_denominator, level, cut,
          *(percent_upper(value) for value in (sharp, all_bands, long_bands)))
    print("Log charges: corrections, powers, one endpoint, one pole strip",
          *(value.str(12) for value in (corrections, powers, endpoint(left), h/left.log())))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions for the controls and bounds")
    ctx.prec = 192
    local_controls((4, 8))
    ramp_controls()
    bounds(23, (1 << 24)*((13 << 56)-70383), ".05")
    bounds(23, 1 << 79, ".25")
    bounds(21, 234858361249 << 44, ".03")
    local_controls((16, 32))
    component_controls((17, 41), (4, 8))
    bounds(23, (1 << 24)*((13 << 56)-70383), "1", fixed_denominator=True)
    bounds(23, 1 << 79, "5", fixed_denominator=True)
    bounds(21, 234858361249 << 44, ".6", fixed_denominator=True)
    component_controls((97, 193, 257), (16, 32))
