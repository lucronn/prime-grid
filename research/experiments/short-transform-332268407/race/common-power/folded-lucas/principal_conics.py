"""Conic certificates for an interval of divisors shared across Proth multipliers."""

from math import isqrt
from random import Random
from time import process_time

from flint import fmpz_mat, fmpz_mpoly_ctx, fmpz_poly

from principal_intervals import near_roots, scan, solve, width_bits
from proth_eta import EXPONENT


P, Y = fmpz_mpoly_ctx.get(("p", "y")).gens()


def guaranteed_bits(m, kbits, start_bits):
    """2^start_bits <= A < 2^(start_bits+1), with W/A^2 >= 1."""
    alpha_bits = m-2*start_bits
    tau_bits = 2*kbits+3
    bits = (3*start_bits-14-3*alpha_bits-5*tau_bits)//8
    assert alpha_bits >= 2 and bits >= 4
    assert 3*bits >= 12+start_bits+1
    assert 2*bits+tau_bits <= start_bits
    return bits


def conic_basis(w, a, length):
    """Integer rows for p², p, 1, y, y², py-W after multiplying by p²."""
    h = length
    return fmpz_mat([
        [a**4, 4*a**3*h, 6*a*a*h*h, 4*a*h**3, h**4, 0],
        [a**3, 3*a*a*h, 3*a*h*h, h**3, 0, 0],
        [a*a, 2*a*h, h*h, 0, 0, 0],
        [w*a, w*h, 0, 0, 0, a],
        [w*w, 0, 0, 0, 0, 2*w],
        [0, 0, 0, 0, 0, a*a],
    ])


def certified_rows(w, cap, center, length):
    basis = conic_basis(w, center, length)
    reduced, transform = basis.lll(transform=True, gram="exact")
    for i in range(6):
        a, d, f, e, c, b = (int(transform[i, j]) for j in range(6))
        g_norm = sum(abs(int(reduced[i, j])) for j in range(5))
        h_norm = (abs(int(reduced[i, 5])) + abs(2*center*b+e)*length
                  + abs(b)*length**2)
        # Bound |k² p² F| directly. k² F is an integer at every hit.
        if cap**2*g_norm + cap*h_norm + abs(c) < center**2:
            yield a*P**2 + d*P + f + e*Y + c*Y**2 + b*(P*Y-w)


def integer_roots(poly):
    """Integer p roots of a nonzero univariate eliminant."""
    assert poly and poly.degrees()[1] == 0
    coeffs = [0]*(int(poly.degrees()[0])+1)
    for (i, _), value in poly.to_dict().items():
        coeffs[i] = value
    return {int(root) for root, _ in fmpz_poly(coeffs).roots()}


def line_candidates(line, w, center, length):
    terms = line.to_dict()
    u, v, f = (int(terms.get(key, 0)) for key in ((1, 0), (0, 1), (0, 0)))
    if not v:
        return integer_roots(line)
    if abs(2*v) > 3*abs(u):
        return None
    x = fmpz_poly([center, 1])
    poly = u*x*x+f*x+v*w
    # At a hit the absolute product of root distances is at most 3/4.
    # Rounding to the nearest odd p is safe.
    # near_roots guarantees <1/(4*degree) = 1/8 and sqrt(3/4)+1/8 < 1.
    return {center+t for t in near_roots(poly, center, length)}


def excludes_rationals(conic):
    terms = conic.to_dict()
    a, b, c, d, e, f = (int(terms.get(key, 0))
                         for key in ((2, 0), (1, 1), (0, 2), (1, 0), (0, 1), (0, 0)))
    if not c or b*b != 4*a*c or 2*b*e != 4*c*d:
        return False
    disc = e*e-4*c*f
    return disc < 0 or isqrt(disc)**2 != disc


def proposals(w, cap, center, length):
    rows = certified_rows(w, cap, center, length)
    first = next(rows, None)
    if first is None:
        raise ArithmeticError("No certified conic at this width")
    if first.degrees()[1] == 0:
        return integer_roots(first), "univariate"
    if excludes_rationals(first):
        return set(), "discriminant"
    for other in rows:
        elim = first.resultant(other, "y")
        if elim:
            return integer_roots(elim), "resultant"
    points = set()
    for factor, _ in first.factor()[1]:
        if factor.total_degree() != 1:
            raise ArithmeticError("Need a second conic or a smaller width")
        candidates = line_candidates(factor, w, center, length)
        if candidates is None:
            raise ArithmeticError("Line exceeds the root-distance bound")
        points.update(candidates)
    return points, "lines"


def conic_solve(m, cap, center, length):
    assert center > cap >= 2 and length > 0
    w = 1 << m
    points, kind = proposals(w, cap, center, length)
    assert len(points) <= 4
    found = []
    for p in sorted(points):
        if p % 2 and center <= p <= center+length:
            k = -pow(2, -m, p) % p
            if 2 <= k <= cap and (1+k*w) % p == 0:
                found.append((p, k))
    return found, kind


def planted(r):
    """A divisor of 1+8*2^(4r-1) near sqrt(W) via Sophie Germain."""
    x = 1 << r
    m = 4*r-1
    p = 2*x*x+2*x+1
    if p % 5:
        p -= 4*x
    assert p % 5 == 0
    p //= 5
    assert (1+(8 << m)) % p == 0 and 2*p*p < 1 << m < 8*p*p
    return m, p


def small_controls():
    rng = Random(213371)
    m, cap, known = 97, 12, 286_039_436_467_069
    length = 1 << 12
    starts = [known, known-length, 1 << 47]
    starts.extend(known-rng.randrange(length+1) for _ in range(30))
    starts.extend(rng.randrange(1 << 48, isqrt(1 << m)-length) for _ in range(64))
    hits = 0
    for center in starts:
        basis = conic_basis(1 << m, center, length)
        assert abs(basis.det()) == (1 << (3*m))*length**10*center**2
        found, _ = conic_solve(m, cap, center, length)
        assert found == scan(m, cap, center, length)
        hits += len(found)
    assert hits == 32
    assert excludes_rationals((3*P+2*Y+1)**2-5)
    assert not excludes_rationals((3*P+2*Y+1)**2-4)
    print("exhaustive controls, width, hits", len(starts), length, hits)


def guaranteed_controls():
    cap = (1 << 28)-1
    rng = Random(271828)
    for r in (540, 650, 768):
        m, p = planted(r)
        b = p.bit_length()-1
        bits = guaranteed_bits(m, 28, b)
        length = 1 << bits
        offsets = (0, 1, length//2, length-1, length, rng.randrange(length+1))
        begin = process_time()
        for offset in offsets:
            assert 1 << b <= p-offset
            found, _ = conic_solve(m, cap, p-offset, length)
            assert (p, 8) in found
        direct, kind = conic_solve(m, cap, 1 << b, length)
        assert direct == [] and kind == "lines"
        print("m, divisor bits, old/new log2 width, seven calls ms",
              m, b+1, width_bits(m, 28, 1, b), bits,
              round(1000*(process_time()-begin), 3))


def timed_comparison():
    """Time one conic versus an exact union of old intervals at two step sizes."""
    m, cap, p = 153, 15, 103_619_899_436_615_956_771_129
    length = 1 << 24
    centers = (p-7_189_053, (1 << 76)+9_181_493_047_992_169_381)
    expected = [[(p, 11)], []]

    def old(step):
        return [sorted({hit for j in range(0, length, step)
                        for hit in solve(m, cap, 1, a+j, step)[0]}) for a in centers]

    def new():
        return [conic_solve(m, cap, a, length)[0] for a in centers]

    def measure(fn, count):
        start = process_time()
        for _ in range(count):
            assert fn() == expected
        return round(1000*(process_time()-start)/count, 4)

    step = 1 << width_bits(m, 4, 1, 76)
    print("width, counts and CPU ms per pair (old, larger checked step, conic)",
          length, length//step, measure(lambda: old(step), 12),
          length//(4*step), measure(lambda: old(4*step), 24), 1, measure(new, 100))


def capacity_check():
    """Integer checks for the disconnected-set Lagrange bound in the target band."""
    b = EXPONENT//2
    nbits = EXPONENT+1
    u = 83_048_201
    # log2(B)^2/log2(n) < u + 1/1,000,000.
    assert 10**6*b*b < (u*10**6+1)*nbits
    # e < 11/4 and 2^(1/1,000,000) < 17/16.
    assert 17**16 > 2*16**16 and 1+11*17/(4*16) < 4
    # pi(B)-pi(B/2) > 0.37 B/log B > B/2^29.
    assert 2*63_000*(b-1) > 125_506*b
    assert 7*b < 10*2**27 and 37*2**29 > 100*2**27
    width = guaranteed_bits(EXPONENT, 28, b-1)
    print("target width, uniform calls, lower bound on polynomial count (log2)",
          width, b-1-width, b-29-(u+2))


if __name__ == "__main__":
    small_controls()
    guaranteed_controls()
    timed_comparison()
    capacity_check()
