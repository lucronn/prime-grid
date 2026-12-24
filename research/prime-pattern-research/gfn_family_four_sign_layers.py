"""Support checks for rotated character words at an early signed checkpoint."""

from math import gcd, isqrt

from flint import arb, ctx, fmpz
import numpy as np

from gfn_family_four_paired_power import components, SIGNS
from gfn_family_four_sign_octants import jacobi
from gfn_family_four_sign_rows import equal, raised
from gfn_family_orbit_bound import prime


MENUS = ((1, 2, 4, 8), (1, 2, 3))


def size(order, powers):
    """Count independent signs and degree units before substituting t^(2^v)."""
    assert order >= 2 and order & (order-1) == 0
    assert all(e > 0 and (e % 2 or e//2 in powers) for e in powers)
    multiplicities = [order if e % 2 else order//2 for e in powers]
    return sum(multiplicities), sum(e*n for e, n in zip(powers, multiplicities))


def target():
    ctx.prec = 128
    lower = int((99_999_999*arb(10).log()/(2*arb(2).log())).floor().unique_fmpz())
    assert lower == 166_096_403
    order = 1 << 25
    for valuation, layers in ((71_303_192, 4), (2_097_185, 8)):
        for depth in (layers, layers+1):
            powers = tuple(1 << j for j in range(depth))
            bits, weight = size(order, powers)
            assert bits == (depth+1)*order//2 and weight == order << (depth-1)
            spare = lower-bits-valuation-(weight-1).bit_length()
            assert (spare > 0) == (depth == layers)
            print("v, layers, bits, degree multiplier, spare", valuation, depth,
                  bits, weight, spare)
    assert size(order, MENUS[1]) == (83_886_080, 5*order)


def check_folds(rows):
    for e, signs in rows.items():
        if e % 2 == 0:
            left, right = np.split(rows[e//2], 2)
            assert np.array_equal(signs[::2], left*right)


def field_panel(p):
    """Enumerate b by projection, independently enumerate z by powering."""
    assert prime(p)
    dyadic = (p-1) & -(p-1)
    h = (p-1)//dyadic
    epsilon = jacobi(3, p)
    projection = pow(3, h, p)
    bases = np.array([b for b in range(1, p) if pow(b, h, p) == projection])
    assert len(bases) == h
    z = epsilon*bases**(dyadic//2) % p
    residues = np.arange(1, p, dtype=np.int64)
    squares = residues**2 % p
    powers = squares if dyadic == 2 else squares**2 % p
    image, multiplicity = np.unique(powers, return_counts=True)
    assert dyadic in (2, 4) and np.array_equal(np.sort(z), image)
    assert np.all(multiplicity == dyadic)
    assert pow(int(z[0]), h, p) == 1 and pow(-int(z[0]), h, p) == p-1
    chars = np.full(p, -1, dtype=np.int8)
    chars[squares] = 1
    chars[0] = 0
    assert np.all(chars[bases] == epsilon)
    root = next(w for w in range(2, p) if pow(w, dyadic//2, p) == p-1)
    roots = [pow(root, a, p) for a in range(dyadic)]
    states = {1: z}
    for e in (2, 3, 4, 8):
        states[e] = states[e//2]*states[e-e//2] % p
    rows = {e: np.array([chars[(state-r) % p] for r in roots])
            for e, state in states.items()}
    check_folds(rows)
    for col in range(0, len(bases), h//100):
        for e, row in rows.items():
            expected = pow(epsilon, e)*pow(int(bases[col]), e*dyadic//2, p)
            assert [jacobi(expected-r, p) for r in roots] == row[:, col].tolist()

    for menu in MENUS:
        bits, weight = size(dyadic, menu)
        degree = weight*dyadic
        word = np.zeros(h, dtype=np.int64)
        valid = np.ones(h, dtype=bool)
        for e in menu:
            valid &= np.all(rows[e] != 0, axis=0)
            independent = rows[e] if e % 2 else rows[e][1::2]
            for signs in independent:
                word = 2*word+(signs < 0)
        counts = np.bincount(word[valid], minlength=1 << bits)
        assert len(counts) == 1 << bits and counts.min() > 0
        assert np.count_nonzero(~valid) == (gcd(h, 3) if 3 in menu else 1)
        # Compare t counts using the exact average-degree Weil bound.
        scale = 1 << bits
        error = max(abs(int(n)*dyadic*scale-p) for n in counts)
        allowance = isqrt(p*(degree*scale//2)**2)+(degree+1)*scale
        assert error <= allowance
        positive = p > allowance
        assert positive == (dyadic == 2)
        print("p, epsilon, order, powers, cells, min, max, zeros, certified",
              p, epsilon, dyadic, menu, len(counts), counts.min(), counts.max(),
              h-int(counts.sum()), positive)


def quotient_panels():
    """Test both orientations and the three prior noncyclic reductions."""
    cases = [(x, y, 8, sign) for x in range(2, 17, 2)
             for y in range(1, 7) for sign in SIGNS]
    # (14, 6, 8, +1) is already in the rectangle.
    cases += [(22, 9, 8, -1), (48, 2, 16, 1)]
    # Add known positive-character controls, one noncyclic and one prime.
    cases += [(24, 9, 8, -1), (30, 3, 8, -1)]
    counts = {-1: 0, 1: 0}
    noncyclic = zeros = total = 0
    for x, y, m, sign in cases:
        generator = components(x, y, m)[SIGNS.index(sign)]
        u, w, p = generator
        g = gcd(u, w)
        noncyclic += g > 1
        if g > 1:
            assert prime(g)
            local = next(i for i in range(g) if i*i % g == 2)
        norm = p//(g*g)
        s = -(u//g)*pow(w//g, -1, norm) % norm
        assert (s*s-2) % norm == 0

        def symbol(c, d):
            return jacobi(c*c-2*d*d, g)*jacobi(c+d*s, norm)

        epsilon = 1 if p % 3 == 1 else -1
        assert symbol(3, 0) == epsilon == jacobi(3, p)
        z = epsilon*pow(3, ((p-1) & -(p-1))//2, p) % p
        order = 8*m
        assert equal(raised((x, y), order//2, p), (-1, 0), generator)
        roots = [raised((x, y), a, p) for a in range(order)]
        is_prime = bool(fmpz(p).is_prime())
        if is_prime:
            counts[epsilon] += 1
            assert g == 1 and pow(x+y*s, order//2, p) == p-1
        rows = {}
        for e in (1, 2, 3, 4, 8):
            state = pow(z, e, p)
            row = []
            for a, (c, d) in enumerate(roots):
                value = symbol(state-c, -d)
                assert value == symbol(state-c+u, -d+w)
                if g > 1:
                    paired = jacobi(state-c-d*local, g)*jacobi(state-c+d*local, g)
                    assert value == paired*jacobi(state-c-d*s, norm)
                if is_prime:
                    q = state-pow(x+y*s, a, p)
                    assert value % p == pow(q, (p-1)//2, p)
                zeros += value == 0
                total += 1
                row.append(value)
            rows[e] = np.array(row)
        check_folds(rows)
    assert min(counts.values()) > 0 and noncyclic >= 3
    print("Signed inputs, prime signs, noncyclic, evaluations, zeros",
          len(cases), counts, noncyclic, total, zeros)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with checks enabled")
    target()
    for field in (300007, 300299, 200117, 200029):
        field_panel(field)
    quotient_panels()
