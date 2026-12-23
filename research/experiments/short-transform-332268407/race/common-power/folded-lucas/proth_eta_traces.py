"""Check products of two dyadic Fourier frequencies against a shorter inverse graph."""

from itertools import product
from random import Random

from flint import fmpz
from proth_eta import EXPONENT
from proth_eta_moments import PRIME


def certify_orbits(m, p, d):
    assert p % (2 << d) == 1+(1 << d)
    assert m >= 2*d+2
    w = 1 << m
    small = 1 << d
    scale = w//small
    assert fmpz(p).is_prime()
    assert pow(p, scale, w) == 1 and pow(p, scale//2, w) != 1
    targets = set(range(1, w, 8))
    for u in range(1, small//2, 2):
        z = u*u % w
        orbit = {z*pow(p, 2*i, w) % w for i in range(scale//2)}
        assert len(orbit) == scale//2
        assert orbit <= targets
        targets.difference_update(orbit)
    assert not targets


def phase_table(w, inverse, z, scale, xi, p):
    """Collect K(1,z) by exponent residue using zeta^scale = xi."""
    result = [0]*scale
    for a, b in inverse:
        v = (a+z*b) % w
        result[v % scale] += pow(xi, v//scale, p)
    return [x % p for x in result]


def orbit_response(m, p, d, xi):
    w = 1 << m
    small = 1 << d
    scale = w//small
    assert pow(xi, small//2, p) == p-1
    inverse = [(a, pow(a, -1, w)) for a in range(1, w, 2)]
    tables = [phase_table(w, inverse, z, scale, xi, p) for z in range(1, w, 2)]
    count = 0
    assert all(any(row) == (i % 4 == 0) for i, row in enumerate(tables))
    for c in range(1, w, 2):
        total = 0
        for u in range(1, small//2, 2):
            z = u*u % w
            left = tables[z//2]
            right = tables[(z*c % w)//2]
            # Constant coefficient of the product in F_p[X]/(X^scale-xi).
            constant = left[0]*right[0]+xi*sum(left[j]*right[-j] for j in range(1, scale))
            observed = (scale//2)*constant*pow(w*w, -1, p) % p
            target = 0
            if (c-1) % scale == 0:
                h = (c-1)//scale
                target = (pow(xi, u*h, p)+pow(xi, -u*h, p))*pow(small, -1, p) % p
            assert observed == target
            total += observed
            count += 1
        expected = int(c == 1)-int((c-1) % (w//2) == 0)*pow(2, -1, p)
        assert (total-expected) % p == 0
    print("Depth, primitive products, orbit response checks", m, w//8, count)


def direct_frequencies(m, p, root):
    """Use the original double frequency sum with no trace or extension."""
    w = 1 << m
    assert pow(root, w//2, p) == p-1
    inverse = [(a, pow(a, -1, w)) for a in range(1, w, 2)]
    waves = [pow(root, j, p) for j in range(w)]
    kernels = {z: sum(waves[(a+z*b) % w] for a, b in inverse) % p
               for z, _ in inverse}
    rng = Random(m)
    checks = 0
    for small in (4, 8):
        scale = w//small
        xi = pow(root, scale, p)
        for _ in range(5):
            f = {a: rng.randrange(p) for a, _ in inverse}
            g = {b: rng.randrange(p) for _, b in inverse}
            left = {k: sum(f[a]*waves[-k*a % w] for a in f) % p for k, _ in inverse}
            right = {l: sum(g[b]*waves[-l*b % w] for b in g) % p for l, _ in inverse}
            for u in range(1, small//2, 2):
                observed = sum(left[k]*right[l]*kernels[k*l % w]
                               for k, l in product(left, right) if (k*l-u*u) % (2*small) == 0)
                expected = 0
                for a, b in product(f, g):
                    h, remainder = divmod(a*b-1, scale)
                    if remainder == 0:
                        expected += f[a]*g[b]*(pow(xi, u*h, p)+pow(xi, -u*h, p))
                assert (observed*small-expected*w*w) % p == 0
                checks += 1
    print("Direct frequency comparisons", checks)


if __name__ == "__main__":
    assert PRIME-1 == 33 << 21
    assert EXPONENT >= 44
    assert EXPONENT-21 > 166_096_418
    assert EXPONENT+28-50 < EXPONENT-21
    assert 2*EXPONENT-4-(EXPONENT-21) == 332_192_824
    direct_frequencies(8, 257, 3)
    for m in (11, 12):
        certify_orbits(m, 17, 4)
        orbit_response(m, 17, 4, 3)
