"""Replay exact coincidences of finite orientation data on small Proth numbers."""

from itertools import product
from math import isqrt

from flint import fmpz, fmpz_mod_ctx


def proth_prime(k, m):
    n = 1 + (k << m)
    assert 0 < k < 1 << m
    # An even k simply contributes extra powers of 2 to n-1.
    assert pow(3, (n-1)//2, n) == n-1
    return n


def norm_pair(p, d):
    """Cornacchia for the two principal forms x²+d y², d=1,2."""
    r = int(fmpz_mod_ctx(p)(-d).sqrt())
    prev, x = p, min(r, p-r)
    while x*x > p:
        prev, x = x, prev % x
    y = isqrt((p-x*x)//d)
    assert x*x + d*y*y == p
    return x, y


def relative_pairs(q, r, d):
    x, y = norm_pair(q, d)
    u, v = norm_pair(r, d)
    return [(x*u - s*d*y*v, y*u + s*x*v) for s in (-1, 1)]


def phase(x, y, d, modulus):
    """Generator residue modulo the entire unit group, retaining orientation."""
    units = [(x, y), (-x, -y)]
    if d == 1:
        units.extend([(-y, x), (y, -x)])
    return min((a % modulus, b % modulus) for a, b in units)


def transcript(n, pairs, modulus, shifts, anchor):
    rows = []
    roots = []
    for signs in product((1, -1), repeat=2):
        phases = []
        oriented = []
        for d, (x, y), sign in zip((1, 2), pairs, signs):
            assert x*x + d*y*y == n
            # x + y sqrt(-d) vanishes on the chosen ideal.
            root = -x * pow(sign*y, -1, n) % n
            assert (root*root + d) % n == 0
            oriented.append(root)
            phases.append(phase(x, sign*y, d, modulus))
        z, w = oriented
        roots.append((z, w))
        tests = [z, w, z+w, 1+z+w]
        tests.extend(c+t for c in shifts for t in (z, w))
        if anchor is not None:
            tests.extend([anchor, anchor+z, anchor+w])
        characters = tuple(fmpz(t).jacobi(n) for t in tests)
        assert 0 not in characters
        rows.append((tuple(phases), characters))
    # The same simultaneous change of reference signs permutes all four rows.
    table = min(tuple(rows[i ^ j] for j in range(4)) for i in range(4))
    return table, set(roots)


def compare(k, m, q, r, prime_labels, modulus, shifts, fixed_k):
    n = 1 + (k << m)
    assert q*r == n and q != r and fmpz(q).is_prime() and fmpz(r).is_prime()

    def anchor(exponent):
        if fixed_k:
            v = 1 << ((exponent-1)//2)
            assert v % modulus == 0 and exponent % 4 == m % 4
            assert ((2*k*v)**2 + 2*k) % (1 + (k << exponent)) == 0
            return 2*k*v

    donors = {}
    for a, b in prime_labels:
        p = proth_prime(a, b)
        assert (a == k if fixed_k else b == m)
        assert p % (3 << min(m, b)) == n % (3 << min(m, b))
        pairs = [norm_pair(p, d) for d in (1, 2)]
        table, roots = transcript(p, pairs, modulus, shifts, anchor(b))
        assert len(roots) == 4
        donors[table] = (a, b)

    covered = set()
    matches = []
    for pairs in product(relative_pairs(q, r, 1), relative_pairs(q, r, 2)):
        table, roots = transcript(n, pairs, modulus, shifts, anchor(m))
        assert len(roots) == 4 and covered.isdisjoint(roots)
        covered.update(roots)
        matches.append(donors[table])
    assert len(covered) == 16 and set(matches) == set(prime_labels)
    print("Composite (k,m), global orbits, matching prime labels",
          (k, m), len(matches), sorted(matches))


def eight_forms():
    q, r = 87481, 27402377
    n = q*r
    assert fmpz(q).is_prime() and fmpz(r).is_prime() and n == 1 + (1143068 << 21)
    ds = (1, 2, 15, 7, 33, 39, 19, 17)
    shifts = (6, 15, 12, 17, 2, 10, 14, 13)
    choices = []
    for d, c in zip(ds, shifts):
        assert fmpz(c*c+d).jacobi(q) == fmpz(c*c+d).jacobi(r) == -1
        x = int(fmpz_mod_ctx(q)(-d).sqrt())
        y = int(fmpz_mod_ctx(r)(-d).sqrt())
        signatures = []
        for sign in (1, -1):
            root = x + q*((sign*y-x)*pow(q, -1, r) % r)
            assert (root*root + d) % n == 0
            assert fmpz(root).jacobi(n) == fmpz(-root).jacobi(n)
            bit = fmpz(c+root).jacobi(n)
            assert bit == fmpz(c-root).jacobi(n)
            signatures.append(bit)
        assert set(signatures) == {-1, 1}
        choices.append(signatures)
    assert len(set(product(*choices))) == 256
    print("Eight forms, distinct global-orbit character vectors", 256)


if __name__ == "__main__":
    compare(2519, 35, 2760673, 31351841, [(2519, 151)], 16, (1,), True)
    labels = [(k, 15) for k in (4736, 1775, 21905, 596)]
    compare(71, 15, 313, 7433, labels, 32, (1, 2, 3), False)
    eight_forms()
