"""Independent finite-field checks for the paired square product bounds."""

from itertools import product
from random import Random


def mul(u, v, p):
    x, y = u
    a, b = v
    return ((x*a-y*b) % p, (x*b+y*a) % p)


def conj(u, p):
    return (u[0], -u[1] % p)


def norm(u, p):
    return (u[0]**2+u[1]**2) % p


def rank(rows, p):
    """Eliminate in the base field without using the quadratic-extension rank rule."""
    basis = {}
    for row in rows:
        for j in range(len(row)):
            if not row[j]:
                continue
            if j not in basis:
                inv = pow(row[j], -1, p)
                basis[j] = [inv*x % p for x in row]
                break
            row = [(x-row[j]*y) % p for x, y in zip(row, basis[j])]
    return len(basis)


def block(z, p):
    # Re(z(x+i y)^2) has entries x^2, xy/2, y^2 in this convention.
    x, y = z
    return [[x, -y % p], [-y % p, -x % p]]


def projected_rank(left, mixed, right, p):
    a, b, c = (block(z, p) for z in (left, mixed, right))
    return rank([a[0]+b[0], a[1]+b[1], b[0]+c[0], b[1]+c[1]], p)


def projections(p):
    """Enumerate every projective scalar output with nonzero first coefficient."""
    field = list(product(range(p), repeat=2))
    directions = [(1, n) for n in range(p)]+[(0, 1)]
    unit = [z for z in field if norm(z, p) == 1]
    assert len(unit) == p+1
    split_count = rank_two = wrong_sign = 0
    # For a nonzero mixed projection alone the rank is always four.
    for beta in directions:
        assert projected_rank((0, 0), beta, (0, 0), p) == 4
    for q in unit:
        split_directions = set()
        for alpha in directions:
            # Test splitting by a projective zero, independently of the discriminant.
            split = any(mul(alpha, mul(z, z, p), p)[0] == 0 for z in directions)
            assert split == (pow(norm(alpha, p), (p-1)//2, p) == 1)
            ordinary = mul(alpha, (-q[0], -q[1]), p)
            reflected = conj(mul(alpha, q, p), p)
            for beta in field:
                beta2 = mul(beta, beta, p)
                actual = projected_rank(alpha, beta, ordinary, p)
                assert actual == (2 if beta2 == mul(alpha, ordinary, p) else 4)
                rank_two += actual == 2
                wrong_sign += (actual == 2) != (beta2 == mul(alpha, mul(alpha, q, p), p))
                reflected_rank = projected_rank(alpha, beta, reflected, p)
                target = mul((norm(alpha, p), 0), conj(q, p), p)
                assert reflected_rank == (2 if beta2 == target else 4)
                if reflected_rank == 2 and split:
                    split_count += 1
                    # A decomposable projection forces beta into a single real line.
                    x, y = beta
                    split_directions.add(y*pow(x, -1, p) % p if x else None)
        assert len(split_directions) == 1
    assert rank_two == 2*(p+1)**2 and split_count == (p+1)**2
    assert wrong_sign == 2*rank_two
    print("p, projection matrices, rank-two ordinary, split reflected, wrong sign",
          p, 2*len(unit)*len(directions)*len(field)+len(directions),
          rank_two, split_count, wrong_sign)


def phase_row():
    """Compare the nine gate construction to a direct Gaussian expansion."""
    p = 8191
    rng = Random(20261221613)
    phases = set()
    for t in range(512):
        inv = pow(1+t*t, -1, p)
        q = ((1-t*t)*inv % p, 2*t*inv % p)
        assert norm(q, p) == 1
        phases.add(q)
        c, d = ((1+q[0])*pow(4, -1, p) % p, q[1]*pow(4, -1, p) % p)
        x, y, u, v = (rng.randrange(p) for _ in range(4))
        a, b = (x-u, y-v), (x+u, y+v)
        # Three two-product squares followed by the three-product correction.
        l = ((x+y)*(x-y), 2*x*y)
        r = ((u+v)*(u-v), 2*u*v)
        real = (a[0]+a[1])*(a[0]-a[1])
        imag = 2*a[0]*a[1]
        common = d*(real+imag)
        delta = ((c+d)*real-common, (c-d)*imag+common)
        f = tuple(2*(l[j]+r[j]-2*delta[j]) % p for j in (0, 1))
        g = tuple(2*(l[j]-r[j]) % p for j in (0, 1))
        b2 = mul(b, b, p)
        qa2 = mul(q, mul(a, a, p), p)
        assert f == tuple((s-twisted) % p for s, twisted in zip(b2, qa2))
        assert g == tuple(2*z % p for z in mul(a, b, p))
    assert len(phases) == 512
    print("Paired outputs at distinct phases", len(phases))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    projections(7)
    projections(11)
    phase_row()
