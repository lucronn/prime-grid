"""Construct and verify signed real norm quotients and a relative Hilbert 90 lift."""
from time import process_time

from flint import ctx, fmpq_poly, fmpz, fmpz_mat

from grid_pell_six import value

X = fmpq_poly([0, 1])


class RealTower:
    """Use zeta coordinates for automorphisms and trace coordinates for resultants."""

    def __init__(self, m):
        self.order = 1 << m
        self.degree = self.order//4
        self.phi = X**(2*self.degree)+1
        self.traces = [fmpq_poly([2]), X]
        for _ in range(2, self.degree+1):
            self.traces.append(X*self.traces[-1]-self.traces[-2])

    def act(self, f, a):
        assert a % 2
        return f(X**(a % self.order) % self.phi) % self.phi

    def divide(self, f, g):
        d, inverse, _ = g.xgcd(self.phi)
        assert d == 1
        return f*inverse % self.phi

    def partial(self, f, length):
        result = fmpq_poly([1])
        for _ in range(length):
            result = result*f % self.phi
            f = self.act(f, 5)
        return result

    def norm(self, f):
        assert self.act(f, -1) == f
        result = self.partial(f, self.degree)
        assert result.is_constant()
        polynomial = sum((self.traces[k]*f[k] for k in range(1, self.degree)),
                         fmpq_poly([f[0]]))
        assert self.traces[-1].resultant(polynomial) == result[0]
        return result[0]

    def vector(self, row):
        return (row[0]+sum(row[k]*(X**k+X**(self.order-k))
                           for k in range(1, self.degree))) % self.phi

    def relative(self, gamma, n):
        tau = self.order//2+1
        assert self.act(gamma, -1) == gamma
        assert gamma*self.act(gamma, tau) % self.phi == n
        alpha = 1+self.divide(gamma, self.act(gamma, 5))
        c = self.divide(self.partial(alpha, self.degree//2), gamma)
        assert c.is_constant() and c[0]
        assert self.norm(alpha) == n*c[0]**2
        return alpha, c[0]


def lattice_check(field, p, base, row):
    """The displayed vectors belong to the residue lattices used for discovery."""
    d = field.degree
    assert (p-1) % field.order == 0
    root = pow(base, (p-1)//field.order, p)
    assert pow(root, field.order//2, p) == p-1
    basis = fmpz_mat(d, d)
    basis[0, 0] = p
    for k in range(1, d):
        basis[k, 0] = -((pow(root, k, p)+pow(root, -k, p)) % p)
        basis[k, k] = 1
    assert (row[0]-sum(row[k]*basis[k, 0] for k in range(1, d))) % p == 0
    reduced = basis.lll().tolist()
    multiples = [field.norm(field.vector(r)) for r in reduced]
    assert all(v % p == 0 for v in map(int, multiples))
    print("Input, primitive root, displayed row recovered, smallest absolute norm ratio",
          p, root, row in reduced, min(abs(int(v))//p for v in multiples))


def pell():
    field = RealTower(7)
    p = value(161 << 4)
    a = [1, 0, -1, -1, 0, 0, -2, 4, -1, 1, 3, -2, 2, 1, -3, 2,
         1, 3, 0, -3, 0, -2, -1, -1, -4, 0, 1, 1, -1, 2, -2, 1]
    b = [0]*32
    b[2], b[4], b[14], b[15] = -1, 1, 1, 1
    lattice_check(field, p, 5, a)
    lattice_check(field, 257, 3, b)
    numerator = field.vector(a)
    denominator = field.vector(b)
    trace = field.vector([0, 1]+[0]*30)
    assert field.norm(numerator) == 257*p
    assert field.norm(denominator) == 2*257 and field.norm(trace) == 2
    witness = field.divide(numerator*trace, denominator)
    assert field.norm(witness) == p
    counts = {}
    for k in range(field.degree):
        rotated = field.act(denominator, pow(5, k, field.order))
        quotient = field.divide(numerator*trace, rotated)
        assert field.norm(quotient) == p
        q = int(quotient.denom())
        counts[q] = counts.get(q, 0)+1
    assert counts == {1: 1, 257: 31}
    print("Exact Pell ratio, coefficient denominators, original denominator",
          p, counts, witness.denom())
    assert fmpz(p).is_prime()
    gamma = field.partial(witness, field.degree//2)
    field.relative(gamma, p)


def jacobi():
    """Small prime controls with supplied primitive generators."""
    cases = [(4, 17, 3), (4, 97, 5), (5, 97, 5), (5, 193, 5),
             (5, 257, 3), (6, 193, 5), (6, 257, 3), (7, 257, 3)]
    for m, p, generator in cases:
        field = RealTower(m)
        d = field.degree
        powers = [pow(generator, j, p) for j in range(p-1)]
        assert len(set(powers)) == p-1 and fmpz(p).is_prime()
        weights = [int(fmpz(1-v).jacobi(p)) for v in powers]
        j_sum = sum(w*X**(k % field.order) for k, w in enumerate(weights)) % field.phi
        quartic = sum(w*X**(d*(k % 4)) for k, w in enumerate(weights)) % field.phi
        a, b = quartic[0], quartic[d]
        assert a*a+b*b == p
        conjugate = field.act(j_sum, -1)
        assert field.act(j_sum, 2*d+1) == conjugate
        real = (j_sum+conjugate)/2
        imag = -(j_sum-real)*X**d % field.phi
        assert (real**2+imag**2) % field.phi == p
        if real == -a:
            a = -a
        gamma = field.divide(real*a+p+imag*b, real+a)
        alpha, c = field.relative(gamma, p)
        if (m, p) == (4, 97):
            # A lower-level element of norm -4/97 removes the square exactly.
            sqrt2 = (X**2+X**14) % field.phi
            correction = field.divide(fmpq_poly([2]), 1+7*sqrt2)
            assert 97*c == -4
            assert field.norm(field.divide(alpha, correction)) == p
        if (m, p) == (5, 257):
            # In the lower real quartic field, 1-5T2+4T4+4T6 has norm -641.
            element = field.vector([1, 0, -5, 0, 4, 0, 4, 0])
            correction = field.divide(fmpq_poly([2]), element)
            assert 641*c == -16
            assert field.norm(field.divide(alpha, correction)) == p
        print("Conic, m, p, rational correction", m, p, c)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    pell()
    jacobi()
    print("CPU seconds", round(process_time()-start, 3))
