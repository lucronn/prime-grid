"""Modular zero products and extraction of order data from short column samples."""
from math import gcd
from random import Random

from flint import fmpz, fmpz_mod_ctx, fmpz_mod_mat, fmpz_mod_poly_ctx

from principal_train import modular_rank


def verify(n, a, base=None):
    """No factorization or division in the coefficient ring is needed."""
    d = len(a)
    if base is None:
        base = d
    if base < 4 or d & (d-1) or d % base or not (1 < n < base**3//2) or (n-1) % (base*base):
        return False
    if gcd(n, *a) != 1:
        return False
    poly = fmpz_mod_poly_ctx(n)
    conjugate = poly([c*(-1)**i for i, c in enumerate(a)])
    return (poly(a)*conjugate) % (poly.gen()**d+1) == 0


def extract(p, columns, limit):
    """Recover the common monic recurrence from exactly 2*limit columns over F_p."""
    assert len(columns) == 2*limit
    rows = []
    for seq in zip(*columns):
        rows.extend(seq[j:j+limit+1] for j in range(limit))
    matrix, degree = fmpz_mod_mat(rows, fmpz_mod_ctx(p)).rref()
    assert 0 < degree <= limit
    assert all(matrix[i, i] == 1 for i in range(degree))
    return [-int(matrix[i, degree]) % p for i in range(degree)]+[1]


def samples(a, u, limit):
    v = len(a)//u
    return [[(-1)**(j//v)*a[i+u*(j % v)] for i in range(u)] for j in range(2*limit)]


def negative_shift(a, shift, p):
    return [(-c) % p for c in a[len(a)-shift:]] + a[:len(a)-shift]


def active_example(p, d, g, c, e, odd_powers=(1, 3, 5, 7), base=None):
    """Two cubics through each of four antipode-free choices of zeros."""
    poly = fmpz_mod_poly_ctx(p)
    x = poly.gen()
    v = d//4
    rho = pow(g, (p-1)//(2*d), p)
    assert pow(rho, d, p) == p-1
    omega = pow(rho, 2*v, p)
    roots = [pow(rho, j, p) for j in odd_powers]
    first = (x-roots[0])*(x-omega*roots[0])*(1+c*x)
    second = (x-roots[1])*(x-omega*roots[1])*(1+e*x)
    coeffs = [0]*d
    annihilator = poly([1])
    for root in roots:
        f = int(second(root))*first-int(first(root))*second
        assert f != 0 and f(root) == 0 and f(omega*root) == 0
        y = pow(root, 4, p)
        rate = pow(y, -1, p)
        annihilator *= x-rate
        for j in range(v):
            weight = pow(rate, j, p)
            for i in range(4):
                coeffs[4*j+i] = (coeffs[4*j+i]+weight*int(f[i])) % p
    assert verify(p, coeffs, base) and modular_rank(coeffs, 4, p) == 2
    recurrence = poly(extract(p, samples(coeffs, 4, 4), 4))
    assert recurrence == annihilator and pow(x, v, recurrence) == poly([-1])
    print("four frequencies", p, d, coeffs[:8], "annihilator", recurrence)
    return coeffs


def random_examples():
    p, d, u = 12289, 64, 8
    poly = fmpz_mod_poly_ctx(p)
    x = poly.gen()
    v = d//u
    rho = pow(11, (p-1)//(2*d), p)
    assert pow(rho, d, p) == p-1
    rng = Random(332192807)
    counts = {}
    for k in range(1, 5):
        for _ in range(20):
            # At most one member of each antipodal pair may be present.
            slots = rng.sample(range(v), k)
            a = [0]*d
            expected = poly([1])
            for slot in slots:
                root = pow(rho, 2*slot+1, p)
                expected *= x-pow(root, -u, p)
                for j in rng.sample(range(u//2), rng.randint(1, u//2)):
                    sign = rng.choice([-1, 1])
                    freq = sign*root*pow(rho, 2*v*j, p) % p
                    weight = rng.randrange(1, p)
                    rate = pow(freq, -1, p)
                    for i in range(d):
                        a[i] = (a[i]+weight) % p
                        weight = weight*rate % p
            a = negative_shift(a, rng.randrange(d), p)
            assert verify(p, a)
            r = modular_rank(a, u, p)
            counts[r] = counts.get(r, 0)+1
            assert u <= 2**(r-1) or k <= r*2**(r-1)
            actual = poly(extract(p, samples(a, u, 4), 4))
            assert actual == expected and pow(x, v, actual) == poly([-1])
            if k % 2:
                assert pow(int(actual[0]), v, p) == p-1
    print("sampled ranks", counts)


def full_comparison():
    totals = [0, 0]
    for d in (8, 16, 32, 64):
        for h in range(1, d//2):
            n = h*d*d+1
            a = next(i for i in range(2, n) if fmpz(i).jacobi(n) != 1)
            w = pow(a, (n-1)//(2*d), n)
            # A(X) = sum (wX)^j. Digit factors use w, w^2, w^4, ...
            values = [pow(w, j, n) for j in range(d)]
            hit = verify(n, values)
            assert hit == (pow(w, d, n) == n-1) == bool(fmpz(n).is_prime())
            if hit:
                assert all(modular_rank(values, 1 << j, n) == 1
                           for j in range(1, d.bit_length()-1))
            totals[int(hit)] += 1
    print("rank-one tests, rejected and accepted", totals)


if __name__ == "__main__":
    full_comparison()
    active_example(257, 16, 3, 97, 12)
    active_example(769, 16, 11, 228, 347)
    active_example(12289, 64, 11, 2529, 12222)
    random_examples()
