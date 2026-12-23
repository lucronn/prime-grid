"""Independent affine checks for the one-seed Eisenstein addition-depth bound."""
from math import isqrt
from time import process_time

from flint import arb, ctx, fmpz
from gmpy2 import invert, mpz

from grid_order_new import M, arms, check, ladder, witness


class Affine:
    """Represent the ordinate as y times sqrt(d), with d fixed by the seed."""

    def __init__(self, n, c, x):
        self.n = mpz(n)
        self.seed = mpz(x), mpz(1)
        self.d = (mpz(x)**3+c) % self.n
        assert self.d

    def add(self, first, second):
        if first is None or second is None:
            return first or second
        p = self.n
        x, y = first
        u, v = second
        if x == u:
            if (y+v) % p == 0:
                return None
            slope = 3*x*x*invert(2*self.d*y, p) % p
        else:
            slope = (y-v)*invert(x-u, p) % p
        z = (self.d*slope*slope-x-u) % p
        return z, (slope*(x-z)-y) % p

    def mul(self, point, scalar):
        result = None
        while scalar:
            if scalar & 1:
                result = self.add(point, result)
            scalar >>= 1
            if scalar:
                point = self.add(point, point)
        return result

    def difference(self, point, omega):
        """Apply 1-omega."""
        x, y = point
        return self.add(point, (x*omega % self.n, -y % self.n))


def local_check():
    # Include nonrational points and repeated crossings of infinity.
    total = infinite = zero = nonsquare = 0
    for p in (7, 13, 19, 31, 37, 43):
        for c in range(1, 7):
            for x in range(1, p):
                if (x**3+c) % p == 0:
                    continue
                curve = Affine(p, c, x)
                negative = pow(curve.d, (p-1)//2, p) == p-1
                point = None
                for i in range(1, 2*(p+2+isqrt(4*p))):
                    point = curve.add(point, curve.seed)
                    a, b = ladder(p, c, x, i)
                    assert a or b
                    if point is None:
                        assert b == 0
                        infinite += 1
                    else:
                        assert b and (a-b*point[0]) % p == 0
                        zero += point[0] == 0
                    total += 1
                    nonsquare += negative
    assert (total, infinite, zero, nonsquare) == (73665, 6759, 2619, 35130)
    print("Abscissas, infinities, zero abscissas, nonsquare seeds", total, infinite, zero, nonsquare)


def prime_check(n, c, x, w, order, u, v, supplied):
    curve = Affine(n, c, x)
    seed = curve.seed
    omega = w*w % n
    scale = w//order
    assert scale*order == w
    assert curve.mul(seed, w) is None
    assert all(curve.mul(seed, w//p) for p in (u, v))
    point = curve.mul(seed, scale)
    assert point[0] == supplied
    assert check(n, c, supplied, order, u, v)
    for q in (point, curve.difference(point, omega)):
        assert curve.mul(q, order) is None
        assert all(curve.mul(q, order//p) for p in (u, v))

    # Both coefficients have complex absolute value below w/D.
    below = curve.mul(seed, scale-1)
    half = curve.mul(seed, scale//2)
    assert 3*(scale//2)**2 < scale**2
    for q in (below, curve.difference(half, omega)):
        assert curve.mul(q, order) is not None

    # Reach the nontrivial equality at the minimum parallel depth.
    a = curve.mul(seed, w//2)
    b = curve.add(a, seed)
    assert a[0] == b[0] and a[1] != b[1] and curve.add(a, b) is None
    assert curve.add(b, seed)[0] != a[0]


def reduced():
    for start, first_seed, sizes, expected in (
        (11, 1, (28, 10), (884, 29)),
        (2500, 2, (8, 8), (128, 6)),
    ):
        tested = prime = 0
        for m, size in zip((3, 9), sizes, strict=True):
            left, right = arms(start, size)
            for u in left:
                for v in right:
                    r = u*v
                    w, order, c = r**(2*m), r**((m+1)//2), 125*r
                    n = w*w-w+1
                    x = next(i for i in range(first_seed, 500) if fmpz(i**3+c).jacobi(n) == 1)
                    if fmpz(n).is_prime():
                        y = witness(n, c, x, m, u, v)
                        prime_check(n, c, x, w, order, u, v, y)
                        prime += 1
                    elif start == 2500:
                        y = witness(n, c, x, m, u, v)
                        assert not check(n, c, y, order, u, v)
                    tested += 1
        assert (tested, prime) == expected
        print("Start, labels, full-order seeds checked", start, tested, prime)


def depths():
    left, right = arms(70_000_000, 1)
    r = left[0]*right[0]
    log_r = arb(r).log()/arb(2).log()
    s = (M+1)//2
    producer = int(((2*M-s)*log_r).ceil().unique_fmpz())
    equality = int((2*M*log_r).ceil().unique_fmpz())-1
    assert (producer, equality) == (124_648_251, 166_197_702)
    print("First label, producer depth, abscissa equality depth", r, producer, equality)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.prec = 128
    ctx.threads = 1
    start_time = process_time()
    depths()
    reduced()
    local_check()
    print("CPU seconds", process_time()-start_time)

