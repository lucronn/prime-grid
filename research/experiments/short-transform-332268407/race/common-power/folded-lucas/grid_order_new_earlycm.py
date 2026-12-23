"""Test affine CM division signs before producing a full primality witness."""
from collections import Counter
from math import gcd
from time import process_time

from flint import ctx, fmpz, fmpz_mod_poly_ctx, fmpz_poly

from grid_order_new import arms
from grid_order_new_depth import Affine


def kernel(x, c, omega, k, n):
    """Monic polynomial of the nonzero kernel abscissas of k−omega."""
    if k == 1:
        return x
    if k == 2:
        return x**3 - (8 + 12*omega)*pow(7, -1, n)*c
    assert k == 3
    # Solve x(3P) = omega*x(P), discarding the 3+omega component.
    conjugate = (-1-omega) % n
    opposite = kernel(x, c, conjugate, 2, n)
    raw = ((1-9*omega)*x**9 + (-96-72*omega)*c*x**6
           + (48-144*omega)*c*c*x**3 + 64*c**3)
    remnant, remainder = divmod(raw, opposite)
    assert not remainder
    return remnant*pow(1-9*omega, -1, n)


def isogeny(x, c, omega, k, n):
    """Vélu abscissa map for k−omega on y²=x³+c."""
    h = kernel(x, c, omega, k, n)
    degree = k*k+k+1
    assert 2*h.degree() == degree-1
    derivative = h.derivative()
    top = (degree*x*h**2 + 4*(x**3+c)*(derivative**2 - h*derivative.derivative())
           - 6*x**2*h*derivative)
    bottom = ((k-omega)**2 % n)*h**2
    assert top.degree() == degree and top.is_monic()
    return top, bottom


def check_image(n, c, omega, k, seed, top, bottom):
    curve = Affine(n, c, seed)
    direct = curve.add(curve.mul(curve.seed, k), (seed*omega % n, -1))
    u, v = int(top(seed)), int(bottom(seed))
    if direct is None:
        assert u and not v
    else:
        assert v and u == direct[0]*v % n


def jacobi_sign(poly, n):
    # Lift to an integer polynomial so the discriminant never needs
    # to invert a coefficient modulo a composite.
    representative = fmpz_poly([int(a) for a in poly.coeffs()])
    return int(representative.discriminant().jacobi(n))


def sample(n, c, step, sign):
    return next(step*j for j in range(1, 1025)
                if fmpz((step*j)**3+c).jacobi(n) == sign)


def controls():
    tally, profiles = Counter(), Counter()
    for m, size in ((3, 28), (9, 10)):
        us, vs = arms(11, size)
        for u in us:
            for v in vs:
                r = u*v
                c = 125*r
                w = r**(2*m)
                n = w*w-w+1
                assert gcd(n, 3*7*13) == 1
                prime = bool(fmpz(n).is_prime())
                tally["labels", prime] += 1
                x = fmpz_mod_poly_ctx(n).gen()
                seeds = [(sample(n, c, step, 1), 1) for step in (1, r)]
                seeds.append((sample(n, c, 1, -1), -1))
                profile = []
                # Reduce omega modulo (k−omega) or its conjugate.
                for k, conjugate in ((1, False), (2, False), (2, True),
                                     (3, False), (3, True)):
                    degree = k*k+k+1
                    omega = -w if conjugate else w-1
                    assert (omega*omega+omega+1) % n == 0
                    root = -1-k if conjugate else k
                    top, bottom = isogeny(x, c, omega, k, n)
                    expected = int(fmpz(1+root*w).jacobi(degree))
                    assert expected
                    for seed, sign in seeds:
                        if prime:
                            check_image(n, c, omega, k, seed, top, bottom)
                        actual = jacobi_sign(top-seed*bottom, n)
                        assert actual == int(fmpz(sign).jacobi(degree))*expected
                        tally["signs", sign, prime] += 1
                        tally["flips", sign] += (actual != expected)
                    profile.append(expected)
                profiles[tuple(profile), prime] += 1
    print("Cases, signs and changes relative to the positive seed", dict(tally))
    print("Profiles on primes and composites", dict(profiles))
    assert tally["labels", True] == 29 and tally["labels", False] == 855
    assert tally["flips", 1] == 0 and tally["flips", -1] == 3*884


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    ctx.threads = 1
    start = process_time()
    controls()
    print("CPU seconds", process_time()-start)
