"""Oriented symbols and ray-class precision on the Pell sextic."""

from itertools import combinations, product
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly

from grid_pell_six import FIRST, LIMIT, S, WIDTH, forms, primes_through, scan, value


def signs():
    poly = fmpz_poly([21296, 0, 0, 0, -44, 0, 1])
    assert poly.discriminant() == -(2**26)*11**17
    assert (4/arb.pi())**3*720*arb(21296).sqrt()/6**6 < 5
    assert all((x**3-2*x*x+2) % 3 for x in range(3))
    count = primes = 0
    for s in (4, 8, 12, 16):
        for i in range(256):
            b = (1+10*i) << s
            n = value(b)
            a = 22*b*b
            w = pow(a, -1, n)
            delta = 22*b*(2*a-1)*(a+1) % n
            half = pow(2, -1, n)
            center = (2-w)*half
            offset = delta*pow(3*w*w-4*w, -1, n)
            cubic = [w, (center+offset) % n, (center-offset) % n]
            roots = [d*(r*r-2) % n for d in (delta, -delta) for r in cubic]
            assert b*roots[0] % n == 1
            assert len(set(roots)) == 6
            assert all(poly(x) % n == 0 for x in roots)
            differences = [x-y for x, y in combinations(roots, 2)]
            assert all(fmpz(x).jacobi(n) == 1 for x in roots+differences)
            pair = [fmpz((3+d)*half % n).jacobi(n) for d in (delta, -delta)]
            assert pair == [-1, 1]
            primes += int(fmpz(n).is_prime())
            count += 1
    print("Labels, primes, root/difference signs, oriented signs at five",
          count, primes, 21*count, 2*count)


def local_two(d):
    """Exhaust the dyadic residue ring at the first detectable level."""
    m = 1 << (d+1)
    order = 1 << d
    one = (1, 0, 0, 0, 0, 0)

    def mul(x, y):
        # Basis 1,w,w²,theta,theta*w,theta*w² where theta²=theta-3.
        terms = [[0]*5 for _ in range(3)]
        for i, a in enumerate(x):
            for j, b in enumerate(y):
                terms[i//3+j//3][i%3+j%3] += a*b
        for i in range(5):
            terms[0][i] -= 3*terms[2][i]
            terms[1][i] += terms[2][i]
        result = []
        for line in terms[:2]:
            for i in (4, 3):
                line[i-1] += 2*line[i]
                line[i-3] -= 2*line[i]
            result.extend(c % m for c in line[:3])
        return tuple(result)

    def dyadic(x, depth):
        for _ in range(depth):
            x = mul(x, x)
        return x

    def powers(x):
        vals = [one]
        for _ in range(order-1):
            vals.append(mul(vals[-1], x))
        return vals

    rho = (1, -1, 0, 0, 0, 0)
    other = tuple(c*pow(11, -1, m) % m for c in (3, 5, -2, -6, 1, 4))
    for x in (rho, other):
        square = mul(x, x)
        cube = mul(x, square)
        assert all((a-b-c-e) % m == 0 for a, b, c, e in zip(cube, square, x, one))
    powers_local = {dyadic(x, d) for x in product(range(2), repeat=6) if x[0] or x[3]}
    lam = (2, 0, -1, -4, 0, 2)
    target = tuple((a-order*b) % m for a, b in zip(one, lam))
    lift = tuple((a-2*b) % m for a, b in zip(one, lam))
    assert dyadic(lift, d-1) == target
    # Inverse global units run through the same subgroup modulo local powers.
    for x, y in product(powers(rho), powers(other)):
        probe = mul(target, mul(x, y))
        assert probe not in powers_local
        assert tuple(-v % m for v in probe) not in powers_local
    print("Dyadic depth, unit power residues and global exponents",
          d, len(powers_local), 2*order**2)


def ray_coordinates():
    # The norms in K have the same reduction at five. The full residue
    # in this coset distinguishes precisely the five-primary ray classes.
    for a in (1, 2, 3):
        mod = 5**(a+1)
        profiles = set()
        for i in range(2*5**a):
            b = pow(2, S, mod)*(FIRST+10*i) % mod
            real = (1-44*b*b) % mod
            imag = (2*b*(1-22*b*b)) % mod
            profiles.add((real, imag))
        assert len(profiles) == 5**a
        mod = 11**a
        profiles = set()
        for i in range(2*mod):
            b = pow(2, S, mod)*(FIRST+10*i) % mod
            real = (1-44*b*b) % mod
            imag = (2*b*(1-22*b*b)) % mod
            profiles.add(imag*pow(real, -1, mod) % mod)
        assert len(profiles) == mod
        print("Exponent, five profiles, eleven profiles", a, 5**a, mod)


def target():
    flags = scan(primes_through(LIMIT), forms(), S, FIRST, WIDTH, LIMIT)
    assert flags.count(1) == 9_191_709
    for period in (1, 55, 440):
        occupancies = [flags[i::period].count(1) for i in range(period)]
        assert min(occupancies) > 0
        print("Profile count, least and most survivors",
              period, min(occupancies), max(occupancies))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    signs()
    for d in (3, 4, 5):
        local_two(d)
    ray_coordinates()
    target()
    print("CPU seconds", round(process_time()-start, 3))
