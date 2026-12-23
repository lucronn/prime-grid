"""Check the aligned quartic, its bad primes, and the pure positive branch."""

from collections import Counter
from csv import DictReader
from hashlib import sha256
from time import process_time

from flint import ctx, fmpz, fmpz_poly, nmod_mat

from grid_sphere_tree import tree
from mersenne_grid_selection import GRID

CSV = GRID.with_name("Seven-step candidates.csv")
DIGEST = "85525ae2f91df262dde6be9c860a7f3266d87a08302fde65d7365f078e2273cb"
G = [[0, 0, 2], [1, -1, 0], [1, 3, 0]]


def advance(point):
    x, y, z = point
    return 2*z, x-y, x+3*y


def quartic(point, a, b):
    x, y, z = point
    c = x*x+3*y*y+z*z
    axis = x+y+z
    trace = z*a*a-2*(x-3*y)*a*b+(6*axis-7*z)*b*b
    return c*(a*a+7*b*b)**2-trace**2


def power(a, b, m):
    """Raise a + b sqrt(-7) to m. Inputs can also be polynomials."""
    left, right = 1, 0
    for _ in range(m):
        left, right = a*left-7*b*right, b*left+a*right
    return left, right


def coefficients(point):
    """Twice the coefficients of P in the basis 1, sqrt(-7)."""
    x, y, z = point
    return 7*z-3*(x+y+z), x-3*y


def check_orbit(point):
    current = point
    t, u = coefficients(point)
    for j in range(14):
        x, y, z = current
        assert coefficients(current) == (t, u)
        if j in (0, 1, 2, 7, 13):
            # Use (1 + sqrt(-7))^j to clear denominators in the quartic.
            a, b = power(1, 1, j)
            assert quartic(point, a, b) == (x*x+3*y*y) << (4*j)
        current = advance(current)
        t, u = (-3*t-7*u)//2, (t-3*u)//2


def residue(point, k, p):
    column = nmod_mat([[value] for value in point], p)
    x, y, _ = (nmod_mat(G, p)**k*column).entries()
    return (int(x)**2+3*int(y)**2) % p


def check_csv():
    assert sha256(CSV.read_bytes()).hexdigest() == DIGEST
    with CSV.open() as source:
        rows = list(DictReader(source))
    assert len(rows) == 1305
    auxiliary = {"source": Counter(), "M": Counter(), "axis": Counter()}
    modes = Counter()
    special = []
    for row in rows:
        p0, _, _, e, x, y, z, k, target, cutoff = map(int, row.values())
        assert k == 169513344 and target == e+2*k and cutoff == 1048575
        point = x, y, z
        c = 1 << e
        assert p0 == x*x+3*y*y == c-z*z and fmpz(p0).is_prime()
        check_orbit(point)
        axis = x+y+z
        m = 7*c-3*axis*axis
        t, u = coefficients(point)
        assert t*t+7*u*u == 4*m > 0
        odd_obstruction = False
        for name, value in (("source", p0), ("M", m), ("axis", abs(c-axis*axis))):
            factors = [(int(p), int(j)) for p, j in fmpz(value).factor()]
            if name == "M":
                odd_obstruction = any(j % 2 and p not in (2, 3, 7) for p, j in factors)
            rebuilt = 1
            for p, j in factors:
                assert fmpz(p).is_prime()
                rebuilt *= p**j
                if p > 2:
                    assert residue(point, k, p) != 0
                    auxiliary[name][p] += 1
            assert rebuilt == value

        if odd_obstruction:
            modes["odd prime"] += 1
        else:
            assert m in (c, 7*c)
            modes["above two"] += 1
            special.append((p0, e, point))

    for name, counts in auxiliary.items():
        print(name, "odd prime checks, above cutoff, largest", sum(counts.values()),
              sum(v for p, v in counts.items() if p > cutoff), max(counts))
    assert modes == {"odd prime": 1304, "above two": 1}
    assert special == [(68591527, 27, (8282, 1, 8101))]
    print("Valuation cases", dict(modes), "special row", special)


def all_plus():
    current = 2, 1, 1
    for d in range(21):
        e = 2*d+3
        assert sum(current) == 1 << (d+2)
        t, u = coefficients(current)
        a, b = power(1, 1, e)
        assert (t << (e-1), u << (e-1)) == (a, b)
        if d == 12:
            assert current == (8282, 1, 8101)
        current = advance(current)


def polynomial_checks():
    """Factor primitive parts over Q, independently of the number-field proof."""
    variable = fmpz_poly([0, 1])
    checks = 0
    for point in ((2, 1, 1), (2, -3, 1), (-974, -1091, -1967), (8282, 1, 8101)):
        for m in (1, 2, 3, 4, 5, 7, 11, 13):
            a, b = power(variable, 1, m)
            polynomial = quartic(point, a, b)
            _, factors = polynomial.factor()
            assert [(f.degree(), j) for f, j in factors] == [(4*m, 1)]
            checks += 1
    print("Rational polynomial checks", checks)


def held_out():
    total = primes = 0
    for u, y, z in tree(7):
        point = (2*u, y, z)
        c = 1 << 17
        if not fmpz(c-z*z).is_prime():
            continue
        current = point
        for j in range(1, 25):
            current = advance(current)
            if j in (3, 5, 7, 12, 24):
                a, b = power(1, 1, j)
                numerator = quartic(point, a, b)
                n, rest = divmod(numerator, 1 << (4*j))
                assert rest == 0 and n == (c << (2*j))-current[2]**2
                primes += bool(fmpz(n).is_prime())
                total += 1
    assert (total, primes) == (175, 42)
    print("Held-out values, primes, composites", total, primes, total-primes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    check_csv()
    all_plus()
    polynomial_checks()
    held_out()
    print("CPU seconds", round(process_time()-start, 3))
