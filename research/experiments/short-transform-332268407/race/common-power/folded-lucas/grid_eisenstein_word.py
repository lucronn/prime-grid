"""A two-hit locator using just two 32-bit outputs from the oriented gcds."""
from collections import Counter
from itertools import combinations
from math import exp, gcd, isqrt, log, log1p, prod
from random import Random
from time import process_time

from flint import ctx, fmpz
import grid_eisenstein_slice as grid

R = 4_294_967_279


def multiply(u, v):
    # Coefficients of 1 and w, with w^2+w+1=0.
    a, b = u
    c, d = v
    return a*c-b*d, a*d+b*c-b*d


def norm(u):
    a, b = u
    return a*a-a*b+b*b


def primary_gcd(u, n):
    """Euclidean algorithm in the Eisenstein integers, normalized to 1 mod 3."""
    v = n, 0
    while v != (0, 0):
        size = norm(v)
        a, b = multiply(u, (v[0]-v[1], -v[1]))
        q = (a+size//2)//size, (b+size//2)//size
        x, y = multiply(q, v)
        u, v = v, (u[0]-x, u[1]-y)
        assert norm(v) < size
    for _ in range(6):
        if u[0] % 3 == 1 and u[1] % 3 == 0:
            return u
        u = multiply(u, (1, 1))
    raise AssertionError("gcd not coprime to 3")


def project(z):
    """Real and sqrt(-3) coefficients reduced modulo R."""
    v = z[1]*pow(2, -1, R) % R
    return (z[0]-v) % R, v


def measured_word(points):
    """Compute both endpoint gcds, retaining only their quotient modulo R."""
    pi = (1, 0)
    for p, j in points:
        t = (1 << j)*3**((p-1)//2)
        pi = multiply(pi, (1+t, 2*t))
    rows = [p for p, _ in points]
    m = norm(pi)
    x, y = grid.endpoints(min(rows), max(rows), max(j for _, j in points), m)
    start = primary_gcd(pi, x-1)
    end = primary_gcd(pi, y-1)
    # A rational prime can occur in both orientations on different labels.
    # Its multiplicities cancel in the quotient, even if the gcd norms differ.
    assert norm(end)*gcd(x-1, m) == norm(start)*gcd(y-1, m)
    # R is inert and cannot divide a label. The denominator is invertible.
    a, b = start
    c, d = multiply(end, (a-b, -b))
    inverse = pow(norm(start), -1, R)
    return project((c*inverse, d*inverse))


def check_injective():
    assert R % 12 == 11 and all(R % k for k in range(2, isqrt(R)+1))
    # A collision of squared column-row products would give 4^dj=9^dr.
    columns = {pow(4, d, R) for d in range(1-grid.WIDTH, grid.WIDTH)}
    assert len(columns) == 2*grid.WIDTH-1
    power = 1
    for _ in range((grid.LAST-grid.P)//2):
        power = power*9 % R
        assert power not in columns
    print("Verified column differences, positive row differences",
          len(columns), (grid.LAST-grid.P)//2)


def make_locator(rows, width):
    columns = {pow(2, j, R): j for j in range(1, width+1)}
    inverse_rows = [(p, pow(3, -((p-1)//2), R)) for p in rows]

    def locate(word):
        a, b = word
        if a == 1:
            roots = [b] if b else []
        else:
            product = (1-a)*pow(3, -1, R) % R
            delta = (b*b - 4*product) % R
            root = pow(delta, (R+1)//4, R)
            if not root or root*root % R != delta:
                return None
            roots = [(b+s*root)*pow(2, -1, R) % R for s in (-1, 1)]
        hits = []
        for t in roots:
            for p, inverse in inverse_rows:
                j = columns.get(t*inverse % R)
                if j is not None:
                    hits.append((p, j))
                    break
            else:
                return None
        return sorted(hits)

    return locate


def known_word(hits):
    a, b = 1, 0
    for p, j in hits:
        t = pow(2, j, R)*pow(3, (p-1)//2, R) % R
        a, b = (a-3*b*t) % R, (a*t+b) % R
    return a, b


def controls():
    rows = list(range(27, 43, 2))
    width = 8
    locate = make_locator(rows, width)
    points = [(p, j) for p in rows for j in range(1, width+1)]
    primes = {pos for pos in points if fmpz(1 + 3**pos[0]*4**pos[1]).is_prime()}
    composites = sorted(set(points)-primes)
    rng = Random(30030)
    counts = Counter()
    for k in range(3):
        for hits in combinations(sorted(primes), k):
            for n in (1, 4, 12, len(composites)):
                chosen = sorted(list(hits) + rng.sample(composites, n))
                word = measured_word(chosen)
                assert word == known_word(hits)
                assert locate(word) == list(hits)
                counts[k] += 1
    assert min(counts[k] for k in range(3)) > 0
    print("Endpoint tests with zero, one, two hits", sorted(counts.items()))
    rows = grid.prime_range(grid.P, grid.LAST)
    locate = make_locator(rows, grid.WIDTH)
    labels = [(p, j) for p in (rows[0], rows[1], rows[2048], rows[-1])
              for j in (1, 2, grid.WIDTH-1, grid.WIDTH)]
    cases = 0
    for k in range(3):
        for hits in combinations(labels, k):
            assert locate(known_word(hits)) == list(hits)
            cases += 1
    print("Planted full-grid checks", cases)


def chance():
    count = 15_240_251
    survival = prod(1-1/q for q in grid.prime_range(2, grid.LIMIT))
    low = 1/((grid.LAST*log(3)+grid.WIDTH*log(4)+log(2))*survival)
    high = 1/((grid.P*log(3)+log(4))*survival)
    odds = low/(1-low)
    lower = exp(count*log1p(-high))*(count*odds + count*(count-1)//2*odds**2)
    assert lower > 0.548
    print("Modeled one-or-two lower bound", lower)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for these checks")
    ctx.threads = 1
    start = process_time()
    check_injective()
    controls()
    chance()
    print("CPU seconds", process_time()-start)
