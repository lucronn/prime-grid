"""A degree-nine rational map for the hidden shift and a prime-correct reference."""

from collections import Counter, defaultdict
from math import gcd
from random import Random

from binary_rank import timed
from character import jacobi
from cubic_resolvent import jacobi as cubic_symbol
from inert_cube import ONE, ROUNDS, correction, inert_pool, power
from inert_cube_check import shift
from signed_root import run_controls
from structure import primes_through


def rotate(a, b, j):
    """T^j on numerator and denominator, including the point at infinity."""
    for _ in range(j):
        a, b = -a-b, a
    return a, b


def image(x, j, n):
    if x is None:
        return rotate(1, 0, j)
    square = x*x % n
    return rotate((x*square-3*x-1) % n, 3*(square+x) % n, j)


def verify(x, j, r, n):
    if j not in (0, 1, 2):
        return False
    a, b = image(x, j, n)
    return (pow(a, 3, n)-r*pow(b, 3, n)) % n == 0


def witness(r, n, counts):
    """Extract the unique base cube, then a corrected cube in the norm-one group."""
    u = pow(r, (2*n-1)//3, n)
    counts["base powers"] += 1
    if pow(u, 3, n) != r:
        return None
    # h(u) = (u-omega)/(u-omega^2). Rationalize by multiplying by u-omega.
    d = u*u+u+1
    if gcd(d, n) != 1:
        return None
    scale = pow(d, -1, n)
    z = ((u*u-1)*scale % n, -(2*u+1)*scale % n)
    m = (n+1)//3
    sign = 1 if m % 3 == 2 else -1
    root = power(z, (1+sign*m)//3, n, counts)
    counts["torus powers"] += 1
    exponent = correction(root, z, n)
    if exponent is None:
        return None
    j = -exponent % 3
    if root == ONE:
        return j, 0  # f(0) and f(infinity) are both infinity.
    a, b = root
    num, den = (a-b, 1-a) if a != 1 else (1+a, -b)
    if gcd(den, n) != 1:
        return None
    return j, num*pow(den, -1, n) % n


def screen(r, n, counts):
    if r in (0, 1):
        counts["skips"] += 1
        return True
    if gcd(r*(r-1), n) != 1:
        counts["proper factors"] += 1
        return False
    result = witness(r, n, counts)
    if result is None:
        return False
    j, x = result
    counts["verified"] += 1
    return verify(x, j, r, n)


def table_score(keys, labels):
    cells = defaultdict(Counter)
    for key, label in zip(keys, labels):
        cells[key][label] += 1
    best = sum(max(cell.values()) for cell in cells.values())
    mixed = sum(len(cell) > 1 for cell in cells.values())
    return len(cells), mixed, best


def small_characters():
    rng = Random(20261217)
    primes = primes_through(2**15)
    for bits in (8, 10, 12, 14):
        p = next(q for q in primes if q > 2**bits and q % 9 in (2, 5))
        # Cubing permutes F_p, so generate all challenges without extracting any roots.
        trit = {pow(u, 3, p): shift(p, pow(u, -1, p)) for u in range(2, p)}
        assert len(trit) == p-2 and set(Counter(trit.values()).values()) == {(p-2)//3}
        labels = [trit[r] for r in range(2, p)]
        cubics = [cubic_symbol((i, 1), p) for i in range(p)]
        assert None not in cubics
        keys = [tuple(cubics[(r+i) % p] for i in range(3))+(jacobi(r, p),) for r in range(2, p)]
        cells, mixed, best = table_score(keys, labels)
        rng.shuffle(labels)
        control = table_score(keys, labels)[2]
        print("p, trials, cells, mixed, best, shuffled", p, p-2, cells, mixed, best, control)


def controls():
    times = Counter()
    with timed(times, "pool"):
        cases = inert_pool()
        assert len(cases) == 8
    with timed(times, "TF997"):
        trial = primes_through(997)
    with timed(times, "draws"):
        rng = Random(20261217)
        words = [rng.getrandbits(164) for _ in range(ROUNDS)]

    def keep(n, counts):
        for i, value in enumerate(words):
            counts["attempts"] += 1
            if not screen(value % n, n, counts):
                counts[f"failure {i+1}"] += 1
                return False
        return True

    run_controls(cases, "uniform", lambda n, c: True, times["pool"])
    run_controls(cases, "TF997", lambda n, c: all(n == q or n % q for q in trial),
                 times["pool"]+times["TF997"])
    run_controls(cases, "degree nine", keep, times["pool"]+times["draws"])


if __name__ == "__main__":
    small_characters()
    controls()
