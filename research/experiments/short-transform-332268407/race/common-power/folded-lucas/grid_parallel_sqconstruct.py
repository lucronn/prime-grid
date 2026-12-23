"""Reduced verification and size checks for a Gaussian eighth-length certificate."""
from hashlib import sha256
from itertools import combinations
from math import gcd, prod
from time import process_time

from flint import arb, ctx, fmpz

from grid_reuse_construct import affine_add, affine_mul, double_x, produce
from grid_strip_holdout import small_primes

SHIFT = 41_524_083
SIDE = 8_192
BOUND = 997


def candidate(s, q, r):
    if s < 2 or not 5 < q < r:
        raise ValueError("Require s >= 2 and 5 < q < r.")
    for p in (q, r):
        if p % 4 != 3 or not fmpz(p).is_prime():
            raise ValueError("Both odd parameters must be inert primes.")
    length = ((q*r)**2) << (4*s - 2)
    return 1 + length**2, length


def witness(n, s, q, r, seed):
    """Project a candidate point by [L/D] and return its affine abscissa."""
    if gcd(seed**3 - seed, n) != 1:
        return None
    point = produce(n, q*r, seed)
    for _ in range(3*s - 2):
        point = double_x(point, n)
    x, z = point
    return x*pow(z, -1, n) % n if gcd(z, n) == 1 else None


def verify(s, q, r, x):
    """Test the supplied integer abscissa on the validated family."""
    n, _ = candidate(s, q, r)
    if x is None or gcd(x**3 - x, n) != 1:
        return False
    point = (x, 1)
    for _ in range(s - 1):
        point = double_x(point, n)
    a, b = point
    if gcd(b, n) != 1:
        return False
    t = a*pow(b, -1, n) % n
    if gcd(t**3 - t, n) != 1:
        return False
    a, b = produce(n, q*r, t)
    if gcd(b, n) != 1 or (a*a - b*b) % n:
        return False
    return all(gcd(produce(n, 2*p, t)[1], n) == 1 for p in (q, r))


def gaussian_factor(p, length):
    """Gaussian gcd of p and 1+iL by round-to-nearest division."""
    a, b = p, 0
    x, y = 1, length
    while x or y:
        norm = x*x + y*y
        u = (a*x + b*y + norm//2)//norm
        v = (b*x - a*y + norm//2)//norm
        a, b, x, y = x, y, a - u*x + v*y, b - u*y - v*x
    assert a*a + b*b == p
    return a, b


def check_divisors(n, length, d):
    """Factor the small example independently and try every proper associate."""
    divisors = [(1, 0)]
    for p, e in fmpz(n).factor():
        u, v = gaussian_factor(int(p), length)
        layer = divisors.copy()
        for _ in range(e):
            layer = [(a*u - b*v, a*v + b*u) for a, b in layer]
            divisors.extend(layer)
    assert divisors[-1] in ((1, length), (-1, -length), (-length, 1), (length, -1))
    for a, b in divisors[1:-1]:
        for x, y in ((a, b), (-a, -b), (-b, a), (b, -a)):
            assert (x - 1) % d or y % d
    return 4*(len(divisors) - 2)


def prime_control(n, length, s, q, r):
    """Confirm on a separate affine group law, including omitted-order controls."""
    d = (1 << s)*q*r
    for seed in range(5, n - 1):
        twist = seed**3 - seed
        if fmpz(twist).jacobi(n) != 1 or fmpz(seed).jacobi(n) != -1:
            continue
        point = affine_mul((seed, 1), length//d, twist, n)
        x = witness(n, s, q, r, seed)
        assert point is not None and point[0] == x
        end = affine_mul(point, d//2, twist, n)
        assert end in ((1, 0), (n - 1, 0))
        full = all(affine_mul(point, d//p, twist, n) is not None for p in (q, r))
        assert verify(s, q, r, x) == full
        if full:
            for p in (2, q, r):
                short = affine_mul(point, p, twist, n)
                assert not verify(s, q, r, short[0])
            rotated = (-x % n, length*point[1] % n)
            dependent = affine_add(point, rotated, twist, n)
            assert affine_mul(dependent, d//2, twist, n) == (0, 0)
            assert not verify(s, q, r, dependent[0])
            return seed, x
    raise AssertionError("No prime witness found")


def reduced():
    inert = [p for p in small_primes(103) if p > 5 and p % 4 == 3]
    labels = primes = first = composites = factored = associates = 0
    for s in range(2, 21):
        for q, r in combinations(inert, 2):
            labels += 1
            n, length = candidate(s, q, r)
            assert fmpz(5).jacobi(n) == -1 and fmpz(120).jacobi(n) == 1
            if n.bit_length() <= 96:
                factored += 1
                associates += check_divisors(n, length, (1 << s)*q*r)
            if fmpz(n).is_prime():
                seed, x = prime_control(n, length, s, q, r)
                if not primes:
                    print("Example s, q, r, N, seed, witness", s, q, r, n, seed, x)
                primes += 1
                first += seed == 5
            else:
                composites += 1
                for x in (5, 6, 7, witness(n, s, q, r, 5)):
                    assert not verify(s, q, r, x)
    print("Labels, primes, first seed, composites, rejects, order controls",
          labels, primes, first, composites, 4*composites, 4*primes)
    print("Complete factorizations, proper Gaussian associates", factored, associates)
    assert (labels, primes, first, composites) == (1482, 126, 126, 1356)
    assert (factored, associates) == (449, 14840)
    # A fixed seed gives the needed 2-primary part, but can miss an odd prime.
    s, q, r = 2, 7, 6011
    n, length = candidate(s, q, r)
    assert fmpz(n).is_prime()
    assert not verify(s, q, r, witness(n, s, q, r, 5))
    seed, x = prime_control(n, length, s, q, r)
    assert seed == 6
    print("Retry example s, q, r, N, seed, witness", s, q, r, n, seed, x)


def ladder_cost(bits):
    return 4*bits + 6*(bits - 1)


def target():
    lower, upper = (8*SHIFT - 4 + 8*t for t in (19, 20))
    assert 100_000_000*arb(10).log() < lower*arb(2).log()
    assert upper*arb(2).log() < 100_000_004*arb(10).log()
    inert = [p for p in small_primes(1 << 20) if p > 1 << 19 and p % 4 == 3]
    rows, cols = inert[:SIDE], inert[SIDE:2*SIDE]
    assert len(rows) == len(cols) == SIDE and rows[-1] < cols[0]
    print("Labels, binary exponents, intervals",
          SIDE**2, lower, upper, (rows[0], rows[-1]), (cols[0], cols[-1]))
    prep = 4*(3*SHIFT - 2) + ladder_cost(40)
    verify_chain = 4*(SHIFT - 1) + ladder_cost(40) + 2*ladder_cost(21)
    print("Producer, verifier, combined product ceilings for scalar chains",
          prep, verify_chain, prep + verify_chain)
    assert (rows[-1]*cols[-1])**4 < 2**160
    assert 160 < 8*SHIFT - 4
    print("Proth binary product ceiling", 8*SHIFT - 5 + 2*159)
    # Each row is an integer bit mask. Group equal r^4 residues in each column.
    strikes = [0]*SIDE
    primes = tuple(small_primes(BOUND))
    for p in primes:
        if p % 8 != 1:
            continue
        masks = [0]*p
        for j, r in enumerate(cols):
            masks[pow(r, 4, p)] |= 1 << j
        coeff = pow(2, 8*SHIFT - 4, p)
        need = [0] + [-pow(coeff*x, -1, p) % p for x in range(1, p)]
        for i, q in enumerate(rows):
            strikes[i] |= masks[need[pow(q, 4, p)]]
    primorial = prod(primes)
    scale = pow(2, 2*SHIFT - 1, primorial)
    digest = sha256()
    for i, q in enumerate(rows):
        for j in (0, (i*17 + 23) % SIDE, SIDE - 1):
            hit = gcd(1 + pow(scale*q*cols[j], 4, primorial), primorial) > 1
            assert hit == bool((strikes[i] >> j) & 1)
        digest.update(strikes[i].to_bytes(SIDE//8, "little"))
    survivors = SIDE**2 - sum(mask.bit_count() for mask in strikes)
    assert survivors == 28_120_436
    assert digest.hexdigest() == "bf741d0d44deb815fe1aa47178ab451f4093e4f5d25966d63a6e1f916621321c"
    print("Bound, survivors, strike mask sha256", BOUND, survivors, digest.hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for validation.")
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    reduced()
    target()
    print("CPU seconds", process_time() - start)
