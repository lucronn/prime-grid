"""One elliptic recurrence for a band of Gaussian descendants."""
from math import gcd, prod
from time import process_time

from flint import ctx, fmpz
from gmpy2 import mpz, powmod


A = 90_107_176_919_498_753
B = 1 << 55
P = A*A+B*B


def label(h, a=A, b=B):
    """Materialize one reduced label."""
    return 1+(a << (h+1))+((a*a+b*b) << (2*h))


def admissible(h, a=A, b=B):
    """Sufficient residue conditions for the point, checked without expanding N."""
    if h < 3 or a <= 0 or a % 2 == 0 or b < 2 or b & (b-1):
        return False
    t = pow(2, h, 21)
    residue = ((1+a*t)**2+(b*t)**2) % 21
    return residue % 3 == 2 and residue % 7 in (3, 5, 6)


def double(pair, n):
    """Projective duplication in the normalized abscissa x/21."""
    x, z = pair
    xx, zz = x*x % n, z*z % n
    return (xx+zz)**2 % n, (4*x*z % n)*(xx-zz) % n


def add_neighbors(left, right, n):
    """The difference has normalized abscissa seven."""
    x, z = left
    y, w = right
    return ((x*y+z*w) % n)**2 % n, 7*((x*w-z*y) % n)**2 % n


def seed(n, scalar=P):
    """Return (X,Z) for u=(x([scalar]Q)/21)^2, Q=(147,1764)."""
    n = mpz(n)
    if n <= 1 or gcd(n, 42) != 1 or scalar < 1:
        raise ValueError("Use a modulus coprime to 42 and a positive scalar")
    left = mpz(7), mpz(1)
    right = double(left, n)
    for bit in bin(scalar)[3:]:
        middle = add_neighbors(left, right, n)
        if bit == "1":
            left, right = middle, double(right, n)
        else:
            left, right = double(left, n), middle
    x, z = left
    return x*x % n, z*z % n


def step(pair, n):
    """One update for multiplication by 1+i."""
    x, z = pair
    return (x-z)**2 % n, (-4*x*z) % n


def advance(pair, steps, n):
    if steps < 0:
        raise ValueError("Negative step count")
    for _ in range(steps):
        pair = step(pair, n)
    return pair


def prime_product(shifts, a=A, b=B):
    """Extract the product of prime labels for a reduced batch."""
    shifts = sorted(shifts)
    if not shifts:
        return 1
    if len(set(shifts)) != len(shifts) or not all(admissible(h, a, b) for h in shifts):
        raise ValueError("Use distinct shifts satisfying the seed conditions")
    low, high = shifts[0], shifts[-1]
    scalar = a*a+b*b
    if high >= 2*low or scalar << (2*(high-low)) >= ((1 << low)-2)**2:
        raise ValueError("The elementary Gaussian size bound does not cover this band")
    n = prod(mpz(label(h, a, b)) for h in shifts)
    pair = advance(seed(n, scalar), 2*low-1, n)
    earlier = gcd(pair[1], n)
    pair = advance(pair, 2*(high-low)+1, n)
    later = gcd(pair[1], n)
    assert later % earlier == 0
    return later//earlier


def affine_add(left, right, p):
    """Independent ordinary group law on y²=x³−441x at a verified prime."""
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    v, w = right
    if x == v:
        if (w+y) % p == 0:
            return None
        slope = (3*x*x-441)*pow(2*y, -1, p) % p
    else:
        slope = (w-y)*pow(v-x, -1, p) % p
    u = (slope*slope-x-v) % p
    return u, (slope*(x-u)-y) % p


def affine_check(a, b, h):
    p = label(h, a, b)
    assert fmpz(p).is_prime()
    scalar = a*a+b*b
    base = (147, 1764)
    point = None
    for digit in bin(scalar)[2:]:
        point = affine_add(point, point, p)
        if digit == "1":
            point = affine_add(point, base, p)
    t = 1 << h
    i = -(1+a*t)*pow(b*t, -1, p) % p
    assert i*i % p == p-1
    pair = seed(p, scalar)
    for j in range(2*h):
        x, y = point
        u, v = pair
        assert v != 0 and (x*x*v-441*u) % p == 0
        assert (x == 0) == (j == 2*h-1)
        point = affine_add(point, (-x % p, i*y % p), p)
        pair = step(pair, p)
    assert point is None and pair[0] and pair[1] == 0
    return 2*h


def reduced():
    cases = ((90_923, 128, 79, 131, [79, 115]),
             (41_783, 524_288, 99, 177, [99, 151]),
             (A, B, 115, 171, []))
    batches = singles = steps = 0
    for a, b, low, high, expected in cases:
        assert a % 2730 == A % 2730 and b % 2730 == B % 2730
        shifts = [h for h in range(low, high+1, 2) if admissible(h, a, b)]
        primes = []
        for h in shifts:
            n = label(h, a, b)
            prime = bool(fmpz(n).is_prime())
            assert prime == (powmod(3, (n-1)//2, n) == n-1)
            x, z = advance(seed(n, a*a+b*b), 2*h-3, n)
            assert gcd(x+z, n) == (n if prime else 1)
            assert prime_product([h], a, b) == (n if prime else 1)
            if prime:
                primes.append(h)
                steps += affine_check(a, b, h)
            singles += 1
        assert primes == expected
        for subset in [shifts, shifts[::2], shifts[1::2], primes,
                       [h for h in shifts if h not in primes]]:
            hits = prod(label(h, a, b) for h in subset if h in primes)
            assert prime_product(subset, a, b) == hits
            batches += 1
        print("Parent, band, eligible shifts, prime shifts", (a, b), (low, high), len(shifts), primes)
    print("Individual labels, batches, affine steps", singles, batches, steps)


def full_parameters():
    residues = {}
    for h in range(13, 25, 2):
        n = label(h)
        if h % 4 == 1:
            assert n % 5 == 0
        if h % 12 == 11:
            assert n % 13 == 0
        assert admissible(h) == (h % 12 in (1, 3, 7, 9))
        assert (gcd(n, 65) == 1) == (h % 12 in (3, 7))
        residues[h % 12] = n % 5, n % 7, n % 13
    print("Odd shifts mod 12 and residues mod 5, 7, 13", sorted(residues.items()))
    low = 166_096_347
    strict = 166_096_419
    assert admissible(low) and admissible(strict)
    # Divide the Gaussian size bound by 2^low before comparing.
    assert P < (2**57-1)**2 and P > 2**112
    print("Seed bits, full band low and upper limit, both hit indices",
          P.bit_length(), low, 2*low-57, 2*low, 2*strict)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the replay")
    ctx.threads = 1
    started = process_time()
    full_parameters()
    reduced()
    print("CPU seconds", round(process_time()-started, 4))
