"""Linear recurrence tests for the quadratic interval's projected gcd."""

from itertools import accumulate
from math import gcd, isqrt, lcm, prod
from time import process_time

from flint import ctx, fmpz, nmod_poly


FACTORS = (3, 5, 17, 47, 30269, 291280009243618888211558641)
MOD = prod(FACTORS)
SIZE = 1 << 26
LAST = 3073 + 6*(SIZE-1)
SURVIVORS = 13_894_426  # proth_diffusion_fareydouble.md


def odd(n):
    return n//(n & -n)


def product(y, squares, modulus):
    value = 1
    for square in squares:
        value = value*(1 + pow(y, square, modulus)) % modulus
    return value


def controls():
    squares = [(3073 + 6*i)**2 for i in range(12)]
    d = prod(odd(p-1) for p in FACTORS)
    for m, expected in [(127, [8, 11]), (311, [])]:
        values = [1 + (29*square << m) for square in squares]
        a = prod(values)
        hits = [i for i, n in enumerate(values) if fmpz(n).is_prime()]
        assert hits == expected
        primes = [values[i] for i in hits]
        k = 29*d << (m-1)
        operands = a % MOD, product(pow(3, k, MOD), squares, MOD)
        assert operands == (74641148335430402829211205625340222, 4096)
        for base in [0, 1, 2, 3, 5, 7, 11, 29, -3, *primes, a]:
            value = product(pow(base, k, a), squares, a)
            selected = prod(p for p in primes if fmpz(base).jacobi(fmpz(p)) == -1)
            assert gcd(value, a) == selected
            if base == 3:
                assert selected == prod(primes)
                print("M, operands, hit indices, projected gcd", m, operands, hits, selected % MOD)


def cyclic_rank(values, field):
    x = nmod_poly([0, 1], field)
    vector = nmod_poly(values, field)
    return len(values) - vector.gcd(x**len(values)-1).degree()


def exponent_layers(m):
    squares = [s*s for s in range(1, isqrt(((1 << m)-1)//29)+1, 6)]
    values = [1 + (29*square << m) for square in squares]
    a = prod(values)
    hits = prod(n for n in values if fmpz(n).is_prime())
    layers = [1]*(m+1)
    step = 1
    for p, e in fmpz(a).factor():
        p = int(p)
        modulus = p**e
        odd_multiple = odd(p-1)*p**(e-1)
        step = lcm(step, odd_multiple)
        z = pow(3, odd_multiple, modulus)
        level = 0
        while z != 1:
            z = z*z % modulus
            level += 1
            assert level <= m
        layers[level] *= modulus
    assert layers[m] == hits
    period = 1 << m
    half = period//2
    field = next((p for p in (3, 5, 17, 47) if hits % p != 1), 3)
    row = []
    y, ratio = 1, pow(3, step, a)
    for t in range(period):
        actual = gcd(a, product(y, squares, a))
        assert actual == (layers[(t & -t).bit_length()] if t else 1)
        row.append(actual % field)
        y = y*ratio % a
    assert y == 1
    diff = [(row[t-half]-v) % field for t, v in enumerate(row)]
    assert diff[0] == (hits-1) % field and diff[half] == (1-hits) % field
    assert sum(bool(d) for d in diff) == 2*(hits != 1)
    rank = cyclic_rank(diff, field)
    assert rank == (half if hits != 1 else 0)
    print("M, field, top layer, difference rank", m, field, hits, rank)


def seed_convolution():
    # Two primes of two-part 8 plus a proper component of two-part 2.
    primes, extra = (41, 89), 7
    g = prod(primes)
    a = g*extra
    row = []
    for b in range(a):
        hit = gcd(a, (1+pow(b, 20, a))*(1+pow(b, 44, a)))
        row.append(hit % 3)
    assert cyclic_rank(row, 3) == g
    x = nmod_poly([0, 1], 3)
    vector = nmod_poly(row[:g], 3)
    mask = nmod_poly([int(gcd(i, g) == 1) for i in range(g)], 3)
    assert vector**4 % (x**g-1) == mask
    assert vector**8 % (x**g-1) == 1
    for t in (0, 1, 7, 41, 89, g, a-1):
        correlation = sum(v*row[(t-3*b) % a] for b, v in enumerate(row))
        assert correlation % 3 == extra*(gcd(t, g) == 1) % 3
    print("Seed period tested, cyclic rank", a, g)


def character(n):
    """Kronecker (-58/n), periodic modulo 232."""
    if n % 2 == 0 or n % 29 == 0:
        return 0
    sign = 1 if n % 8 in (1, 3) else -1
    return sign if pow(n, 14, 29) == 1 else -sign


def prefix(residue):
    series = (character(i) if i % 3 == residue else 0 for i in range(1, 697))
    sums = list(accumulate(series, initial=0))
    assert sums[-1] == 0
    return sums


POSITIVE, NEGATIVE = prefix(1), prefix(2)


def split_count(n):
    """Count p <= n with p = 2 mod 3 and (-58/p) = 1, for n >= 29."""
    assert n >= 29
    root = isqrt(n)
    points = list(range(1, root+1)) + [n//i for i in range(n//(root+1), 0, -1)]
    # Two residue counts and their character sums. Exclude 1.
    rows = {x: [(x+2)//3-1, (x+1)//3, POSITIVE[x % 696]-1, NEGATIVE[x % 696]]
            for x in points}
    for p in range(2, root+1):
        if rows[p] == rows[p-1]:
            continue
        before1, before2, sum1, sum2 = rows[p-1]
        weight = character(p)
        for x in reversed(points):
            if x < p*p:
                break
            c1, c2, w1, w2 = rows[x//p]
            row = rows[x]
            if p % 3 == 1:
                row[0] -= c1-before1
                row[1] -= c2-before2
                row[2] -= weight*(w1-sum1)
                row[3] -= weight*(w2-sum2)
            else:
                row[0] -= c2-before2
                row[1] -= c1-before1
                row[2] -= weight*(w2-sum2)
                row[3] -= weight*(w1-sum1)
    # The two primes 2 and 29 have zero character.
    return (rows[n][1]+rows[n][3]-2)//2


def private_bound():
    for n in (29, 61, 515, 4097, 65_535):
        direct = sum(fmpz(p).is_prime() and pow(-58, (p-1)//2, p) == 1
                     for p in range(5, n+1, 6))
        assert split_count(n) == direct
    limits = [SIZE//4, SIZE//3, SIZE//2, SIZE, LAST//2]
    counts = [split_count(n) for n in limits]
    at_risk = sum(2*limit*(b-a) for limit, a, b in zip((4, 3, 2, 1), counts, counts[1:]))
    private = SURVIVORS-at_risk
    assert 3**15 < SIZE//4 and private == 6_760_138
    print("Split counts", counts)
    print("At risk, private lower bound, log2 rank lower bound", at_risk, private, 4*private)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    controls()
    for exponent in (5, 7, 9, 11, 13):
        exponent_layers(exponent)
    seed_convolution()
    private_bound()
    print("CPU seconds", round(process_time()-start, 4))
