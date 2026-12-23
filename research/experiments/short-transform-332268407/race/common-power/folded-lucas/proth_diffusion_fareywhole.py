"""A complete raw bit by a positive norm of determinant 58 and two square wedges."""

from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_walk import divisors


def reduced():
    return [(a, b, (b*b+58)//a)
            for a in range(1, isqrt(4*58//3)+1)
            for b in range(-(a//2), a//2+1)
            if (b*b+58) % a == 0 and a*a <= b*b+58]


def dot(p, q):
    return p[0]*q[0]+58*p[1]*q[1]


def shortest(S, d):
    """Gauss reduction in the lattice x = y/S (mod d)."""
    s = pow(S, -1, d)
    left, right = (d, 0), (s, 1)
    while True:
        if dot(right, right) < dot(left, left):
            left, right = right, left
        size = dot(left, left)
        cross = dot(left, right)
        if 2*abs(cross) <= size:
            break
        shift = (2*cross+size)//(2*size)
        right = right[0]-shift*left[0], right[1]-shift*left[1]
    p, u = left
    q, rem = divmod(size, d)
    assert q in (1, 2) and not rem
    return p, u, q


def lift(S, d):
    """Rotate the known point using the reduced vector of the divisor."""
    n = 1+58*S*S
    p, u, q = shortest(S, d)
    H = (p*p-58*u*u)//q
    V = 2*p*u//q
    assert H*H+58*V*V == d*d and gcd(V, d) == 1
    x, y = (H+58*S*V)//d, (S*H-V)//d
    assert x*x+58*y*y == n
    assert gcd(n, S*x-y) == n//d and gcd(n, S*x+y) == d
    return abs(x), abs(y)


def points(S):
    n = 1+58*S*S
    for y in range(1, S+1):
        a = n-58*y*y
        x = isqrt(a)
        if x*x == a:
            yield x, y


def pairs(S):
    n = 1+58*S*S
    return sorted(divisors([(int(q), int(e)) for q, e in fmpz(n).factor()]))


def wedges(u):
    """Exhaust small analogues, enumerating A instead of the possible y coordinates."""
    yield 1, 1 << u
    for t in range(1, min(u, u//2+2)):
        X = 1 << (u-t)
        B = 1 << (2*t-1)
        for U, W in ((1, 29), (29, 1)):
            # W*B*A² - A < U*X² implies A <= floor(sqrt(U*X²/(W*B)))+1.
            cap = isqrt(U*X*X//(W*B))+1
            for A in range(1, cap+1, 2):
                for sign in (-1, 1):
                    v, rem = divmod(W*B*A+sign, U)
                    if rem or A*v >= X*X:
                        continue
                    square = X*X-A*v
                    j = isqrt(square)
                    if j*j == square:
                        assert j % 2 and v % 2
                        x = 58*B*A+sign if U == 1 else 58*v-sign
                        yield x, j << t


def local(u, modulus):
    """A progression passing the real bounds, all dyadic tests and an arbitrary odd modulus."""
    X = 1 << (u-1)
    power = 29
    rest = modulus
    while rest % 29 == 0:
        power *= 29
        rest //= 29
    start = rest*pow(rest, -1, 8)
    first = start+8*rest*((-1-2*start)*pow(16*rest, -1, power) % power)
    assert 0 < first < 232*modulus
    passed = actual = 0
    for A in range(first, X, 232*modulus):
        v, rem = divmod(2*A+1, 29)
        square = X*X-A*v
        assert not rem and square > 0 and square % 8 == 1
        assert (square-X*X) % (A*v) == 0 and A*v % modulus == 0
        passed += 1
        actual += isqrt(square)**2 == square
    assert passed >= X//(232*modulus)
    return passed, actual


def check():
    assert reduced() == [(1, 0, 58), (2, 0, 29)]
    total = extra = repeated = 0
    for S in range(1, 513):
        ds = pairs(S)
        direct = sorted(points(S))
        assert len(ds) == 2*len(direct)
        assert sorted(lift(S, d) for d in ds if d*d < 1+58*S*S) == direct
        assert sorted(lift(S, d) for d in ds if d*d > 1+58*S*S) == direct
        for x, y in direct:
            if x != 1:
                extra += 1
                assert 1 < gcd(S*x-y, 1+58*S*S) < 1+58*S*S
            repeated += gcd(x, y) > 1
        total += len(ds)
    print("Arbitrary S, divisor lifts, extra points, imprimitive points",
          512, total, extra, repeated)
    count = raw = primes = 0
    for u in range(1, 17):
        S = 1 << u
        n = 1+58*S*S
        direct = sorted(points(S))
        assert sorted(wedges(u)) == direct
        assert len(direct)*2 == len(pairs(S))
        prime = bool(fmpz(n).is_prime())
        assert prime == (len(direct) == 1)
        assert prime == (sum(gcd(x, y) == 1 for x, y in direct) % 2 == 1)
        count += len(direct)
        raw += len(direct) % 2
        primes += prime
    print("Dyadic exponents, points, raw hits, primes", 16, count, raw, primes)
    S = 1 << 39
    cofactor = 18_240_816_216_870_055_185_473
    assert 1+58*S*S == 31**2*cofactor and fmpz(cofactor).is_prime()
    witness = [lift(S, d) for d in (1, 31, 31**2)]
    assert len(set(witness)) == 3
    assert [gcd(x, y) for x, y in witness] == [1, 31, 1]
    print("Composite raw hit at u=39", witness)
    totals = [local(u, B) for u in (12, 16, 18, 20, 22)
              for B in (1, 3, 5, 29, 29**2, 3*5*7*29, 7*11*13*17)]
    print("Local progressions, admissible A, squares", len(totals),
          sum(v for v, _ in totals), sum(a for _, a in totals))
    assert 1+2*166_096_403 == 332_192_807
    assert 166_096_402-8-83_048_201 == 83_048_193


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    check()
    print("CPU seconds", round(process_time()-start, 4))
