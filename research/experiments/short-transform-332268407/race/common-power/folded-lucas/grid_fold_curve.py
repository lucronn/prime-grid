"""One quadratic-ring elliptic point trajectory for the class A=5r²."""
from math import gcd, isqrt, prod
from time import process_time
from flint import ctx, fmpz, fmpz_poly

from grid_proth_companions import hilbert
from proth_binary_interval import LIMIT, POWER


def parameters():
    v = fmpz_poly([0, 1])
    H = hilbert(10, 0)
    source = (v+16)**3
    target = (v+256)**3
    left = source**2 + H[1]*source*v + H[0]*v*v
    right = target**2 + H[1]*target*v*v + H[0]*v**4
    edge = left.gcd(right)
    assert edge == v*v - 20608*v + 4096
    assert 10304**2-5*4608**2 == 4096
    assert 18**2-5*8**2 == 4
    u = (POWER-1)//2
    assert 2*u > 166_096_452
    labels = sum(gcd(r, 6) == 1 for r in range(1, isqrt(LIMIT//5)+1))
    print("Square class and all layers", labels, 32*labels)
    bits = 332_192_904
    assert 6*332_192_815 - 15*88 > 5*bits + 40
    assert 2*bits+4 < 2**30-8
    print("Common trajectory coefficient bits at most", 5*bits+40)


def trajectory(modulus, base, odd, first, steps):
    """x-only Montgomery arithmetic in Z[√5] with no extraction of √5."""
    def add(x, y):
        return (x[0]+y[0]) % modulus, (x[1]+y[1]) % modulus

    def sub(x, y):
        return (x[0]-y[0]) % modulus, (x[1]-y[1]) % modulus

    def scale(x, c):
        return x[0]*c % modulus, x[1]*c % modulus

    def mul(x, y):
        a, b = x
        c, d = y
        ac, bd = a*c, b*d
        return (ac+5*bd) % modulus, ((a+b)*(c+d)-ac-bd) % modulus

    def sq(x):
        a, b = x
        cross = a*b
        return ((a+b)*(a+5*b)-6*cross) % modulus, 2*cross % modulus

    def times_B(x):
        return (18*x[0]-40*x[1]) % modulus, (18*x[1]-8*x[0]) % modulus

    def double(point):
        x, z = point
        xx, zz, xz = sq(x), times_B(sq(z)), mul(x, z)
        return sq(sub(xx, zz)), scale(mul(xz, add(add(xx, zz), scale(xz, 12))), 4)

    def differential(left, right):
        x, z = left
        y, w = right
        top = sub(mul(x, y), times_B(mul(z, w)))
        low = sub(mul(x, w), mul(y, z))
        return sq(top), scale(sq(low), base)

    assert gcd(base, modulus) == 1 and odd % 2
    start = ((base, 0), (1, 0))
    left, right = start, double(start)
    for digit in bin(odd)[3:]:
        both = differential(left, right)
        if digit == "0":
            left, right = double(left), both
        else:
            left, right = both, double(right)
    for _ in range(first):
        left = double(left)
    for _ in range(steps):
        x, z = left
        factor = add(add(sq(x), scale(mul(x, z), 12)), times_B(sq(z)))
        yield x, z, mul(x, factor)
        left = double(left)


def norm(value):
    return value[0]**2-5*value[1]**2


def height_check(base):
    """Lift three doublings to integers and bound their projective height."""
    modulus = (1 << 4096) + 1
    x, z, _ = next(trajectory(modulus, base, 1, 3, 1))
    x, z = [tuple((a+modulus//2) % modulus-modulus//2 for a in pair) for pair in (x, z)]
    # The bits of both embeddings grow by at most b -> 4*b+11, starting at 3.
    assert 4**3*3 + 11*(1+4+16) < 4095
    g = gcd(norm(x), norm(z))
    lower = max(abs(norm(x)), abs(norm(z))) // g
    print("Seed, height lower bound in bits", base, lower.bit_length()-1)
    assert lower > 2**82


def run_batch(odd, u, roots, base):
    labels = [(r, t, 1+10*((odd//(5*r)) << (u+t))**2)
              for r in roots for t in range(32)]
    assert all(odd % (5*r) == 0 for r in roots)
    assert 2*isqrt(max(n for _, _, n in labels)) < (1 << (2*u))
    V = prod(fmpz(n) for _, _, n in labels)
    started = process_time()
    product = 1
    endpoints = []
    for _, _, torsion in trajectory(V, base, odd, u, 32):
        value = norm(torsion) % V
        endpoints.append(value)
        product = product*value % V
    divisor = V.gcd(product)
    found = {n for _, _, n in labels if divisor % n == 0}
    elapsed = process_time()-started
    started = process_time()
    separate = {n for _, _, n in labels if pow(3, (n-1)//2, n) == n-1}
    direct = process_time()-started
    primes = {n for _, _, n in labels if fmpz(n).is_prime()}
    assert separate == primes and found <= primes
    assert all(any(value % n == 0 for value in endpoints[:t+1])
               for _, t, n in labels if n in found)
    print("Seed, labels, prime count, hits, ring ms, separate Proth ms",
          base, len(labels), len(primes), len(found), round(elapsed*1000, 3), round(direct*1000, 3))
    return primes, found


def small_orientations():
    primes = tested = accepted = 0
    for u in range(3, 8):
        for b in (1, 5, 7):
            p = 1+10*(b << u)**2
            if p > 10000 or not fmpz(p).is_prime():
                continue
            primes += 1
            root = int(fmpz(5).sqrtmod(p))
            hits = [[0, 0] for _ in range(u)]
            for base in range(1, p):
                seen = [False, False]
                rows = list(trajectory(p, base, 5*b, 1, u))
                for t, ((x, y), (z, w), (a, c)) in enumerate(reversed(rows)):
                    for i, s in enumerate((root, -root)):
                        assert (x+s*y) % p or (z+s*w) % p
                        seen[i] |= (a+s*c) % p == 0
                        hits[t][i] += int(seen[i])
                tested += 1
                accepted += any(seen)
            for t, counts in enumerate(hits):
                expected = (p-1)//2 - (p-1)//(4**(t+1))
                assert counts == [expected]*2
            print("Per orientation for each window", p, hits)
    print("Tiny prime controls, nonzero seeds, either orientation", primes, tested, accepted)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Verification requires assertions")
    ctx.threads = 1
    parameters()
    small_orientations()
    pool = set()
    for base in (2, 3, 5, 6):
        height_check(base)
        primes, hits = run_batch(5005, 50, (1, 7, 11, 13, 77, 91, 143, 1001), base)
        pool.update(hits)
    print("Unique hits", len(pool), "of", len(primes))
