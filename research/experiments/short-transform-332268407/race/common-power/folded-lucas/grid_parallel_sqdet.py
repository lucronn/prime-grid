"""Check signed cycle determinants using raw orbits, dense matrices and factorizations."""
from math import gcd, lcm, prod
from time import process_time

from flint import ctx, fmpz, fmpz_mat, nmod_mat, nmod_poly

from grid_parallel_sqgenerate import endpoint
from grid_parallel_sqjoint import halves


def blocks(n, root):
    """Eliminate quotient cycles directly, marking all twelve lifts once."""
    powers = [pow(root, j, n) for j in range(12)]
    assert pow(root, 12, n) == 1
    assert all(gcd(y-1, n) == 1 for y in powers[1:])
    marked = bytearray(n)
    for x in range(1, n):
        if marked[x]:
            continue
        twists = {x*t % n: j for j, t in enumerate(powers)}
        y, length = x, 0
        while not marked[y]:
            for t in powers:
                marked[y*t % n] = 1
            y = 5*y % n
            length += 1
        yield length, twists[y]


def dense(n, root, cycles):
    # Independently enumerate canonical representatives in ascending order.
    m = (n-1)//12
    lookup = {}
    reps = []
    for x in range(1, n):
        if x in lookup:
            continue
        for k in range(12):
            lookup[x*pow(root, k, n) % n] = (len(reps), k)
        reps.append(x)
    assert len(reps) == m
    signed = fmpz_mat(m, m)
    twisted = nmod_mat(m, m, 13)
    for i, x in enumerate(reps):
        j, k = lookup[5*x % n]
        signed[i, i] = 1
        signed[j, i] -= (-1)**k
        twisted[j, i] = pow(2, k, 13)
    assert signed.det() == prod(1-(-1)**k for _, k in cycles)
    poly = nmod_poly([0, 1], 13)
    assert twisted.charpoly() == prod(poly**d-pow(2, k, 13) for d, k in cycles)


def controls():
    for n in (13, 37, 13*37, 13**2, 37*61):
        root = next(t for t in range(2, n) if (t**4-t*t+1) % n == 0)
        cycles = list(blocks(n, root))
        dense(n, root, cycles)
    for r, v in ((1, 0), (1, 2), (2, 1)):
        u = 3**r << v
        n = 1+36*u**4
        root = endpoint(u)*pow(2, -1, n) % n
        m = (n-1)//12
        prime = bool(fmpz(n).is_prime())
        assert (pow(5, m, n) == root) == prime
        start = process_time()
        cycles = list(blocks(n, root))
        elapsed = process_time()-start
        assert sum(d for d, _ in cycles) == m
        if u == 3:
            dense(n, root, cycles)
        assert (cycles == [(m, 1)]) == prime
        sign_det = prod(1-(-1)**k for _, k in cycles) % 4
        assert sign_det == 2*int(prime)
        z = 6 if (1 << (4*v+2)) > 3**(4*r+2) else 2
        field_det = prod(1-pow(z, k, 7) for _, k in cycles) % 7
        assert (field_det*pow(1-z, -1, 7)) % 7 == int(prime)
        print("N, quotient size, cycles, first, signed mod 4, CPU",
              n, m, len(cycles), cycles[0], sign_det, round(elapsed, 5))


def separation():
    pairs = positives = composites = 0
    for height in range(7, 32, 2):
        groups = halves(height)
        candidates = [int(item.n) for item in groups[2]+groups[3]]
        for n in candidates:
            factors = [(int(p), e) for p, e in fmpz(n).factor()]
            assert prod(p**e for p, e in factors) == n
            if min(p for p, _ in factors) <= 256:
                continue
            exponent = lcm(*((p-1)*p**(e-1) for p, e in factors))
            prime = bool(fmpz(n).is_prime())
            for target in candidates:
                assert (exponent % (target-1) == 0) == (prime and target == n)
                pairs += 1
            positives += int(prime)
            composites += int(not prime)
    print("Pairs, prime sources, composite sources", pairs, positives, composites)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    ctx.threads = 1
    controls()
    separation()
