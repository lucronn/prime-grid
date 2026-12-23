"""Check local edge signatures in the actual two periods without traversing them."""

from hashlib import sha256
from math import gcd, isqrt, prod
from struct import pack
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_cycles import direct
from proth_diffusion_half import endpoints
from proth_diffusion_walk import EXPONENT


def rotate(x, y):
    """Swap the two primes above 29 in a Gaussian integer of valuation one."""
    sign = 1 if (21*x-20*y) % 29 == 0 else -1
    u, rem_x = divmod(21*x-sign*20*y, 29)
    v, rem_y = divmod(21*y+sign*20*x, 29)
    assert rem_x == rem_y == 0 and gcd(x, y) == gcd(u, v)
    return abs(u), abs(v)


def check_rotation():
    pairs = 0
    factors = {}
    for r in range(3, 16):
        target = 58 << (2*r)
        root = isqrt(target)
        ceiling = (isqrt(4*target)+1)**2-4*target
        paths = {}
        for h in (1, 29):
            (a, b), stop = endpoints(root, h)
            points = set()
            while (a, b) != stop:
                b = ((root+b)//a)*a-b
                c = (target-b*b)//a
                gap = abs(a-c)
                if gap % 2 and gap*gap < ceiling:
                    x, y = a+c, 2*b
                    assert min(x, y) > gap
                    assert (x*x+y*y) % 29 == gap*gap % 29
                    if gap % 29 == 0:
                        u, v = rotate(x, y)
                        assert rotate(u, v) == (x, y)
                        assert (v-y) % 8 == 4
                        points.add((gap, x, y))
                a = c
            paths[h] = points
        assert {(g, *rotate(x, y)) for g, x, y in paths[1]} == paths[29]
        pairs += len(paths[1])
        n = 4*target+1
        points = sorted(direct(n))
        if len(points) > 1:
            (x, y), (u, v) = points
            divisors = [n//gcd(n, x*u+y*w, x*w-y*u) for w in (v, -v)]
            assert min(divisors) > 1 and prod(divisors) == n
            factors[r] = divisors
    print("Pairs of gaps exchanged between paths", pairs)
    print("Unit-gap rotation denominators", factors)


def split_primes(limit):
    for p in range(3, limit, 2):
        if fmpz(p).is_prime() and pow(58, (p-1)//2, p) == 1:
            yield p


def target_residues(r, primes, modulus):
    root, gap = (fmpz(58) << (2*r)).sqrtrem()
    assert 0 < gap <= 2*root and gap.bit_length() == 166_096_405
    twice_root = 2*root + int(4*gap > 4*root+1)
    ceiling_gap = (twice_root+1-2*root)*(twice_root+1+2*root)-4*gap
    print("Bits to the next square above 4L", ceiling_gap.bit_length())
    assert root % 116 == 39 and (primes[-1]**2+1)**2 < gap
    for p in (1_000_000_007, 1_000_000_009):
        assert (int(root % p)**2+int(gap % p)) % p == 58*pow(2, 2*r, p) % p
    root = int(root % (29*modulus*prod(primes)))
    return root


def required(m, both):
    # A genuine unit gap has exactly one odd lead, and an even middle.
    assert m & (m-1) == 0 and m >= 8
    return {(a, b, k, j) for a in range(1, m, 2) for b in range(0, m, 2)
            if (a*(a+1)+b*b) % m == 0 or (a*(a-1)+b*b) % m == 0
            for k in range(m) for j in range(m if both else 1)}


def candidates(r, root, primes, modulus):
    # Solve for the distance s=B-b at p and q, then join by CRT.
    data = []
    for p in primes:
        y = int(fmpz(58).sqrtmod(p))*pow(2, r, p) % p
        assert y*y % p == 58*pow(2, 2*r, p) % p
        data.append((p, (root//modulus) % p, ((root-y) % p, (root+y) % p)))
    low = root % modulus
    residue = root % 29
    for i, (p, up, sp) in enumerate(data):
        for q, uq, sq in data[:i]:
            a = p*q
            scale = p*pow(p, -1, q)
            top = low+modulus*((up+scale*(uq-up)) % a)
            for sp0 in sp:
                for sq0 in sq:
                    s = (sp0+scale*(sq0-sp0)) % a
                    b = (low-s) % modulus
                    # Keep only gaps coprime to 29, outside the paired subset.
                    if b % 2 or (a*a+(residue-s)**2) % 29 == 0:
                        continue
                    digit = ((2*top-s)//a) % modulus
                    yield a, s, b, digit


def search(r, root, primes, wide, narrow):
    single = required(wide, False)
    double = required(narrow, True)
    assert len(single) == wide**2 and len(double) == narrow**3
    print("Required local signatures", len(single), len(double))
    witnesses = {}
    for count, (a, s, b, k) in enumerate(candidates(r, root, primes, wide), 1):
        key = (a % wide, b, k, 0)
        if key in single:
            single.remove(key)
            witnesses[(wide, *key)] = (a, s)
        # The reflected digit is floor(a/(s+theta)), where 0<theta<1.
        # Keep only witnesses where the two rational bounds agree.
        if s and a//s == a//(s+1):
            key = (a % narrow, b % narrow, k % narrow, (a//s) % narrow)
            if key in double:
                double.remove(key)
                witnesses[(narrow, *key)] = (a, s)
        if not single and not double:
            break
    print("Even middles checked, missing single and double", count, len(single), len(double))
    assert not single and not double
    return witnesses


def audit(r, root, witnesses, wide, narrow):
    # Rebuild each edge directly from B mod a*m and L mod a*m.
    digest = sha256()
    for key, (a, s) in sorted(witnesses.items()):
        m, a0, b0, k0, j0 = key
        assert 0 <= s < a < 1 << 32
        reduced_root = root % (a*m)
        b = reduced_root-s
        c, rest = divmod(58*pow(2, 2*r, a*m)-b*b, a)
        assert rest == 0 and (a % m, b % m) == (a0, b0)
        assert (c-a) % m in (1, m-1)
        assert (a*a+((root-s) % 29)**2) % 29
        assert (reduced_root+b)//a % m == k0
        if m == narrow:
            assert s and a//s == a//(s+1) and a//s % m == j0
        else:
            assert m == wide and j0 == 0
        digest.update(pack("<5BII", *key, a, s))
    print("Verified witnesses, SHA-256", len(witnesses), digest.hexdigest())


def main():
    ctx.threads = 1
    start = process_time()
    check_rotation()
    r = (EXPONENT-3)//2
    wide, narrow = 64, 8
    primes = list(split_primes(32_768))
    root = target_residues(r, primes, wide)
    print("Split primes and root CPU seconds", len(primes), round(process_time()-start, 4))
    witnesses = search(r, root, primes, wide, narrow)
    audit(r, root, witnesses, wide, narrow)
    print("Total CPU seconds", round(process_time()-start, 4))


if __name__ == "__main__":
    main()
