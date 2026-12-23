"""The angular boundary left by the p-screen and a genuine size cut."""

from collections import Counter
from math import gcd, isqrt
from time import process_time

from flint import fmpz

from quadratic_line_radius_strip_anchored import labels, marker
from quadratic_line_radius_strip_crossing import positive
from quadratic_line_radius_strip_crossing_lift import primitive
from structure import primes_through


def centers(limit, prime_limit=401):
    for p in primes_through(prime_limit):
        if p % 24 != 13:
            continue
        (a, b), = positive(p)
        for e in (1, 2):
            x, _ = primitive(a, b, e)
            for v in range(1, p, 2):
                k = p**e*v
                if k > limit:
                    break
                A = p**(2*e+1)+3*k*k
                if v % 3 and A % 16 == 8:
                    signed = x if k % 4 == 1 else -x
                    image = abs(signed+k)//2
                    assert image % p
                    yield p, e, v, k, image, A


def fits(center, X):
    p, e, _, k, image, A = center
    return (51**2*X < 10000*k*k < 54**2*X and A < X
            and 2*p**(2*e+1) < X < 2*(A-3*image*image))


def projected(A, u, X, modulus):
    n = A-3*u*u
    if 2*n <= X:
        return 0
    return (1 | ((n % 27 == 1) << 1) | ((n % 27 == 1 and u % 7 != 0) << 2)
            | ((n % 81 == 1) << 3) | ((n % modulus == 1) << 4))


def below_threshold(a, b, gap):
    # b < |a - sqrt(gap/6)|, by a signed comparison then squaring.
    difference = 6*(a*a-b*b)+gap
    return difference > 0 and difference*difference > 24*a*a*gap


def odd_pairs(s):
    # Tiny slices only. With s = 2 mod 8 the factor above two occurs once.
    points = {(1, 1)}
    for prime, exponent in fmpz(s//2).factor():
        q = int(prime)
        if q % 4 == 3:
            if exponent % 2:
                return set()
            scale = q**(exponent//2)
            points = {(x*scale, y*scale) for x, y in points}
            continue
        r, c = q, int(fmpz(-1).sqrtmod(q))
        while c*c > q:
            r, c = c, r % c
        d = isqrt(q-c*c)
        assert c*c+d*d == q
        for _ in range(exponent):
            points = {(x*c-y*t, y*c+x*t) for x, y in points for t in (d, -d)}
    return {tuple(sorted((abs(x), abs(y)))) for x, y in points}


def boundary(center, X, modulus, stats):
    p, _, _, _, _, A = center
    answer = 0
    m = A//4
    for a in range(2 if m % 8 == 2 else 4, isqrt(m)+1, 4):
        if a % 3 == 0:
            continue
        s = (m-a*a)//3
        assert s % 8 == 2
        last = isqrt(s//2)
        pairs = odd_pairs(s)
        stats["slices"] += 1
        stats["candidate pairs"] += (last+1)//2
        if X < 3**20:
            brute = set()
            for b in range(1, last+1, 2):
                z = isqrt(s-b*b)
                if b*b+z*z == s:
                    brute.add((b, z))
            assert pairs == brute
        for b, z in pairs:
            assert b*b+z*z == s
            stats["unordered"] += 1
            if b == z:
                assert gcd(gcd(a, b), p) == p
                stats["diagonals"] += 1
            if a % p == b % p == z % p == 0:
                stats["scaled out"] += 1
                continue
            assert a and b < z and z % 2
            pair1 = projected(A, a-b, X, modulus) ^ projected(A, a+b, X, modulus)
            pair2 = projected(A, a-z, X, modulus) ^ projected(A, a+z, X, modulus)
            contribution = pair1 ^ pair2
            answer ^= contribution
            gap = 2*A-X
            split = below_threshold(a, b, gap) and not below_threshold(a, z, gap)
            assert split == (contribution & 1)
            stats["geometric crossings"] += split
            stats["projected crossings"] += bool(contribution & 4)
            stats["projection outside geometry"] += bool(contribution & 4) and not split
    return answer


def check(center, X, modulus, stats):
    p, e, v, _, image, A = center
    assert fits(center, X)
    start = process_time()
    actual = boundary(center, X, modulus, stats)
    stats["boundary us"] += round(1e6*(process_time()-start))
    start = process_time()
    expected = whole = 0
    for u, n in labels(A):
        if u % p == 0:
            continue
        bit = marker(n)
        whole ^= bit
        filters = projected(A, u, X, modulus)
        if filters:
            stats["in band rows"] += 1
            if bit:
                expected ^= filters
    stats["direct us"] += round(1e6*(process_time()-start))
    assert whole == 1 and actual == expected
    image_mask = projected(A, image, X, modulus)
    stats["cases"] += 1
    stats["wrong image"] += (image_mask ^ expected).bit_count()
    stats["wrong in band"] += (expected & 1) == 0
    print("X, p, e, v, image, direct and image masks", X, p, e, v, image, expected, image_mask)
    return expected


def adjacent():
    for center in centers(4500):
        p, _, _, _, image, A = center
        if (A-3*image*image) % 27 != 1 or image % 7 == 0:
            continue
        for u, n in labels(A):
            if n % 27 != 1 or gcd(u, 7*p) != 1:
                continue
            if fits(center, 2*n-1) and fits(center, 2*n+1) and marker(n):
                return center, u, n
    raise AssertionError("no adjacent witness")


def projected_powers():
    for h, bound in ((8, 757), (9, 1621), (9, 2053)):
        X = 3**(3*h-1)
        for center in centers(isqrt(X), bound):
            p, e, v, k, image, A = center
            if p != bound or e != 1 or 2*v >= p or 8*A >= 7*X:
                continue
            if not fits(center, X) or projected(A, image, X, 81) & 4 == 0:
                continue
            assert p % 27 == 1 and p % 16 == 5 and k % 3
            full = cut = rows = 0
            for start in (k % 18, -k % 18):
                for u in range(start, isqrt((A-1)//3)+1, 18):
                    if u % p == 0:
                        continue
                    n = A-3*u*u
                    assert n % 27 == 1
                    rows += 1
                    if marker(n):
                        mask = 1 | ((u % 7 != 0) << 1)
                        full ^= mask
                        if X < 2*n:
                            cut ^= mask
            print("Projected X, p, v, image, rows, full, cut", X, p, v, image, rows, full, cut)


def local():
    checks = 0
    for w in range(1, 27):
        if w % 3 == 0:
            continue
        good = 0
        for z in (1, 2, 4, 5, 7, 8):
            x, = [j for j in range(27) if (j*j+12*z*z-1) % 27 == 0 and (j+w) % 3 == 0]
            a = (x+3*w)*pow(4, -1, 27) % 27
            if (a-w-z) % 9 and (a-w+z) % 9:
                assert (2*a-w) % 3 == 0
                assert all(((a+j)**2-w*w) % 9 for j in (z, -z))
                good += 1
        assert good == 4
    for q in primes_through(251)[2:]:
        squares = {z*z % q for z in range(1, q)}
        inverse = pow(12, -1, q)
        for right in range(1, q):
            choices = sum((right-x*x)*inverse % q in squares for x in range(q))
            assert 2*choices >= q-3
            checks += 1
    print("Local unit classes at three and other primes", 18, checks)


if __name__ == "__main__":
    local()
    total = Counter()
    for h in (5, 6):
        X = 3**(3*h-1)
        for data in centers(isqrt(X)):
            if fits(data, X):
                check(data, X, 3**(h+1), total)
    print("Power endpoints", dict(total))
    total = Counter()
    data, parameter, label = adjacent()
    left = check(data, 2*label-1, 729, total)
    right = check(data, 2*label+1, 729, total)
    assert (left ^ right) & 7 == 7
    print("Adjacent edges, changed parameter and label", parameter, label, dict(total))
    total = Counter()
    X = 3**20
    for data in centers(isqrt(X), 1201):
        if fits(data, X):
            check(data, X, 3**8, total)
    print("Fresh power", dict(total))
    projected_powers()
