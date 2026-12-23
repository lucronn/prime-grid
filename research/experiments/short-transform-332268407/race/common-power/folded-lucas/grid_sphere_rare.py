"""Exact rare-residue search on the sphere tree by a middle-block product."""
from collections import defaultdict
from math import gcd, isqrt, prod
from statistics import median
from time import process_time

from flint import ctx, fmpz

from grid_sphere_lucas import certify
from grid_sphere_tree import tree
from grid_translate_family import E, R


def dot(a, b):
    return a[0]*b[0]+3*a[1]*b[1]+a[2]*b[2]


def normals(depth):
    """Pull back the endpoint through the suffix in reverse sign order."""
    if not depth:
        yield (0, 0, 1)
        return
    for x, y, z in normals(depth-1):
        yield (3*y+z, z-y, 2*x)
        yield (-3*y-z, z-y, 2*x)


def image(matrix, point):
    """Ordinary integer matrix acting on coordinates (2u,y,z)."""
    x, y, z = point
    return tuple(a*x+b*y+c*z for a, b, c in matrix)


def middles(depth):
    """All products of the middle block. Each matrix is given by its rows."""
    if not depth:
        yield ((1, 0, 0), (0, 1, 0), (0, 0, 1))
        return
    for a, b, c in middles(depth-1):
        first = tuple(2*v for v in c)
        for sign in (-1, 1):
            second = tuple(sign*u-v for u, v in zip(a, b))
            third = tuple(sign*u+3*v for u, v in zip(a, b))
            yield first, second, third


def record(table, z, common):
    """Count and sum of coordinate gcds. A prime gives precisely (1,1)."""
    count, total = table.get(z, (0, 0))
    table[z] = count+1, total+common


def rare(m, r, k=None):
    """Exact counts for z=1 modulo 2^r, via a middle block of length k."""
    if k is None:
        k = max(1, m//3-2)
    if not (1 <= k <= m-2 and k+4 <= r <= m):
        raise ValueError("Expected 1 <= k <= m-2 and k+4 <= r <= m")
    a = (m-k)//2
    b = m-k-a
    modulus = 1 << (k+4)
    mask = modulus-1
    stride = 1 << r
    scale = 1 << (2*b)
    prefixes = [(2*u, y, z) for u, y, z in tree(a)]
    rows = list(normals(b))
    results = {}
    matches = 0
    for matrix in middles(k):
        base = image(matrix, (2, 1, 5))
        pivot = base[0]+3*base[1]
        index = defaultdict(list)
        for prefix in prefixes:
            point = image(matrix, prefix)
            index[(point[0]+3*point[1]) & mask].append(point)
        for row in rows:
            # z = 1 mod 2^(k+4) iff the two odd keys multiply to pivot.
            key = (pivot*pow(dot(row, base), -1, modulus)) & mask
            group = index.get(key, ())
            matches += len(group)
            for point in group:
                z = dot(point, row)
                if (z-1) % stride:
                    continue
                common = gcd(*(scale*x-z*y for x, y in zip(point, row)))
                record(results, z, common)
    visits = (len(prefixes)+len(rows)) << k
    return results, visits, matches


def sharpness():
    """Test every entry of small endpoint tables and a sharp minor in each."""
    total = minors = 0
    for a, k, b in ((1, 1, 1), (2, 4, 3), (3, 6, 4), (4, 5, 2)):
        prefixes = [(2*u, y, z) for u, y, z in tree(a)]
        rows = list(normals(b))
        modulus = 1 << (k+4)
        for matrix in middles(k):
            base = image(matrix, (2, 1, 5))
            pivot = base[0]+3*base[1]
            points = [image(matrix, p) for p in prefixes]
            for point in points:
                for row in rows:
                    product = (point[0]+3*point[1])*dot(row, base)
                    assert (dot(point, row)*pivot-product) % modulus == 0
                    total += 1
            left, right = points[:2]
            upper, lower = rows[:2]
            det = dot(left, upper)*dot(right, lower)-dot(left, lower)*dot(right, upper)
            assert det % (2*modulus) == modulus
            minors += 1
    print("Rank-one identities and sharp minors", total, minors)


def direct(m, r):
    answers = {}
    histogram = defaultdict(int)
    stride = 1 << r
    for u, y, z in tree(m):
        order = ((z-1) & (1-z)).bit_length()-1 if z != 1 else m+2
        histogram[order] += 1
        if (z-1) % stride == 0:
            record(answers, z, gcd(u, y))
    return answers, histogram


def independent(m, r, results):
    """For each possible target, compare multiplicity, parity and primality."""
    power = 1 << (2*m+3)
    bound = isqrt(power)
    lo = -((bound+1) >> r)
    hi = (bound-1) >> r
    checked = primes = 0
    for j in range(lo, hi+1):
        z = 1+(j << r)
        count, total = results.get(z, (0, 0))
        if not z % 3:
            assert count == 0
            continue
        n = fmpz(power-z*z)
        factors = n.factor()
        ways = prod(e+1 for p, e in factors if p % 3 == 1)
        if any(p % 3 == 2 and e % 2 for p, e in factors):
            ways = 0
        assert 2*count == ways
        assert count % 2 == prod(e+1 for _, e in factors)//2 % 2
        assert ((count, total) == (1, 1)) == bool(n.is_prime())
        checked += 1
        primes += (count, total) == (1, 1)
    return checked, primes


def small():
    joins = checked = primes = 0
    for m in range(8, 17):
        r = m-3
        expected, histogram = direct(m, r)
        for k in range(1, min(r-4, 5)+1):
            answers, _, matches = rare(m, r, k)
            assert answers == expected
            assert matches == sum(c for t, c in histogram.items() if t >= k+4)
            joins += 1
        cases, hits = independent(m, r, expected)
        checked += cases
        primes += hits
    print("Direct joins, external label checks, primes", joins, checked, primes)


def measurement():
    for m in (12, 15, 18, 20, 24, 27):
        r = m-3
        start = process_time()
        results, visits, matches = rare(m, r)
        elapsed = process_time()-start
        checked, primes = independent(m, r, results)
        timing = "-"
        if m <= 20:
            start = process_time()
            direct_results = {}
            stride = 1 << r
            for u, y, z in tree(m):
                if (z-1) % stride == 0:
                    record(direct_results, z, gcd(u, y))
            timing = round(1000*(process_time()-start), 3)
            assert direct_results == results
        print("m, leaves, visits, exact dots, target leaves, checked, primes, join/full ms",
              m, 1 << m, visits, matches, sum(c for c, _ in results.values()),
              checked, primes, round(1000*elapsed, 3), timing)


def compare_certificates():
    """Same requested odd labels on both paths at fixed and maximum eligible width."""
    for m in (20, 27):
        for b in (4, (m-1)//3):
            r = m-b+1
            limit = isqrt(2 << (2*b))
            labels = [j for j in range(-limit, limit+1) if j % 2 and (1+(j << r)) % 3]
            lucas_times = []
            joined = []
            for _ in range(5):
                start = process_time()
                table, _, _ = rare(m, r)
                result = [j for j in labels if table.get(1+(j << r)) == (1, 1)]
                joined.append(process_time()-start)
                start = process_time()
                direct_primes = [j for j in labels if certify(r, b, j)]
                lucas_times.append(process_time()-start)
                assert result == direct_primes
            reference = [j for j in labels if fmpz((1 << (2*m+3))-(1+(j << r))**2).is_prime()]
            assert result == reference
            print("Depth, b, labels, primes, median join and Lucas ms",
                  m, b, len(labels), len(result), round(1000*median(joined), 3),
                  round(1000*median(lucas_times), 3))


def scale_check():
    m = (E-3)//2
    assert m == R+26 == 166_096_419
    k = m//3-2
    a = (m-k)//2
    length_bits = m-k-1
    assert m == 2*a+k and E == 3*length_bits
    assert k+4 <= R and length_bits+1 < 1 << 27
    print("Depth, a, k, visit exponent, candidate exponent",
          m, a, k, a+k+1, length_bits+3+64*27)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    sharpness()
    small()
    measurement()
    compare_certificates()
    scale_check()
    print("CPU seconds", round(process_time()-start, 4))
