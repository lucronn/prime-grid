"""Literal permutations and local order predictions for conic_sign.md."""

from collections import Counter
from itertools import product
from math import gcd, isqrt, prod

from binary_rank import timed
from character import jacobi
from dyadic import prove
from dyadic_check import replay
from overlap_check import factor
from structure import primes_through


def mask(length):
    """Bit s-1 marks divisibility by 2^s for 1 <= s <= 8."""
    return min((length & -length)-1, 255)


def cycles(domain, step):
    unseen = set(domain)
    result = Counter()
    while unseen:
        start = point = unseen.pop()
        length = 1
        point = step(point)
        while point != start:
            unseen.remove(point)
            point = step(point)
            length += 1
        result[length] += 1
    return result


def parity(counts):
    bits = 0
    for length, count in counts.items():
        if count % 2:
            bits ^= mask(length)
    return bits


def vector_parity(n):
    """B on the whole grid, including nonprimitive and zero vectors."""
    seen = bytearray(n*n)
    bits = 0
    for start in range(n*n):
        if seen[start]:
            continue
        pos = start
        length = 0
        while not seen[pos]:
            seen[pos] = 1
            r, s = divmod(pos, n)
            pos = ((3*r+s) % n)*n + (3*(r+s)) % n
            length += 1
        assert pos == start
        bits ^= mask(length)
    return bits


def local_vector(parts):
    result = 0
    for p, e in parts:
        if e % 2 and jacobi(6, p) == -1:
            result ^= mask(p-1 if jacobi(3, p) == 1 else p*p-1)
    return result


def scalar(parts, a):
    bits = 0
    for p, e in parts:
        if e % 2 and jacobi(a, p) == -1:
            bits ^= mask(p-1)
    return bits


def local_conic(parts):
    if len(parts) != 1:
        return 0
    p = parts[0][0]
    return mask(p-jacobi(3, p)) if jacobi(6, p) == -1 else 0


def local_diagonal(parts):
    if len(parts) != 1:
        return 0
    p = parts[0][0]
    return mask(p-1) if jacobi(3, p) == -1 else 0


def crt_lines(n, parts):
    charts = []
    for p, e in parts:
        q = p**e
        projector = (n//q)*pow(n//q, -1, q) % n
        local = [(r*projector, projector) for r in range(q)]
        local.extend((projector, s*projector) for s in range(0, q, p))
        charts.append(local)
    for choice in product(*charts):
        yield sum(r for r, s in choice) % n, sum(s for r, s in choice) % n


def unit_orbits(n, units):
    line = {}
    for r in range(n):
        for s in range(n):
            if (r, s) in line or gcd(r, s, n) > 1:
                continue
            for u in units:
                line[r*u % n, s*u % n] = (r, s)
    return line


def conic_point(n, r, s):
    inverse = pow(s*s-3*r*r, -1, n)
    return (s*s+3*r*r)*inverse % n, 2*r*s*inverse % n


def check_geometry(n, parts, counts):
    conic = {(x, y) for x in range(n) for y in range(n)
             if (x*x-3*y*y-1) % n == 0}
    assert len(conic) == prod(p**(e-1)*(p-jacobi(3, p)) for p, e in parts)

    def translate(point):
        x, y = point
        return (2*x+3*y) % n, (x+2*y) % n

    conic_cycles = cycles(conic, translate)
    assert parity(conic_cycles) == local_conic(parts)
    fixed_j = sum(y == 0 for x, y in conic)
    fixed_mj = sum(translate((x, -y)) == (x, y) for x, y in conic)
    assert fixed_j == 1 << len(parts)
    assert fixed_mj == sum((6*y*y-1) % n == 0 for y in range(n))
    assert (fixed_j+fixed_mj)//2 % 2 == parity(conic_cycles) & 1

    units = {u for u in range(n) if gcd(u, n) == 1}
    line = unit_orbits(n, units)
    full = set(line.values())
    by_crt = list(crt_lines(n, parts))
    assert len(full) == len(by_crt) == prod(p**(e-1)*(p+1) for p, e in parts)
    assert full == {line[point] for point in by_crt}
    assert len(line) == len(full)*len(units)

    def act(point):
        r, s = point
        return line[(3*r+s) % n, 3*(r+s) % n]

    def diagonal(point):
        r, s = point
        return line[3*r % n, s]

    regular = {(r, s) for r, s in full if gcd(s*s-3*r*r, n) == 1}
    image = {pt: conic_point(n, *pt) for pt in regular}
    assert len(image) == len(conic) and set(image.values()) == conic
    assert all(image[act(pt)] == translate(image[pt]) for pt in regular)
    assert cycles(regular, act) == conic_cycles
    omitted = cycles(full-regular, act)
    assert all(count % 2 == 0 for count in omitted.values())
    assert cycles(full, act) == conic_cycles+omitted
    affine = {line[r, 1] for r in range(n) if gcd(1-3*r*r, n) == 1}
    assert len(affine) == prod(p**(e-1)*(p-1-jacobi(3, p)) for p, e in parts)
    assert affine < regular and line[1, 0] in regular-affine

    diag = parity(cycles(full, diagonal))
    assert diag == local_diagonal(parts)
    assert diag == parity(cycles(units, lambda x: 3*x % n))
    assert diag & 1 == sum(n < 6*x < 2*n for x in units) % 2
    charts = {(r, s) for r, s in full if r in units or s in units}
    assert len(charts) == 2*n-len(units)

    def invert(point):
        return line[point[1], point[0]]

    missing = full-charts
    assert all(invert(pt) != pt for pt in missing)
    if n % 24 == 7:
        assert fixed_mj == 0
        assert parity(cycles(charts, invert)) == 1
        assert len(missing) % 4 == 2*(len(parts) > 1)
        assert parity(cycles(full, invert)) == local_conic(parts) & 1
        assert parity(cycles(full, lambda pt: line[-2*pt[0] % n, 3*pt[1] % n])) & 1 == 0
        counts["7 mod 24"] += 1

    counts["conic points"] += len(conic)
    counts["projective lines"] += len(full)
    counts["omitted lines"] += len(full-regular)
    counts["missing from both charts"] += len(missing)
    counts["affine plus infinity deficit"] += len(regular)-len(affine)-1


def check_vectors(n, parts, counts):
    vectors = vector_parity(n)
    six = parity(cycles(range(n), lambda x: 6*x % n))
    assert vectors == local_vector(parts) and six == scalar(parts, 6)
    for level in range(3, 8):
        bit = ((vectors >> level) ^ (six >> (level-1))) & 1
        expected = sum(e for p, e in parts if (p+1) % (1 << level) == 0
                       and jacobi(3, p) == -1) % 2
        assert bit == expected
        counts["combined hits"] += bit
        counts["combined comparisons"] += 1
    counts["vectors"] += n*n


def geometry():
    counts = Counter()
    primes = primes_through(255)
    for n in range(5, 256):
        if gcd(n, 6) != 1:
            continue
        parts = factor(n, primes)
        check_geometry(n, parts, counts)
        check_vectors(n, parts, counts)
        counts["rings"] += 1
        counts["repeated"] += any(e > 1 for p, e in parts)
    print("literal enumeration", dict(counts))


def compare():
    costs = Counter()
    with timed(costs, "common"):
        candidates = {}
        base = primes_through(64)
        for n in range(7, 12, 2):
            for k in range(1, 65, 3):
                candidates.setdefault((k << n)-1, (n, k))
        pool = [v for v in candidates if all(v % p for p in base)]
    kept = {"uniform": pool}
    with timed(costs, "TF997"):
        extra = [p for p in primes_through(997) if p > 64]
        kept["TF997"] = [v for v in pool if all(v == p or v % p for p in extra)]
    with timed(costs, "factorization"):
        trial = primes_through(isqrt(max(pool)))
        factors = {v: factor(v, trial) for v in pool}
    with timed(costs, "factor"):
        positive = [v for v in pool if factors[v] == [(v, 1)]]
        kept["factor"] = positive
    for method in (local_conic, local_diagonal):
        name = method.__name__
        with timed(costs, name):
            kept[name] = [v for v in pool if method(factors[v]) & 1]
        assert kept[name] == positive
    print("distinct, TF64, prime", len(candidates), len(pool), len(positive))
    for name, selected in kept.items():
        with timed(costs, name):
            hits = [v for v in selected if prove(*candidates[v])]
            assert all(replay(*candidates[v]) for v in hits)
        assert hits == positive
        seconds = costs["common"]+costs[name]
        if name not in ("uniform", "TF997"):
            seconds += costs["factorization"]
        print(name, "tests, hits, lift, seconds", len(selected), len(hits),
              len(pool)/len(selected), seconds)
    print("phase seconds", dict(costs))


if __name__ == "__main__":
    geometry()
    compare()

