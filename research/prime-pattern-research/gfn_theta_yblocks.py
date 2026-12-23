"""Farey edge counts, exact contact relations and physical word filters."""

from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from math import gcd, isqrt, prod

from flint import fmpz

from structure import progression_primes


def tree(limit):
    edges = defaultdict(list)
    pending = [(1, 1, 0, 1, "")]
    while pending:
        d, c, a, b, path = pending.pop()
        x = d*c+a*b
        if x > limit:
            continue
        assert d*b-a*c == 1 and 0 <= a <= d and 0 < b <= c
        assert c*d > a*b
        if not x % 2:
            edges[x].append((d, c, a, b, path))
        # Only the shorter contact tests need the literal word.
        pending.append((d, c+d, a, a+b, path+"0" if x <= 128 else ""))
        pending.append((d+c, c, a+b, b, path+"1" if x <= 128 else ""))
    return edges


def circles(x):
    points = set()
    for even in range(2, x+1, 2):
        rem = x*x+1-even*even
        odd = isqrt(rem)
        if odd*odd != rem:
            continue
        t, m = (odd-1)//2, (x-even)//2
        if m == 0:
            edge = (1, x, 0, 1)
        else:
            a, b = gcd(t, m), gcd(t+1, m)
            d, c = (t+1)//b, t//a
            edge = (d, c, a, b)
        d, c, a, b = edge
        assert d*b-a*c == 1 and c*d-a*b == even and 2*a*c+1 == odd
        points.add(edge)
    assert len(points) == sum((x*x+1) % d == 0 for d in range(1, x+1))
    return points


def check_edges():
    edges = tree(4096)
    tests = list(range(2, 257, 2))
    for k in (2, 4, 8):
        powers = [b**k for b in range(2, 65, 2) if b**k <= 4096]
        tests.extend(powers)
        print("Power", k, "tested", len(powers))
    aggregates = []
    for k, multiplier, last in ((1, 2, 19), (2, 2, 19), (2, 4, 13)):
        xs = [(multiplier*y)**k for y in range(5, last+1, 2) if y % 3]
        tests.extend(xs)
        aggregate = sum(len(edges[x]) for x in xs) % 2
        assert aggregate == sum(len(edges[x])-1 for x in xs) % 2
        aggregates.append(aggregate)
    for x in sorted(set(tests)):
        direct = circles(x)
        assert len(direct) == len(edges[x])
        assert direct == {edge[:4] for edge in edges[x]}
        assert (1, x, 0, 1) in direct
    assert len(edges[2]) == 1 and len(edges[8]) > 1
    print("Distinct circles, paired rows", len(set(tests)), aggregates)
    return edges


def permanent(bits):
    a, b, c, d = 1, 0, 0, 1
    for bit in bits:
        if bit == "0":
            b += a
            d += c
        else:
            a += b
            c += d
    return a*d+b*c


def relative(first, second):
    _, _, _, _, a = first
    _, _, _, _, b = second
    shared = 0
    while shared < min(len(a), len(b)) and a[shared] == b[shared]:
        shared += 1
    u, v = sorted((a[shared:], b[shared:]))
    if not u:
        return permanent(v)
    assert u[0] == "0" and v[0] == "1"
    left = "".join("0" if bit == "1" else "1" for bit in u[:0:-1])
    return -permanent(left + "0" + v[1:])


def check_contacts(edges):
    small = [(x, edge) for x in range(2, 129, 2) for edge in edges[x]]
    # Use all small pairs including equal labels.
    counts = defaultdict(set)
    ancestor = crossed = equal = 0
    for (x, first), (y, second) in combinations(small, 2):
        d, c, a, b, _ = first
        f, g, h, j, _ = second
        p, q, r, s = b*f-c*h, b*g-c*j, d*h-a*f, d*j-a*g
        assert p*s-q*r == 1
        k = p*s+q*r
        assert k == relative(first, second)
        u, v = a*a+d*d, b*b+c*c
        assert y == p*q*u+k*x+r*s*v
        assert (p*q*u-r*s*v)**2 == 1+x*x+y*y-2*k*x*y-k*k
        if abs(k) > 1:
            counts[k].add((x, y))
            ancestor += k > 0
            crossed += k < 0
            equal += x == y
    repeated = [(k, sorted(pairs)) for k, pairs in counts.items() if len(pairs) > 1]
    assert ancestor and crossed and equal and repeated
    k, pairs = min(repeated, key=lambda entry: abs(entry[0]))
    print("Contacts, ancestor, crossed, equal", len(small)*(len(small)-1)//2,
          ancestor, crossed, equal, "repeated K", k, pairs[:2])


def square_test(k, residues):
    # The two nontrivial signs are retained separately.
    n = 1-k*k
    low = n & -n
    if low.bit_length() % 2 == 0 or (n//low) % 8 != 1:
        return False
    both = n+2-2*k
    if both % 3 == 2 or both % 65537 not in residues[65537]:
        return False
    for p in (5, 17, 257):
        valid = residues[p]
        if n % p not in valid and (n+1) % p not in valid and both % p not in valid:
            return False
    return True


def short_words(limit):
    residues = {p: {j*j % p for j in range(p)} for p in (5, 17, 257, 65537)}
    # Left-right reflection leaves K unchanged. Begin with U alone.
    pending = [(1, 0, 1, 2)]
    positive = set()
    negative = set()
    for_depth = defaultdict(set)
    while pending:
        depth, first, k, last = pending.pop()
        assert k*k-first*last == 1
        if k > 1:
            if square_test(k, residues):
                positive.add(k)
                for_depth[depth].add(k)
            if depth < limit and square_test(-k, residues):
                negative.add(-k)
                for_depth[depth+1].add(-k)
        if depth < limit:
            middle = first+last+2*k
            pending.append((depth+1, first, k+first, middle))
            pending.append((depth+1, middle, k+last, last))
    seen = set()
    for depth in range(1, limit+1):
        seen.update(for_depth[depth])
        if depth % 2 == 0:
            print("Depth, signs, touched bound", depth, len(seen), 2*len(seen))
    assert seen == positive | negative
    assert 40*len(seen) < 5394290
    print("Positive, negative, least surviving absolute K", len(positive),
          len(negative), min(map(abs, seen)))
    return seen


def physical():
    power = 1 << 21
    assert 2*power*1000 > 57*694*104805
    assert 2*40 < power and 80*power+23 < 88*power-21
    assert 4*power*2**13 == 2**36
    fibonacci = [0, 1]
    for _ in range(20):
        fibonacci.append(fibonacci[-2]+fibonacci[-1])
    assert 2*fibonacci[17]**2 < 2**40 and fibonacci[17] < 2**23
    primes = progression_primes(1 << 23, (1 << 40)-1)
    assert len(primes) == 9748 and primes[0] == 167772161
    assert fibonacci[17]**2+1 < primes[0]
    print("Endpoint fan lower exponent", 38*power-12-40*len(primes))


def gaussian_mul(a, b):
    x, y = a
    z, w = b
    return x*z-y*w, x*w+y*z


@lru_cache(maxsize=1024)
def prime_pair(p):
    a = 2
    while pow(a, (p-1)//2, p) == 1:
        a += 1
    x, y = p, pow(a, (p-1)//4, p)
    while y*y > p:
        x, y = y, x % y
    z = isqrt(p-y*y)
    assert y*y+z*z == p
    return y, z


@lru_cache(maxsize=1024)
def gaussian_pairs(n):
    assert n % 4 == 1
    factors = [(int(p), e) for p, e in fmpz(n).factor()]
    assert prod(p**e for p, e in factors) == n
    assert all(fmpz(p).is_prime() for p, _ in factors)
    points = [(1, 0)]
    for p, e in factors:
        if p % 4 == 3:
            if e % 2:
                return []
            points = [(x*p**(e//2), y*p**(e//2)) for x, y in points]
            continue
        base = prime_pair(p)
        powers = [(1, 0)]
        for _ in range(e):
            powers.append(gaussian_mul(powers[-1], base))
        options = [gaussian_mul(powers[j], (powers[e-j][0], -powers[e-j][1]))
                   for j in range(e+1)]
        points = [gaussian_mul(old, new) for old in points for new in options]
    result = []
    for x, y in points:
        assert x*x+y*y == n
        for a, b in ((x, y), (-x, -y), (y, -x), (-y, x)):
            if a > 0:
                result.append((a, b))
    assert len(set(result)) == len(result)
    return result


def length(p, q, r, s, limit):
    depth = 0
    while q and r and depth <= limit:
        if p >= q and r >= s:
            size = min(p//q, r//s)
            p -= size*q
            r -= size*s
        else:
            assert r <= s
            size = min(q//p, s//r)
            q -= size*p
            s -= size*r
        depth += size
    return depth+q+r


def frobenius(depth):
    small, large = 0, 1
    for _ in range(depth):
        small, large = large, small+large
    return large*large+2*small*small+(large-small)**2


def orthogonal(m, depth):
    bound = (frobenius(depth)-2)//(m*m)
    half = m//2
    targets = defaultdict(list)
    for j in range(1, isqrt(bound)+1):
        for i in range(0, isqrt(bound-j*j)+1):
            targets[i*i+j*j].append((i, j))
    results = {}
    for norm in targets:
        for a, b in gaussian_pairs(1+half*half*norm):
            for i, j in targets[norm]:
                if a <= half*i or abs(b) > half*j:
                    continue
                p, q, r, s = a+half*i, half*j+b, half*j-b, a-half*i
                assert p*s-q*r == 1 and (p*q+r*s) % m == 0
                d = length(p, q, r, s, depth)
                if d <= depth:
                    results[p, q, r, s] = d
                    results[s, q, r, p] = d
    print("Orthogonal m, depth, norm bound, norms, words",
          m, depth, bound, len(targets), len(results))
    return results


def direct(m, depth):
    words = [(1, 0, 0, 1)]
    found = {}
    for distance in range(1, depth+1):
        words = [matrix for p, q, r, s in words for matrix in
                 ((p, p+q, r, r+s), (p+q, q, r+s, s))]
        for p, q, r, s in words:
            if (p*p+r*r) % m == (q*q+s*s) % m == 1 and (p*q+r*s) % m == 0:
                found[p, q, r, s] = distance
        assert max(sum(x*x for x in word) for word in words) == frobenius(distance)
    return found


def returns(depth):
    for m in (4, 8, 16):
        words = orthogonal(m, 10)
        assert words == direct(m, 10)
        if m == 4:
            assert words
    m = 1 << 23
    assert frobenius(33) < m*m+2 <= frobenius(34)
    words = orthogonal(m, depth)
    lifted = {}
    for matrix, distance in words.items():
        p, q, r, s = matrix
        if not p*q*r*s:
            continue
        low = p*q & -(p*q)
        if (p*q+r*s) % (2*m*low) == 0:
            lifted[matrix] = distance
    residues = {p: {j*j % p for j in range(p)} for p in (5, 17, 257, 65537)}
    permitted = {}
    for (p, q, r, s), distance in lifted.items():
        k = p*s+q*r
        for sign, actual in ((1, distance), (-1, distance+1)):
            if actual <= depth and square_test(sign*k, residues):
                permitted[p, q, r, s, sign] = actual
    for label, found in (("Gram", words), ("Lift", lifted), ("Residues", permitted)):
        print(label, "by distance", {d: list(found.values()).count(d)
                                     for d in sorted(set(found.values()))})
        if found:
            print("First witness", min((d, matrix) for matrix, d in found.items()))


if __name__ == "__main__":
    check_contacts(check_edges())
    physical()
    short_words(16)
    returns(44)
