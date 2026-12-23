"""Finite falsification of the true-index and large-index proxy identities."""

from collections import Counter
from itertools import combinations, permutations
from math import gcd, isqrt, prod


MULTIPLIERS = (-238, -47, 1, 14, 239)
WHEELS = (1, 2, 6, 10, 12, 15, 18, 30)
CUTS = ((1, 2), (2, 3), (4, 5), (6, 7))


def primes_to(bound):
    return [n for n in range(2, bound+1) if all(n%d for d in range(2, isqrt(n)+1))]


def sign(v):
    return 1 if v%3 == 2 else -1


def discriminant(v):
    t = sign(v)
    # Columns are the images of 1, X, X^2, X^3 under multiplication by f'.
    cols = [(0, 2*v, 3*t, 4)]
    for _ in range(3):
        a, b, c, d = cols[-1]
        cols.append((-d, a, b-v*d, c-t*d))
    total = 0
    for perm in permutations(range(4)):
        inversions = sum(a > b for a, b in combinations(perm, 2))
        total += (-1)**inversions*prod(col[r] for col, r in zip(cols, perm))
    return total


def algebra():
    values = [v for v in range(-239, 240) if v%3 and v not in (-2, -1, 2)]
    small = []
    for v in values:
        delta = discriminant(v)
        assert delta == 16*v**4-4*v**3-128*v*v+144*v+229
        assert delta > 0 and isqrt(delta)**2 < delta
        if v%2:
            twice = 8*v*v-v-32
            if abs(v) >= 35:
                assert abs(4*delta-twice**2) < 2*twice-1
            else:
                small.append(delta)
    assert len(values) == 317 and len(small) == 21 and min(small) == 257
    print("discriminants, small odd count, minimum", len(values), len(small), min(small))


def order(p):
    x = 1
    for j in range(1, p):
        x = -2*x%p
        if x == 1:
            return j
    raise AssertionError("no period")


def selectors(index, wheel, y, cap):
    primes = [ell for ell in primes_to(max(cap, wheel)) if ell <= cap or wheel%ell == 0]
    terms = [(1, 1)]
    for ell in primes:
        terms += [(ell*d, -mu) for d, mu in terms]
    indicators = [sum(mu for d, mu in terms if index%(i*d) == 0) for i in range(1, y+1)]
    rem = index
    while (factor := gcd(rem, prod(primes))) > 1:
        rem //= factor
    part = index//rem
    assert indicators == [int(i == part) for i in range(1, y+1)]
    selected = part if part <= y else 0
    smooth = index
    for ell in primes_to(cap):
        while smooth%ell == 0:
            smooth //= ell
    large = smooth > 1
    if not large and index > y:
        assert not selected and any(index%m == 0 for m in range(y+1, y*cap+1))
    if index <= y:
        assert selected == index
    if selected:
        assert gcd(index//selected, wheel) == 1
    return selected, large


def preimages(p, wheel, i, roots):
    powers = Counter(pow(z, wheel*i, p) for z in range(1, p))
    result = {}
    for x in roots:
        result[x] = [powers[x*pow(-2, -b, p)%p] for b in range(wheel)]
    return result


def complete_hits(p, wheel, b, v):
    x = initial = pow(-2, b, p)
    step = pow(-2, wheel, p)
    hits = 0
    for length in range(1, p):
        hits += (x*x*(x*(x+sign(v))+v)+1)%p == 0
        x = x*step%p
        if x == initial:
            return hits, length
    raise AssertionError("incomplete wheel")


def classes(wheel):
    return {tuple(range(wheel)), ((wheel-1)//2,),
            tuple(b for b in range(wheel) if gcd(b, wheel) == 1)}


def check():
    stats = Counter()
    prefix = Counter()
    for p in primes_to(383)[1:]:
        index = (p-1)//order(p)
        stats["primes"] += 1
        stats["repeat"] += any(index%(d*d) == 0 for d in range(2, isqrt(index)+1))
        roots = {v: [x for x in range(1, p) if (x**4+sign(v)*x**3+v*x*x+1)%p == 0]
                 for v in MULTIPLIERS}
        for wheel in WHEELS:
            cuts = [selectors(index, wheel, *cut) for cut in CUTS]
            stats["selectors"] += len(cuts)
            indices = {index} | {i for i, _ in cuts if i}
            for v, xs in roots.items():
                results = {}
                for i in indices:
                    counts = preimages(p, wheel, i, xs)
                    for x, row in counts.items():
                        reached = pow(x, (p-1)//i, p) == 1
                        assert sum(row) == wheel*i*reached
                        stats["reachable" if reached else "inaccessible"] += 1
                    results[i] = [sum(row[b] for row in counts.values()) for b in range(wheel)]
                for b, count in enumerate(results[index]):
                    hits, length = complete_hits(p, wheel, b, v)
                    assert count*length == hits*(p-1)
                    stats["periods"] += 1
                for group in classes(wheel):
                    size = len(group)
                    actual = sum(results[index][b] for b in group)
                    stats["classes"] += 1
                    stats["zero survival"] += actual == size*(p-1)
                    for (y, cap), (i, large) in zip(CUTS, cuts):
                        proxy = sum(results[i][b] for b in group) if i else 0
                        assert proxy <= 4*wheel*i
                        if not large and index <= y:
                            assert proxy == actual
                        charge = size*int(not i)+4*wheel*y*large
                        slack = (size*int(bool(i))-proxy)+charge-(size-actual)
                        key = wheel, v, group, y, cap
                        prefix[key] += slack
                        assert slack >= 0 and prefix[key] >= 0
                        stats["prefixes"] += 1
                        stats["wrong proxy"] += bool(i) and actual != proxy
    assert stats["wrong proxy"] and stats["zero survival"] and stats["repeat"]
    assert order(17) == 8 and (1+sign(14)+14+1)%17 == 0
    wrong = preimages(17, 2, 1, [1])[1]
    assert sum(wrong) == 4 > 2
    print(dict(stats))
    print("distinct series, negative control", len(prefix), wrong)


if __name__ == "__main__":
    algebra()
    check()
