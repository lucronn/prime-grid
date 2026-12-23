"""Falsify low-degree Jacobi constraints by exact cyclotomic and prime controls."""

from collections import Counter
from itertools import product
from math import gcd, isqrt

from character import jacobi
from prime_norm_window_wheel_quarterroot import evaluate, multiply, primes_to


def monomial_square(p):
    """The input is primitive with positive leading coefficient."""
    first = next(i for i, c in enumerate(p) if c)
    q = p[first:]
    if q[0] < 0 or len(q) % 2 == 0:
        return False
    root = [isqrt(q[0])]
    if root[0]**2 != q[0]:
        return False
    for k in range(1, len(q)//2+1):
        known = sum(root[j]*root[k-j] for j in range(1, k))
        value, rem = divmod(q[k]-known, 2*root[0])
        if rem:
            return False
        root.append(value)
    return multiply(root, root) == list(q)


def prime_pool():
    trial = primes_to(12000)
    pool = []
    for odd in range(1, 65536, 2):
        p = 1+(odd << 11)
        if p % 24 != 17 or any(p % q == 0 for q in trial if q*q <= p):
            continue
        y = pow(3, (p-1)//1024, p)
        assert pow(y, 512, p) == p-1 and jacobi(y, p) == 1
        pool.append((p, y))
        if len(pool) == 80:
            break
    assert len(pool) == 80
    print("prime pool, endpoints", len(pool), pool[0], pool[-1])
    return pool


def paired_budget(p):
    norm = isqrt(sum(x*x for x in p))
    forced = sum(x % 2 for x in p)
    return norm, forced, (norm-forced)//2


def polynomials():
    pool = prime_pool()
    stats = Counter()
    misses = []
    for degree in range(7):
        for low in product(range(-2, 3), repeat=degree):
            for top in (1, 2):
                p = low+(top,)
                if gcd(*p) != 1:
                    continue
                norm, forced, pairs = paired_budget(p)
                if forced > norm:
                    stats["parity alone"] += 1
                else:
                    assert 4*(degree+1)*4**pairs < 512
                    stats["paired bound"] += 1
                trivial = monomial_square(p)
                seen = set()
                for visit, (prime, y) in enumerate(pool, 1):
                    value = evaluate(p, y) % prime
                    sign = pow(value, (prime-1)//2, prime)
                    sign = -1 if sign == prime-1 else sign
                    assert sign == jacobi(value, prime)
                    stats["draws"] += 1
                    if sign:
                        seen.add(sign)
                    else:
                        stats["zeros"] += 1
                        print("zero at a prime", p, prime, y)
                    if len(seen) == 2:
                        break
                if trivial:
                    assert seen == {1}
                    stats["trivial"] += 1
                elif len(seen) == 2:
                    stats["both signs"] += 1
                    stats["maximum visits"] = max(stats["maximum visits"], visit)
                else:
                    misses.append((p, seen))
    print("primitive tests", dict(stats), "misses", len(misses), misses[:3])


def squared_vector(w, a, epsilon):
    p = [0]*a
    for j, x in w.items():
        for k, y in w.items():
            turns, index = divmod(j+k-epsilon, a)
            p[index] += -x*y if turns % 2 else x*y
    while not p[-1]:
        p.pop()
    return p


def lift(w, p, epsilon, a, free, stats):
    # The exponent of the automorphism must be odd, even if the
    # simultaneous multiplier is even. Collect the remaining small roots.
    for step in range(1, 4**len(free)+1):
        if all(4*min((2*step*j) % a, (-2*step*j) % a) < a for j in free):
            break
    else:
        raise AssertionError("no simultaneous approximation")
    mult = 2*step
    scale = mult & -mult
    b = mult//scale
    m = a//scale
    assert b % 2 == 1 and 2*b*len(p) < m
    terms = []
    for j, x in w.items():
        twist, exponent = divmod(b*j+m//2, m)
        exponent -= m//2
        assert 4*abs(exponent) < m
        terms.append((exponent, twist, x))
    result = Counter()
    for i, c, x in terms:
        for j, d, y in terms:
            wraps, rem = divmod(c+d, scale)
            result[i+j, rem] += -x*y if wraps % 2 else x*y
    for j, x in enumerate(p):
        result[b*(j+epsilon), 0] -= x
    assert not any(result.values())
    stats["lifts"] += 1
    stats["nontrivial scale"] += scale > 2
    stats["free coordinates used"] += bool(free)


def inspect_vector(w, a, epsilon, stats):
    p = squared_vector(w, a, epsilon)
    norm, forced, pairs = paired_budget(p)
    energy = sum(x*x for x in w.values())
    assert len(w) <= energy <= norm
    assert all((j+epsilon) % 2 == 0 for j, x in enumerate(p) if x % 2)
    anchors = {(j+epsilon)//2 % (a//2) for j, x in enumerate(p) if x % 2}
    assert len(anchors) == forced
    classes = {j % (a//2) for j in w}
    free = classes-anchors
    assert anchors <= classes and len(free) <= pairs
    stats["vectors"] += 1
    stats["wraps"] += any(2*j-epsilon >= a or 2*j < epsilon for j in w)
    stats["reinforced"] += any(abs(x) > 1 for x in p)
    if all(not x or x % 2 for x in p):
        assert sum(x != 0 for x in p) == 1
        stats["odd only"] += 1
    if 4*len(p)*4**pairs < a:
        scale = gcd(*p)
        normalized = [x//scale for x in p]
        if normalized[-1] < 0:
            normalized = [-x for x in normalized]
        assert monomial_square(normalized)
        lift(w, p, epsilon, a, free, stats)


def vectors():
    stats = Counter()
    for values in product((-1, 0, 1), repeat=8):
        w = {i: x for i, x in enumerate(values) if x}
        if w:
            for epsilon in (0, 1):
                inspect_vector(w, 8, epsilon, stats)
    for a in (64, 128, 256, 512):
        for j in range(4):
            for sign in (-1, 1):
                for count in (1, 2):
                    w = {j+k: 1 for k in range(count)}
                    for shift in (0, a//2):
                        inspect_vector({i+shift: x for i, x in w.items()}, a, 0, stats)
                    doubled = {i+a//4: x for i, x in w.items()}
                    doubled.update({i+3*a//4: sign*x for i, x in w.items()})
                    inspect_vector(doubled, a, 0, stats)
    print("integer vectors", dict(stats))


def limits():
    # For degree at most six, a primitive polynomial has at least one odd entry.
    for s in (8, 9, 20, 1024, 83_047_170, 166_096_403):
        pairs = (s-(4*7).bit_length())//2
        cap = isqrt(((2*pairs+3)**2-1)//7)
        assert (isqrt(7*cap*cap)-1)//2 <= pairs
        assert (isqrt(7*(cap+1)**2)-1)//2 > pairs
        print("s, paired limit, uniform height", s, pairs, cap)


if __name__ == "__main__":
    vectors()
    limits()
    polynomials()
