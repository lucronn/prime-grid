"""Check synchronized prime transitions on the two smallest active strike primes."""

from collections import defaultdict
from functools import cache
from math import gcd, lcm

from flint import nmod_poly
from quadratic_line_radius_strip_singular_grid_cmspinoddcommute import (
    elements, local, permutations, physical,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddskip import (
    consecutive, evaluate, reduce_poly,
)

Q, R = 7, 17
HEIGHT = len(local(Q)[0])
WIDTH = len(local(R)[0])
SIZE = WIDTH*HEIGHT
ROW = (1 << WIDTH)-1
COLUMN = ((1 << SIZE)-1)//ROW


def survivor(q):
    return sum(1 << i for i, v in enumerate(local(q)[0])
               if (2-physical(v)[1]**2) % q)


def tensor(left, right):
    return sum(right << (WIDTH*i) for i in elements(left))


def moves(perm, unit, mask):
    groups = defaultdict(int)
    for i, j in enumerate(perm):
        groups[(i-j)*unit] |= mask << (unit*j)
    return list(groups.items())


@cache
def shifts(p):
    return [(moves(a, WIDTH, ROW), moves(b, 1, COLUMN))
            for a, b in zip(permutations(Q, p), permutations(R, p), strict=True)]


def permute(word, groups):
    out = 0
    for delta, mask in groups:
        if delta < 0:
            out |= (word & mask) >> (-delta)
        else:
            out |= (word & mask) << delta
    return out


def coupled(p, word):
    answer = 0
    for first, second in shifts(p):
        answer ^= permute(permute(word, first), second)
    return answer


def sparse(p, word):
    answer = 0
    for a, b in zip(permutations(Q, p), permutations(R, p), strict=True):
        for i, u in enumerate(a):
            row = (word >> (WIDTH*u)) & ROW
            target = sum(((row >> v) & 1) << j for j, v in enumerate(b))
            answer ^= target << (i*WIDTH)
    return answer


def indicator_relation(p):
    v = tensor(survivor(Q), survivor(R))
    pivots = {}
    chain = []
    while True:
        value, poly = v, 1 << len(chain)
        while value:
            j = value.bit_length()-1
            if j not in pivots:
                pivots[j] = value, poly
                break
            row, coeff = pivots[j]
            value ^= row
            poly ^= coeff
        if not value:
            return poly, chain
        chain.append(v)
        v = coupled(p, v)


def factorization(poly):
    packed = nmod_poly([(poly >> i) & 1 for i in range(poly.bit_length())], 2)
    return sorted((sum(1 << j for j in range(f.degree()+1) if f[j]), e)
                  for f, e in packed.factor()[1])


def prime_divisors(n):
    d = 3
    while d*d <= n:
        if n % d == 0:
            yield d
            while n % d == 0:
                n //= d
        d += 2
    if n > 1:
        yield n


def odd_order(factor):
    """Least odd period of the repeated-prime recurrence at a simple root."""
    if factor == 2:
        return 1
    size = 1 << (factor.bit_length()-1)
    order = size-1 if not consecutive(size-1, factor)[0] else size+1
    assert not consecutive(order, factor)[0]
    for prime in prime_divisors(order):
        while order % prime == 0 and not consecutive(order//prime, factor)[0]:
            order //= prime
    return order


def requirements(factors):
    # Each pair gives a necessary and sufficient modulus for a strike at p,
    # and one that must divide either a or a+1 for the unstruck identity.
    for factor, multiplicity in factors:
        odd = odd_order(factor)
        need = multiplicity if factor == 2 else (multiplicity+1)//2
        struck = odd << (need-1).bit_length()
        need = 2*multiplicity if factor == 2 else multiplicity
        plain = odd << (need-1).bit_length()
        yield struck, plain


def least_plain(moduli):
    """Assign each whole modulus to a or a+1, rejecting incompatible choices."""
    pairs = {(1, 1)}
    for modulus in moduli:
        pairs = {(lcm(a, modulus), b) for x, y in pairs for a, b in ((x, y), (y, x))
                 if gcd(modulus, b) == 1}
    best = None
    for x, y in pairs:
        for a, b in ((x, y), (y, x)):
            value = a*((-pow(a, -1, b)) % b or b)
            if best is None or value < best:
                best = value
    return best


def minima(factors):
    struck, plain = zip(*requirements(factors))
    return lcm(*struck), lcm(*struck, *plain), least_plain(plain)


def replay(p):
    poly, chain = indicator_relation(p)
    for j in (0, 1, 2, len(chain)//2, len(chain)-1):
        assert coupled(p, chain[j]) == sparse(p, chain[j])
    for other in (11, 13):
        for j in (0, 1, len(chain)-2):
            assert coupled(p, coupled(other, chain[j])) == coupled(other, chain[j+1])
    first, second = survivor(Q), survivor(R)
    independent = tensor(apply_local(Q, p, first), apply_local(R, p, second))
    assert independent != chain[1]
    factors = factorization(poly)
    periods = minima(factors)
    print("Prime, joint rank, independent differences", p, len(chain),
          (independent ^ chain[1]).bit_count())
    print("Factor, multiplicity, period", [(hex(g), e, odd_order(g)) for g, e in factors])
    print("Least struck, both, plain", periods)
    struck, both, plain = periods
    for j in (1 << 20, 4095*256, 1150000, struck//2, struck, both, plain):
        a, b = consecutive(j, poly)
        changed = evaluate(a ^ b, chain) ^ chain[0]
        result = evaluate(reduce_poly(a << 1, poly), chain)
        assert bool(result) == bool(j % struck)
        assert bool(changed) == any(j % d and (j+1) % d for _, d in requirements(factors))
        print("Exponent, unstruck changes, struck ones", j, changed.bit_count(), result.bit_count())
    assert min(struck, plain) > 1150000


def apply_local(q, p, state):
    return sum((sum((state >> j) & 1 for j in images) % 2) << i
               for i, images in enumerate(zip(*permutations(q, p))))


if __name__ == "__main__":
    replay(3)
