"""Complete the eight inequalities, with both symbolic sections and local ray sums."""

from functools import cache
from math import isqrt
from time import process_time


def branch(i, a):
    c = a % (1 << i)
    return i, min(c, (1 << i)-c)


def normalize(terms):
    exponents = {}
    for name, exponent in terms:
        exponents[name] = exponents.get(name, 0)+exponent
    return tuple(sorted((name, n) for name, n in exponents.items() if n))


def seed(a):
    """Delta times one signed residue-pair Lambert sum by Kronecker's identity."""
    b = (5*a+2) % 64
    c = (a+b-32)//8
    assert 8*c == a+b-32
    if c % 8 == 4:
        return None
    degree = 512
    terms = []
    if c % 2:
        degree += 32
        terms.append((branch(3, c), 256))
    if c % 4 == 2:
        degree += 128
    for u in (a-32, b-32):
        for i, exponent in ((3, 4), (4, 8), (5, 16), (6, -32)):
            terms.append((branch(i, u), exponent))
    return degree, normalize(terms)


@cache
def expand(items):
    """Represent a product as sums of t^d times a square, allowing poles."""
    if not items:
        return ((0, ()),)
    (i, a), n = items[-1]
    others = items[:-1]
    if n % 2 and i > 3:
        others = normalize(others+((branch(i-1, a), -1),))
    rows = []
    for degree, terms in expand(others):
        for j in range(1+n % 2):
            e = (n+1)//2-j
            tail = (((i, a), e),) if e else ()
            rows.append((degree+j*((1 << (i-2))-1), terms+tail))
    return tuple(rows)


def section(states):
    after = set()
    for degree, products in states:
        for x, new in expand(products):
            if (degree+x) % 2 == 0:
                after.symmetric_difference_update([((degree+x)//2, new)])
    return frozenset(after)


def orbit(start, bound):
    rows = frozenset([start]) if start else frozenset()
    bits = []
    first_fixed = None
    for k in range(bound+1):
        orders = [d+sum((a-1)//2*n for (i, a), n in terms) for d, terms in rows]
        assert min(orders, default=1) >= 1
        bits.append(orders.count(1) % 2)
        after = section(rows)
        if rows == after and first_fixed is None:
            first_fixed = k
        rows = after
    assert first_fixed is not None and bits[-1] == 0
    return bits, first_fixed, len(rows)


def label(n):
    return 1 << (min(n % 32, -n % 32)//2)


def direct(k):
    """Count the unrestricted solutions separately at all eight and sixteen classes."""
    products = seeds = 0
    N = 1 << k
    for j in range(1, N, 2):
        n = N*N-j*j
        for a in range(1, isqrt(n)+1, 2):
            v, rem = divmod(n, a)
            if rem:
                continue
            assert v > a
            for A, V in ((a, v), (v, a)):
                products ^= label(V)
                if k >= 2 and (V-5*A) % 64 in (2, 62):
                    r = A % 64 if (V-5*A) % 64 == 2 else -A % 64
                    assert r % 4 == 1
                    seeds ^= 1 << (r//4)
    return products, seeds


def symbols():
    main = [orbit((2, ((branch(5, a), 2),)), 9) for a in range(1, 16, 2)]
    assert all((k, count) == (9, 0) for _, k, count in main)
    extra = [orbit(seed(a), 21) for a in range(1, 64, 4)]
    print("Seed fixed sections and final row counts", [(k, n) for _, k, n in extra])
    masks = []
    for k in range(1, 11):
        base = sum(bits[2*k] << j for j, (bits, _, _) in enumerate(main)) if k < 5 else 0
        tail = sum(bits[2*k] << j for j, (bits, _, _) in enumerate(extra))
        masks.append((base, tail))
        assert direct(k) == (base, tail), (k, direct(k), base, tail)
    print("Coefficient masks for k=1,...,10", [(hex(x), hex(y)) for x, y in masks])
    for u in (1, 3, 5, 7):
        index = label(pow(u, -1, 32))
        print("u and unrestricted counts mod two at the four last layers",
              u, [int(bool(index & mask)) for mask, _ in masks[:4]])


def fold(table):
    def part(a, b):
        if a % 2 == 0:
            return 0
        value = table[a][2*b % 32]
        if b % 2 == 0:
            value ^= table[a][(2*b-a) % 32] ^ table[a][(2*b+a) % 32]
        return value
    return [[part(a, b) ^ part(b, a) for b in range(32)] for a in range(32)]


def potential():
    weights = [[label(a*b) if a*b % 2 else 0 for b in range(32)] for a in range(32)]
    table = fold(fold(weights))
    value = {(1, 1): 0}
    queue = [(1, 1)]
    for a, b in queue:
        following = value[a, b] ^ table[a][b]
        c = (a+b) % 32
        if c == 0:
            assert following == (255 if a % 8 in (3, 5) else 0)
        for pair in ((a, c), (c, b)):
            if pair not in value:
                value[pair] = following
                queue.append(pair)
            assert following == value[pair]
    assert len(value) == 768
    print("Potential states, checked transitions", len(value), 2*len(value))


def ray(u, d):
    """All crossings of the vertical ray down to u/d, before applying any transfer."""
    a = b = 1
    c, e = u, d-u
    mask = 0
    while True:
        if a*b % 2:
            mask ^= label(a*b)
        if c < e:
            e -= c
            b += a
        elif c > e:
            c -= e
            a += b
        else:
            assert c == e == 1 and a+b == d
            return mask


def quartets():
    checked = 0
    for power in range(7, 14):
        d = 1 << power
        for u in range(1, d//4, 4):
            mask = 0
            for i in range(4):
                mask ^= ray(u+i*(d//4), d)
            assert mask == (255 if u % 8 == 5 else 0)
            checked += 1
    print("Direct ray quartets", checked)


if __name__ == "__main__":
    start = process_time()
    symbols()
    potential()
    quartets()
    print("CPU seconds", round(process_time()-start, 4))
