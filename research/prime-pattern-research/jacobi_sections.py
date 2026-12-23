"""Exact binary-section certificates over the formal odd Jacobi moments."""

from functools import cache, reduce
from operator import xor

from jacobi_order import duplication, odd_square_series, product_mod, trace_bit


# A monomial lists its factors. Index 0 is y and index j+1 denotes A_(2j+1)(y).
ONE = frozenset({()})
ZERO = frozenset()


def var(i):
    return frozenset({(i,)})


def mul(p, q):
    result = set()
    for a in p:
        for b in q:
            term = tuple(sorted(a+b))
            if term in result:
                result.remove(term)
            else:
                result.add(term)
    return frozenset(result)


def power(p, e):
    result = ONE
    while e:
        if e % 2:
            result = mul(result, p)
        p = mul(p, p)
        e //= 2
    return result


@cache
def inverse(j):
    if j == 0:
        return ONE
    return reduce(xor, (mul(var(i), inverse(j-i)) for i in range(1, j+1)))


@cache
def sections(term):
    if not term:
        return ONE, ZERO
    first = term[0]
    if len(term) > 1 and first == term[1]:
        a, b = sections(term[2:])
        return mul(var(first), a), mul(var(first), b)
    even, odd = (ZERO, ONE) if first == 0 else (var(first), inverse(first-1))
    a, b = sections(term[1:])
    return mul(even, a) ^ mul(var(0), mul(odd, b)), mul(even, b) ^ mul(odd, a)


def section(poly, bit):
    return reduce(xor, (sections(term)[bit] for term in poly), ZERO)


def vanish(poly):
    """Every coefficient is a reachable constant term."""
    stack = [poly]
    seen = set()
    while stack:
        current = stack.pop()
        if current in seen:
            continue
        assert () not in current
        seen.add(current)
        stack.extend([section(current, 0), section(current, 1)])
    return len(seen), max(map(len, seen))


def projected(h):
    # The coefficient after projecting A_(2h+1) to 7 mod 8, stripping x^7,
    # and substituting y=x^8. The remaining factor is an odd power of 1/F.
    result = ZERO
    for i in range(h+1):
        for j in range(h-i+1):
            degree = 1+2*i+4*j
            if degree % 8 != 7 or (2*i) & j:
                continue
            left = h-i-j
            row = [ONE]+[ZERO]*left
            for _ in range(2*i+2*j+1):
                row = [reduce(xor, (mul(row[k], inverse(r-k)) for k in range(r+1)))
                       for r in range(left+1)]
            result ^= mul(power(var(0), degree//8), row[left])
    return result


def certify():
    y, a, b = var(0), var(1), var(2)
    assert projected(2) == ONE and projected(3) == ONE ^ a
    print("A9, A11 projection residuals", vanish(projected(4) ^ y ^ b),
          vanish(projected(5) ^ mul(a, b)))

    def first(v):
        return section(v, 0) ^ mul(ONE ^ a, section(v, 1))

    print("first reduction residual", vanish(first(ONE ^ mul(a, b)) ^ ONE ^ b))
    v = projected(9) ^ ONE ^ y ^ power(y, 3) ^ power(y, 8)
    test = section(mul(ONE ^ b, first(v)), 1)
    print("A19 resulting section, states, maximal terms", len(test), *vanish(test))
    for d in range(1, 64, 2):
        other = -pow(d, -1, 64) % 64
        assert sum(trace_bit(x, r) for x in (d, other) for r in (5, 13, 19)) % 2 == 0
    print("paired residue checks", 32)


def compare():
    limit = 4095
    mask = (1 << (limit+1))-1
    delta = odd_square_series(limit)
    a = duplication(limit, 10)
    rows = [1]
    for _ in range(71):
        rows.append(product_mod(rows[-1], delta, mask))
    residual = rows[15] ^ rows[31] ^ rows[71] ^ a[13]
    for n in range(63, limit+1, 64):
        assert (residual >> n) & 1 == 0
    print("degree-13 suffix checks", (limit+1)//64)


if __name__ == "__main__":
    certify()
    compare()

