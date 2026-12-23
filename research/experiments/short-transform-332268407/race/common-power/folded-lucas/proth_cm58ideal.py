"""Primitive ambiguous forms of discriminant -3n and short certificate bounds."""

from collections import Counter
from itertools import product
from math import comb, gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz


def reduced(n):
    """Enumerate all primitive reduced forms, identifying inverses at the boundary."""
    total = positive = 0
    fixed = set()
    for a in range(1, isqrt(n)+1):
        for b in range(1, a+1, 2):
            c, rem = divmod(b*b+3*n, 4*a)
            if rem or a > c or gcd(a, b, c) != 1:
                continue
            boundary = b == a or a == c
            if boundary:
                fixed.add((a, b, c))
            total += 1 if boundary else 2
            if (a if a % 3 else c) % 3 == 1:
                positive += 1 if boundary else 2
    assert positive*2 == total
    return total, fixed


def unitary_forms(n, factors):
    """Construct both 3-twists of each unitary factor pair."""
    blocks = [3] + [p**e for p, e in factors]
    for select in product((0, 1), repeat=len(blocks)):
        a = prod(q for q, bit in zip(blocks, select) if bit)
        b = 3*n//a
        if a >= b:
            continue
        m = (a+b)//4
        t = (b-a)//2
        assert 4*m*m == t*t+3*n and gcd(m, 3*n) == 1
        form = (a, a, m) if a <= m else (m, t, m)
        x, y, z = form
        assert 0 < y <= x <= z and gcd(x, y, z) == 1 and 4*x*z-y*y == 3*n
        recovered = x if x == y else 2*x-y
        assert recovered == a
        assert (gcd(a, n) != 1) == (a not in (1, 3))
        yield form, m


def small():
    stats = Counter()
    for u in (1, 2, 3):
        for s in (1, 5, 7, 11, 13, 17, 19):
            n = 1+58*(s << u)**2
            factors = [(int(p), int(e)) for p, e in fmpz(n).factor()]
            h, fixed = reduced(n)
            predicted = dict(unitary_forms(n, factors))
            assert len(fixed) == 2**len(factors) and fixed == predicted.keys()
            assert (h % 4 == 2) == (len(factors) == 1)
            direct = set()
            for m in range(1, isqrt(27*n//4)+1):
                if gcd(m, 3*n) != 1:
                    continue
                t = 4*m*m-3*n
                if t > 0 and isqrt(t)**2 == t:
                    direct.add(m)
            assert direct == {m for m in predicted.values() if 4*m*m < 27*n}
            stats.update(labels=1, classes=h, ambiguous=len(fixed), band=len(direct))
    print("Direct reduced forms", dict(stats))


def medium():
    stats = Counter()
    first = None
    for i in range(11_071):
        n = 1+58*((3073+6*i) << 9)**2
        factors = [(int(p), int(e)) for p, e in fmpz(n).factor()]
        entries = list(unitary_forms(n, factors))
        assert len(dict(entries)) == len(entries) == 2**len(factors)
        prime = len(factors) == 1 and factors[0][1] == 1
        assert prime == (len(entries) == 2)
        stats.update(primes=int(prime), labels=1, ambiguous=len(entries))
        for form, m in entries:
            if form[0] == form[2]:
                stats["equal endpoints"] += 1
            if 4*m*m < 27*n:
                stats["first band"] += 1
                if first is None:
                    first = (i, n, factors, form, m, isqrt(4*m*m-3*n))
        if any(4*m*m < 27*n for _, m in entries):
            stats["labels with first band"] += 1
    print("Reduced control", dict(stats))
    print("First band example", first)


def bounds():
    exponent = 332_192_806
    assert all(gcd(exponent+1, 2*v+1) == 1 for v in range(6))
    assert 29**6 > 2**29
    assert 58*2**58 < 2**64 and 174*2**58+8 < 2**66
    # At most 25 binary terms in a pair. A large gap ends within 65 bits of M.
    assert 12*13+1 == 157 and 2**2*(256-157) > 256
    pair = comb(23, 11)*(24*7+65)
    assert pair < exponent
    print("Binary pair bound", pair)
    for bits, terms in ((64, 21), (1024, 17)):
        gap = 2*bits+8
        assert (terms//2)*((terms+1)//2)*2**(2*bits)+1+2**64 < 2**gap
        k = terms-1
        limit = comb(k-1, (k-1)//2)*k*gap
        assert limit < exponent
        print("Word pair bits, excluded terms, bound", bits, terms, limit)
    for bits, terms in ((0, 18), (64, 17), (1024, 14)):
        gap = 2*bits+76
        assert terms**2*(8+174*2**58)*2**(2*bits) < 2**gap
        limit = terms*gap*2**(terms-1)
        assert limit < exponent
        print("Square certificate bits, excluded terms, bound", bits, terms, limit)
    for bits, terms in ((0, 19), (64, 18), (1024, 14)):
        # Fixed first shift, distinct second shifts at most a geometric sum.
        gap = max(64, 2*bits+12)
        assert 2*terms*59*2**(2*bits)+1+58*2**58 < 2**gap
        limit = terms*gap*2**(terms-1)
        assert limit < exponent
        print("Theta point bits, excluded terms, bound", bits, terms, limit)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    bounds()
    small()
    medium()
    print("Internal CPU", round(process_time()-start, 6))
