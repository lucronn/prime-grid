"""Check the exact periodic tail and first discrepancy for normalized row zero mod 5."""
from itertools import product
from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz

from grid_sphere_oddprobe import D, M, R, cell, exact, mixed_table, numerator
from grid_sphere_order import divisor_sum
from grid_sphere_tracegroup import traces
from grid_run_theta import odd_pairs

# Colors modulo 5, identifying (x,t) with (-x,-t).
REP = ((1, 0), (2, 1), (3, 1))
PERM = {-1: (1, 0, 2), 1: (1, 2, 0)}


def color(x, t):
    for i, (u, v) in enumerate(REP):
        if (x % 5, t % 5) in ((u, v), (-u % 5, -v % 5)):
            return i
    raise AssertionError("Invalid normalized color")


def rotate(word, shift, p):
    return ((word << shift) | (word >> (p-shift))) & ((1 << p)-1)


def rows(p, end):
    """Direct signed tree until 4^m = 0 mod p, then 3p words at each depth."""
    logs = {pow(5, i, 4*p): i for i in range(p)}
    roots = {i*i % (16*p): i for i in range(1, 8*p, 4)}
    moves = []
    for q in range(p):
        z = 1+4*q
        rho = roots[(-5-2*z*z) % (16*p)]
        jumps = []
        for s in (-1, 1):
            h = (s*(rho-1)//2-z) % (4*p)
            q2 = (z-s)//2*pow(h, -1, p) % p
            jumps.append((q2, logs[h], PERM[s]))
        moves.append(jumps)
    m = 0
    points = [(-3, 1, 1)]
    while 4**m < p:
        ans = 0
        for x, y, t in points:
            if t % 5 == 0:
                ans ^= 1 << logs[t % (4*p)]
        yield ans
        points = [tuple(a//2 for a in numerator(x, y, t, s))
                  for x, y, t in points for s in (-1, 1)]
        m += 1
    current = [[0, 0, 0] for _ in range(p)]
    for x, y, t in points:
        q = (t*pow(y, -1, 4*p) % (4*p))//4
        index = color(x*pow(2, -m, 5), t*pow(2, -m, 5))
        current[q][index] ^= 1 << logs[y % (4*p)]
    while m <= end:
        ans = 0
        nxt = [[0, 0, 0] for _ in range(p)]
        for q, words in enumerate(current):
            ans ^= rotate(words[0], logs[1+4*q], p)
            for dest, shift, perm in moves[q]:
                for i, value in enumerate(words):
                    nxt[dest][perm[i]] ^= rotate(value, shift, p)
        yield ans
        current = nxt
        m += 1


def substitute(word, p):
    """Substitute 1+W for Y or 1+Y for W via a binary subset transform."""
    bit = 1
    while bit < p:
        mask = ((1 << p)-1)//((1 << bit)+1)
        word ^= (word >> bit) & mask
        bit *= 2
    return word


def multiply(a, b, p):
    answer = 0
    while b:
        bit = b & -b
        answer ^= a << (bit.bit_length()-1)
        b ^= bit
    return answer & ((1 << p)-1)


def unit_ratio(a, b, p):
    assert b & 1
    result = 0
    for i in range(p):
        if (a >> i) & 1:
            result |= 1 << i
            a ^= b << i
    return result


def leading_checks():
    for i, (x, t) in enumerate(REP):
        for s in (-1, 1):
            assert PERM[s][i] == color(3*s*x+2*t, -s*x-2*t)
    # Leading constants c and first slope differences d, in color order.
    c, d = (1, 1, 1), (1, 0, 0)
    for m in range(24):
        assert c[1] == int(m % 3 != 1)
        a, b, h = (c[i] ^ d[i] for i in PERM[1])
        d = (1, 0, 0) if not m else tuple(c[i] for i in PERM[1])
        c = a, a ^ b ^ h, a


def ordinary_columns(moment):
    """Project to the eight columns numbered by (t-1)/4 in the earlier reader."""
    word = substitute(moment & 255, 8)
    return sum(1 << (pow(5, i, 32)//4) for i in range(8) if word >> i & 1)


def prime_bounds():
    """The inert small primes cannot divide the first reduced-form coefficient."""
    for exponent, inert in ((52, (5,)), (54, (3, 5))):
        bound = isqrt((1 << exponent)//3)
        divisors = [prod(s) for s in product(*((1, p) for p in inert))]
        terms = [(u*v, int(fmpz(u).moebius_mu()*fmpz(v).moebius_mu()))
                 for u in divisors for v in divisors]
        count = 0
        for d in range(1, isqrt(bound)+1):
            if gcd(d, prod(inert)) == 1:
                count += int(fmpz(d).moebius_mu()) * sum(
                    sign*divisor_sum(bound//(d*d*mod)) for mod, sign in terms)
        assert count < D
        print("Inert primes, exponent, maximum a, bound", inert, exponent, bound, count)


def exact_order(raw, p):
    """Remove lower orders in the log coordinate, then compare in trace columns."""
    factors = (11, 2389, 12641)

    def at(m):
        return raw[m if m < p else p+(m-p) % (p//2)]

    # The degree-one trace is not in the zero row modulo five.
    primitive = 0
    for choices in product(*((1, f) for f in factors)):
        k = prod(choices)
        d = D//k
        for i in range(p):
            if at((d-1)//2) >> i & 1:
                primitive ^= 1 << ((k*i) % p)

    def ordinary(word):
        return sum(1 << (pow(5, i, 4*p)//4) for i in range(p) if word >> i & 1)

    assert exact(D, factors, lambda m: ordinary(at(m)), 5, p) == ordinary(primitive)
    assert at(M).bit_count() == 125 and primitive.bit_count() == 129
    print("Original, exact-order rows", hex(at(M)), hex(primitive))
    print("Odd columns", at(M).bit_count(), primitive.bit_count())


def check():
    p = 256
    raw = list(rows(p, 3*p))
    moments = [substitute(row, p) for row in raw]
    assert all(substitute(word, p) == row for word, row in zip(moments, raw))
    lam = unit_ratio(moments[p+1], moments[p], p)
    assert lam % 16 == 5
    assert (moments[4] % 16, moments[5] % 16) == (7, 11)
    print("Unit series through W^255", hex(lam))
    for m, (prev, new) in enumerate(zip(moments, moments[1:])):
        error = new ^ multiply(lam, prev, p)
        assert error % (1 << min(p, m)) == 0
        if m < p:
            assert (error >> m) & 1 == (m % 3 != 1)
    print("Depth comparisons and leading discrepancies", len(raw)-1, p)
    for h in range(2, p.bit_length()):
        width = 1 << h
        mask = (1 << width)-1
        tab = [substitute(word & mask, width) for word in moments]
        start = width-(h % 2)
        shift = width//2
        last = max(m for m in range(len(tab)-shift) if tab[m] != tab[m+shift])
        assert last == start-1
        for m in range(start, len(tab)-shift):
            assert tab[m+shift//2] == rotate(tab[m], shift, width)
        diffs = tab[start:start+shift+1]
        for order in range(shift+1):
            if order == shift-2:
                even = mask//3
                assert all((word & even) == even for word in diffs)
            if order == shift-1:
                assert all(word == mask//3*2 for word in diffs)
            if order == shift:
                assert diffs == [0]
            diffs = [a ^ b for a, b in zip(diffs, diffs[1:])]
        print("Width, exact start, period, even and odd orders",
              width, start, shift, shift-1, shift)

    for m in range(13):
        expected = 0
        for t, n in traces(2*m+3):
            if t % 5 == 0 and odd_pairs(n):
                expected ^= cell(t, m, 5, 8)
        observed = ordinary_columns(moments[m])
        assert observed == expected
    read = mixed_table()
    for m in range(len(raw)):
        expected = 0
        for row in (0, 5, 10):
            expected ^= (read(m) >> (row*8)) & 255
        assert ordinary_columns(moments[m]) == expected
    h = R-2
    assert 2**27 < M < 2**28 and M-h == 28
    assert pow(2, R, 5) == 2 and M-R == 26
    print("Target log2 width, depths left for the full cell and odd offsets", h, M-R+1, M-R)
    exact_order(raw, p)
    prime_bounds()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    leading_checks()
    check()
    print("CPU seconds", round(process_time()-start, 3))
