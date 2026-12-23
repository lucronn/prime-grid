"""Finite differences at powers of a fixed odd prime in the Lambert tower."""

from collections import Counter
from functools import reduce
from itertools import product
from math import isqrt, lcm
from operator import xor

from gfn_theta_hecke import combine, odd_squares, section, series, solver, stretch, terms
from gfn_theta_scalar import block, packed
from gfn_theta_walk import multiply


PRIMES = (3, 5, 7, 11, 13)
POWERS = (2, 4, 8)


def subsets(n):
    return (i for i in range(n+1) if i & n == i)


def graded(basis, operator, drop):
    result = {}
    for (p, j), value in zip(basis, operator, strict=True):
        for bit in terms(value):
            q, k = basis[bit]
            assert q+k <= p+j-drop
            if q+k == p+j-drop:
                result.setdefault((p, j), []).append(q)
    return result


def coefficient_top(ell, n):
    if ell == 7:
        return False
    return ell in (5, 13) or n % 3 != 0


def basis_word(power, index, mark, end):
    """Multiply short expansions by literal convolution and divisor tests."""
    def product(x, y):
        return [sum(x[k]*y[t-k] for k in range(t+1)) % 2 for t in range(end+1)]

    delta = [int(t % 2 and isqrt(t)**2 == t) for t in range(end+1)]
    values = delta
    for _ in range(1, power):
        values = product(values, delta)
    for i in terms(index):
        a = 2 << i
        c = min(mark % (4*a), -mark % (4*a))
        lambert = [int(c > a)]
        residues = {(a+c) % (2*a), (a-c) % (2*a)}
        for t in range(1, end+1):
            lambert.append(sum(t % d == 0 and d % (2*a) in residues
                               for d in range(1, t+1, 2)) % 2)
        values = product(values, lambert)
    return values


def certificate():
    end = 32
    basis = [(p, j) for p in range(1, 4) for j in range(4-p)]
    columns = [packed(basis_word(p, j, 1, end)) for p, j in basis]
    by_value = {combine(columns, i): i for i in range(1 << len(columns))}
    assert len(by_value) == 64
    precision = max((v & -v).bit_length()-1 for v in by_value if v)
    print("Certificate basis, precision", basis, precision)
    for ell in PRIMES:
        outputs = []
        for j in (2, 3, 4):
            raw = basis_word(1, j, 1, ell*precision)
            other = basis_word(1, j, pow(ell, -1, 32), precision)
            tests = [raw[ell*i] ^ raw[i] ^ other[i] ^ (0 if i % ell else other[i//ell])
                     for i in range(precision+1)]
            result = packed(tests)
            fit, = [mask for v, mask in by_value.items()
                    if v % (2 << precision) == result]
            assert all(sum(basis[i]) <= j-1 for i in terms(fit))
            assert [basis[i] for i in terms(fit) if sum(basis[i]) == j-1] == (
                [(1, j-2)] if ell in (3, 11) else [])
            outputs.append((result, fit))
        print("Certificate", ell, outputs)


def matrices():
    bound, end = 12, 1024
    basis = [(p, j) for p in range(1, bound+1) for j in range(bound-p+1)]
    full = series(basis, 1, 19*end)
    mask = (1 << (end+1))-1
    fit = solver([w & mask for w in full], 256)
    identity = [1 << i for i in range(len(basis))]
    checks = Counter()
    actions = {}
    for ell in (*PRIMES, 19):
        shifted = series(basis, pow(ell, -1, 64), end)
        diamond = [fit(w) for w in shifted]
        hecke = [fit(section(w, ell, end) ^ stretch(v, ell, end))
                 for w, v in zip(full, shifted, strict=True)]
        if ell == 19:
            powers = [identity, hecke]
            for _ in range(2, 9):
                powers.append([combine(hecke, x) ^ combine(diamond, y)
                               for x, y in zip(powers[-1], powers[-2], strict=True)])
            actions[ell] = powers
            continue
        b = [x ^ y ^ z for x, y, z in zip(hecke, diamond, identity, strict=True)]
        top = graded(basis, b, 2)
        for p, j in basis:
            if p == 1 and j >= 2:
                assert top.get((p, j), []) == ([1] if ell in (3, 11) else [])
                checks["nonzero B on first line"] += bool(top.get((p, j)))
        checks["B"] += len(b)
        powers = [identity, hecke]
        walks = [identity]
        high, low = identity, [0]*len(basis)
        for n in range(1, 97):
            if n >= 2:
                powers.append([combine(hecke, x) ^ combine(diamond, y)
                               for x, y in zip(powers[-1], powers[-2], strict=True)])
            upper = [x ^ combine(hecke, x) ^ combine(diamond, y)
                     for x, y in zip(high, low, strict=True)]
            low = [x ^ y for x, y in zip(high, low, strict=True)]
            high = upper
            walks.append(high)
        for power in POWERS:
            for n in range(1, 13):
                action = [reduce(xor, (powers[power*i][j] for i in subsets(n)))
                          for j in range(len(basis))]
                assert action == walks[power*n]
                drop = power*n-1
                lead = graded(basis, action, drop)
                checks["walk"] += len(action)
                checks["strictly better"] += sum(n*(power-1) < p+j <= drop for p, j in basis)
                for p, j in basis:
                    if p == 1 and j >= drop:
                        assert lead.get((1, j), []) == ([1] if coefficient_top(ell, n) else [])
                        checks["leading"] += 1
        actions[ell] = powers
    print("Matrices", dict(checks))
    return fit, actions


def differences(table):
    return [[reduce(xor, (table[i][j] for i in subsets(u) for j in subsets(v)))
             for v in range(len(table))] for u in range(len(table))]


def rank(table):
    pivots = {}
    for row in table:
        value = packed(row)
        while value and value.bit_length() in pivots:
            value ^= pivots[value.bit_length()]
        if value:
            pivots[value.bit_length()] = value
    return len(pivots)


def progression(rows, length, stride, counts):
    size = len(rows)
    for step in (1, 3, 5, 7, stride, 2*stride):
        for e, f in product(range(size), repeat=2):
            samples = [[rows[(e+step*i) % size][(f+step*j) % size]
                        for j in range(size)] for i in range(size)]
            line = [row[0] ^ row[1] for row in samples]
            order = rank([line[i:]+line[:i] for i in range(size)])
            if step % 2:
                assert order == length and rank(samples) >= length-1
                counts["odd stride"] += 1
            else:
                assert order < length
                counts["even failure"] += 1


def mixed(fit, actions, stride):
    counts = Counter()
    end, cap = 1024, 1 << 19
    for r in range(2, 5):
        m = 1 << (r-1)
        odd = block(2*m, 2*m-1, cap)
        for s in range(1, m+1):
            for power in POWERS:
                length, excess = divmod(m-s+2, power)
                if excess or length < 2:
                    continue
                size = 1 << (length-1).bit_length()
                assert end << s <= cap
                delta = odd_squares(1, end << s)
                poly = multiply(delta, packed(odd[:(end << s)+1]), (1 << ((end << s)+1))-1)
                start = fit(section(poly, 1 << s, end))
                for core, ell in ((1, 5), (1, 3), (1, 7), (19, 5)):
                    state = start if core == 1 else combine(actions[core][power], start)
                    rows = []
                    for e in range(size):
                        first = combine(actions[ell][power*e], state)
                        row = []
                        for f in range(size):
                            value = combine(actions[13][power*f], first) & 1
                            n = (core*ell**e*13**f)**power << s
                            if n <= cap:
                                direct = sum(odd[n-v*v] for v in range(1, isqrt(n)+1, 2)) % 2
                                assert value == direct
                                counts["direct", core] += 1
                            row.append(value)
                        rows.append(row)
                    coefficients = differences(rows)
                    for u, row in enumerate(coefficients):
                        for v, value in enumerate(row):
                            if u+v < length:
                                continue
                            expect = u+v == length and bool(u*v) and coefficient_top(ell, u)
                            assert value == expect
                            counts["graded"] += 1
                    delta_row = [row[1] ^ row[0] for row in rows]
                    order = rank([[delta_row[(i+j) % size] for i in range(size)] for j in range(size)])
                    period = next(d for d in range(1, size+1) if delta_row[d:]+delta_row[:d] == delta_row)
                    if ell == 5:
                        assert (period, order) == (size, length) and rank(rows) >= length-1
                        progression(rows, length, stride, counts)
                        assert any(rows[stride*e % size][stride*f % size] !=
                                   rows[stride*(e+size//2) % size][stride*f % size]
                                   for e, f in product(range(1, size+1), repeat=2))
                        counts["sharp"] += 1
                    else:
                        counts["control failed", ell] += order < length
                    print("Mixed", r, s, power, core, ell, length, rank(rows), order, period)
    assert all(counts["control failed", ell] for ell in (3, 7))
    print("Mixed checks", dict(counts))


def direct():
    cap = 1 << 19
    counts = Counter()
    for r in range(2, 6):
        m = 1 << (r-1)
        odd = block(2*m, 2*m-1, cap)
        for s in range(1, m+1):
            result = {}

            def coefficient(u):
                if u not in result:
                    end = u << s
                    result[u] = sum(odd[end-v*v] for v in range(1, isqrt(end)+1, 2)) % 2
                return result[u]

            for ell in PRIMES:
                for power in POWERS:
                    n = 1
                    while ell**(n*power) << s <= cap:
                        actual = reduce(xor, (coefficient(ell**(i*power)) for i in subsets(n)))
                        counts["all"] += 1
                        j = m-s
                        if n*power-1 > j:
                            assert actual == 0
                            counts["zero"] += 1
                        elif n*power-1 == j:
                            counts["tie"] += 1
                            assert actual == coefficient_top(ell, n)
                            counts["tie failed at generator"] += not actual and ell != 7
                        else:
                            counts["lower"] += 1
                        n += 1
    print("Direct", dict(counts))


def physical():
    def prime(n):
        return all(n % d for d in range(3, isqrt(n)+1, 2))

    primes = [1+(k << 23) for k in range(1, 512) if prime(1+(k << 23))]
    assert len(primes) == 44
    powers = [(q-1) & (1-q) for q in primes]
    stride = lcm(*((q-1)//p for q, p in zip(primes, powers, strict=True)))
    assert stride % 2
    base = next(d for d in range(7, 1024, 2) if d != 13 and prime(d)
                and all(pow(d << 48, p, q) != 1 for q, p in zip(primes, powers, strict=True)))
    assert base == 19
    for q, p in zip(primes, powers, strict=True):
        assert pow(5, stride*p, q) == pow(13, stride*p, q) == 1
        assert pow(base << 48, 1 << 22, q) != q-1
    print("Primitive core, stride, stride bits, largest power of two", base, stride,
          stride.bit_length(), max(powers))
    k = 1 << 22
    h = 100663296
    bins = []
    for t in range(1, 49):
        j = (k//2)*t-1
        if not 32966563 <= j <= 55532139:
            continue
        r, s = 2*j-2, 2*(h-j)
        b = r-1-22
        assert b == k*t-27 and s == k*(48-t)+2
        assert b-1 >= max(powers).bit_length()-1
        assert (s-2)//k < 1 << 12 and b > 12
        bins.append((t, j, b))
    assert len(bins) == 11
    print("First and last (t, j, binary period log)", bins[0], bins[-1])
    return stride


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    certificate()
    fitted, operators = matrices()
    direct()
    mixed(fitted, operators, physical())
