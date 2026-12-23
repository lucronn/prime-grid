"""Complete rotation moments and losses of the two closest midpoint signs."""

from collections import Counter
from fractions import Fraction as F
from math import gcd

import numpy as np

from gfn_cm_trace import fields, squares
from structure import primes_through


def odd_floor(beta):
    return 2*sum(max(0, 1-j*beta)**2 for j in (4, 12, 20, 6, 22))


def even_floor(beta, m):
    finite = F(8*(m+1), m*m)
    return 2*sum(max(0, value)**2 for value in
                 (1-8*beta, 1-24*beta, F(1, 2)-8*beta-finite))


def signs(m):
    """Entry i is chi(1-g^i). The only zero is at i=0."""
    p = m*m+1
    support = [q for q in primes_through(m) if m % q == 0]
    g = next(z for z in range(2, p) if all(pow(z, (p-1)//q, p) != 1 for q in support))
    table, _ = squares(p)
    chi = 2*np.asarray(table, dtype=np.int8)-1
    chi[0] = 0
    row = np.array([pow(g, i, p) for i in range(m)], dtype=np.int64)
    column = np.array([pow(g, m*i, p) for i in range(m)], dtype=np.int64)
    values = np.empty((m, m), dtype=np.int8)
    for start in range(0, m, 128):
        chunk = 1-column[start:start+128, None]*row[None, :]
        values[start:start+128] = chi[chunk % p]
    assert np.count_nonzero(values) == m*m-1 and values[0, 0] == 0
    return values.ravel(), g, chi


def losses(m, word, k, counts):
    n = m*m//2
    errors = Counter()
    for start in range(1, 2*n, 1 << 17):
        idx = np.arange(start, min(start+(1 << 17), 2*n), 2, dtype=np.int64)
        tests = word[idx] != word[(idx+n) % (2*n)]
        idx = idx[tests]
        for eta in (1, -1):
            initial = idx[word[idx] == eta]
            errors["size", eta] += len(initial)
            output = initial*(m+k)
            for sign in (1, -1):
                shifted = (output + (n if sign < 0 else 0)) % (2*n)
                values = word[shifted]
                assert np.all(values != 0)
                errors[eta, sign] += int(np.count_nonzero(values < 0))
    minority = []
    for eta in (1, -1):
        assert errors["size", eta] == n//4
        for sign in (1, -1):
            b = errors[eta, sign]
            minority.append(F(min(b, n//4-b), n//4))
            counts["branch_tests"] += 1
    return min(minority)


def literal_moment(m, d, g, chi):
    # Evaluate the quartic expansion independently, using one index ratio.
    p, length = m*m+1, d*m
    xs = np.arange(p, dtype=np.int64)
    first = chi[(1-xs) % p]
    result = []
    for i in range(m//(4*d)):
        a = pow(g, 2*d*m*(2*i+1), p)
        pair = first*chi[(1-a*xs) % p]
        total = 0
        for j in range(length):
            b = pow(g, m//d*j, p)
            term = int((pair*pair[(b*xs) % p]).sum())
            if b == 1:
                assert term == p-2
            elif b == a or a*b % p == 1:
                assert abs(term) <= 2
            else:
                assert term <= 2*m-1
            total += term
        result.append(length*total)
    return result


def moment(m, d, word, g, chi, beta, counts):
    p, length = m*m+1, d*m
    rows = word.reshape(length, m//d).T
    lags = list(range(2*d*d, length, 4*d*d))
    assert len(lags) == m//(4*d)
    # Each complete sum includes y=0, with all L signs positive.
    full = [length*length for _ in lags]
    selected = Counter()
    for i, row in enumerate(rows):
        mask = int.from_bytes(np.packbits(row < 0, bitorder="little"), "little")
        limit = (1 << length)-1
        cache = {}
        for index, j in enumerate(lags):
            rotated = ((mask << j) & limit) | (mask >> (length-j))
            value = length-2*(mask ^ rotated).bit_count()
            if i == 0:
                # The packed word treated f(1)=0 as +1 in two products.
                value -= int(row[j])+int(row[-j])
            cache[j] = value
            full[index] += length*value*value
        if i % 4 == 2:
            for j in ((1, 3, 5) if d == 1 else (2, 6)):
                a = i*j*d % length
                assert cache[a] == cache[-a % length]
                selected["Y", j] += cache[a]
        if d == 1 and i % 2:
            for j in (2, 6):
                a = i*j % length
                selected["X", j] += cache[a]-cache[(a+length//2) % length]
        if d == 2 and i % 8 == 4:
            a = i*d % length
            selected["W"] += cache[a]+cache[(a+length//2) % length]
    if m == 160:
        assert literal_moment(m, d, g, chi) == full
    cap = length*p+length*(length-1)*(2*m-1)
    assert max(full) <= cap
    denominator = (m*m//4)*length**2
    observed = F(sum(full), denominator)
    upper = F(len(lags)*cap, denominator)
    y_terms = []
    for j in ((1, 3, 5) if d == 1 else (2, 6)):
        corr = F(selected["Y", j], m*m//4)
        assert corr >= 1-4*j*beta
        y_terms.append(2*corr*corr)
    if d == 1:
        for j in (2, 6):
            diff = F(selected["X", j], m*m//2)
            assert diff >= 1-(4*j-2)*beta
            y_terms.append(2*diff*diff)
        assert odd_floor(beta) <= sum(y_terms) <= observed <= upper < 3
        assert beta > F(4279, 100000)
    else:
        mean = F(selected["W"], m*m//4)
        assert mean >= F(1, 2)-8*beta-F(8*(m+1), m*m)
        y_terms.append(2*mean*mean)
        assert even_floor(beta, m) <= sum(y_terms) <= observed <= upper < F(5, 4)
        assert m < 1024 or beta > F(1, 30)
    counts["lag_rows"] += len(lags)*len(rows)
    return observed


def comparisons(m, word, counts):
    for k in range(1, 16, 2):
        if gcd(m, k) != 1:
            continue
        odd = [losses(m, word, j, counts) for j in (k, -k)]
        even = [losses(m, word, j, counts) for j in (2*k, -2*k)]
        assert sum(odd) > F(1, 16)
        assert sum(even) > F(1, 15)
        assert 2*min(odd)+min(even) > F(1, 30)
        counts["quadruples"] += 1


def row_control(word):
    # On the first field a moving lag cannot be replaced by one fixed shift.
    m = 160
    idx = np.arange(2, m*m, 4)
    moving = word[idx]*word[idx*(1+m) % (m*m)]
    fixed = word[idx]*word[(idx+2*m) % (m*m)]
    assert F(int(moving.sum()), len(idx)) == F(1, 50)
    assert F(int(fixed.sum()), len(idx)) == F(-3, 200)


def run():
    assert odd_floor(F(4279, 100000)) > 3
    assert even_floor(F(1, 30), 1024) > F(5, 4)
    assert 2*((1-F(2, 8))**2+(1-F(6, 8))**2) == F(5, 4)
    # At M=16 the four indices ±2, ±6 on the order-eight cycle collide.
    assert len({i % 8 for i in (2, -2, 6, -6)}) == 2
    controls = {
        160: (.493750, .495625, .987656, .257539),
        224: (.491709, .497130, .993201, .233996),
        256: (.485596, .499023, 1.001190, .246368),
        384: (.498698, .493815, .989145, .248960),
    }
    counts = Counter()
    for m in fields(2000):
        if m % 32:
            continue
        word, g, chi = signs(m)
        if m == 160:
            row_control(word)
        rates = [min(losses(m, word, j, counts) for j in (k, -k)) for k in (1, 2)]
        moments = [moment(m, d, word, g, chi, rates[d-1], counts) for d in (1, 2)]
        results = tuple(round(float(x), 6) for x in rates+moments)
        if m in controls:
            assert results == controls[m], (m, results)
        if m <= 400:
            comparisons(m, word, counts)
        counts["fields"] += 1
        print(m, *results)
    print("Totals", dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable moment and branch checks")
    run()
