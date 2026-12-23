"""Closed dyadic paths and the characteristic polynomial for the witness at five."""

from collections import Counter
from itertools import product

from quadratic_line_radius_strip_singular_grid_cmfivebranch import START, labels, step

IDENTITY = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def matrix(sign):
    return ((0, sign, 0), (-2*sign, 2*sign, -1), (-6*sign, 2*sign, 1))


def matmul(left, right):
    cols = tuple(zip(*right))
    return tuple(tuple(a*x+b*y+c*z for x, y, z in cols) for a, b, c in left)


def reversed_product(word):
    out = IDENTITY
    for e in word:
        out = matmul(out, matrix(e))
    return out


def trace_label(word):
    mat = reversed_product(word)
    return sum(mat[i][i] for i in range(3))+(1 << len(word))


def cone(r, modulus):
    """Solve for v/x congruent to -1 mod 4 with one extra equation bit."""
    s = -1
    precision = 4
    while precision < modulus:
        if (12*r*r-8*r*s+3*s*s+1) % (4*precision):
            s += precision
        precision *= 2
    assert (12*r*r-8*r*s+3*s*s+1) % (2*modulus) == 0
    return s % modulus


def graph(h):
    size = 1 << h
    period = 2*size
    modulus = 4*period
    logarithm = {pow(5, j, modulus): j for j in range(period)}
    rows = []
    for r in range(1, 2*size, 2):
        s = cone(r, modulus)
        gauge = (1+2*(s-3*r)) % modulus
        edges = []
        for sign in (1, -1):
            factor = (1+2*sign*(s-3*r)) % modulus
            dest = sign*s*pow(factor, -1, modulus) % modulus
            next_gauge = 1+2*(cone(dest, modulus)-3*dest)
            wt = factor*next_gauge*pow(gauge, -1, modulus) % modulus
            edges.append((dest//2 % size, logarithm[wt]))
        rows.append(edges)
    for x in range(size//2):
        first, second = rows[x], rows[x+size//2]
        assert first[0][0] == second[0][0] and first[1] == second[1]
        assert (first[0][1]-second[0][1]) % period == size
    return rows


def mobius(h):
    """Independent two-coordinate representation. The second weight is fixed."""
    size = 1 << h
    modulus = 8*size
    a = 2
    precision = 8
    while precision < 4*modulus:
        if (a*a+5*a+10) % (2*precision):
            a += precision
        precision *= 2
    b = -5-a
    ratio = a*pow(b, -1, precision) % precision
    assert (a*a+5*a+10) % precision == 0 and ratio % 8 == 2
    logarithm = {pow(5, j, modulus): j for j in range(2*size)}
    rows = []
    for x in range(size):
        minus = -(1+2*x)*pow(1+4*x, -1, size) % size
        plus = ((ratio-2)//4+ratio*x) % size
        rows.append(((minus, logarithm[(1+4*x)**2 % modulus]),
                     (plus, logarithm[b*b*pow(5, -1, modulus) % modulus])))
    return rows


def target(unit, n, modulus):
    return (unit+(1 << (n+1))+(1 << (2*n))*pow(unit, -1, modulus)) % modulus


def word_check():
    stats = Counter()
    rows = graph(5)
    modulus = 8*len(rows)
    for k in range(6):
        n = 2*k+1
        bits = 0
        for word in product((1, -1), repeat=n):
            value = trace_label(word)
            assert trace_label(word[::-1]) == value
            assert value % 8 == 5**(word.count(1) % 2)
            state = exponent = 0
            for _ in range(1+5//n+1):
                before = state
                exponent = 0
                for e in word:
                    state, jump = rows[state][e == -1]
                    exponent += jump
            assert before == state
            unit = pow(5, exponent, modulus)
            assert target(unit, n, modulus) == value % modulus
            stats["words"] += 1
            stats["unadjusted errors"] += unit != value % modulus
            bits ^= 1 << (value % modulus)
            if word != word[::-1]:
                continue
            sign = word[k]
            node = START if sign == -1 else (1, 3, 5)
            for e in reversed(word[:k]):
                node = step(node, e)
            u, v, x = node
            assert (4*u-3*v-x)**2 == 4*(1 if sign == -1 else 5)*value
            stats["palindromes"] += 1
        observed = 0
        for half in product((1, -1), repeat=k):
            node = START
            for e in half:
                node = step(node, e)
            observed ^= 1 << (node[2]**2 % modulus)
        square_mask = sum(1 << j for j in range(1, modulus, 8))
        assert bits & square_mask == observed
    print("Word controls", dict(stats))


def shift(x, i, period):
    """Multiply a packed group-ring word by the ith cyclic group element."""
    return ((x << i) & ((1 << period)-1)) ^ (x >> (period-i))


def mult(x, y, period):
    if x.bit_count() > y.bit_count():
        x, y = y, x
    out = 0
    while x:
        bit = x & -x
        out ^= shift(y, bit.bit_length()-1, period)
        x -= bit
    return out


def determinant(rows):
    """Reverse bordering with the Schur complement as a formal series in t."""
    size = len(rows)
    period = 2*size
    det = [1]
    for i in reversed(range(size)):
        degree = size-i
        border = [1]
        vector = [0]*size
        vector[i] = 1
        for _ in range(degree):
            nxt = [0]*size
            for j in range(i, size):
                for col, power in rows[j]:
                    if vector[col]:
                        nxt[j] ^= shift(vector[col], power, period)
            border.append(nxt[i])
            nxt[i] = 0
            vector = nxt
        updated = [0]*(degree+1)
        for a, y in enumerate(det):
            if y:
                for b in range(degree+1-a):
                    updated[a+b] ^= mult(y, border[b], period)
        det = updated
    return det


def valuation(word, period):
    """Order at Y=1 by comparing the two halves of each packed polynomial."""
    if not word:
        return period
    order = 0
    while period > 1:
        period //= 2
        high = word >> period
        low = word ^ (high << period)
        if high == low:
            order += period
            word = high
        else:
            word = low ^ high
    return order


def traces(det, n, period):
    # t times the logarithmic derivative of det(1+tA).
    out = [0]
    for k in range(1, n+1):
        value = det[k] if k < len(det) and k%2 else 0
        for j in range(1, min(k, len(det))):
            value ^= mult(det[j], out[k-j], period)
        out.append(value)
    return out


def closed_walks(rows, n):
    """Sum diagonal entries directly, without computing a determinant."""
    size = len(rows)
    totals = [0]*(n+1)
    for source in range(size):
        active = {source: 1}
        for length in range(1, n+1):
            nxt = {}
            for node, word in active.items():
                for dest, power in rows[node]:
                    nxt[dest] = nxt.get(dest, 0) ^ shift(word, power, 2*size)
            active = nxt
            totals[length] ^= active.get(source, 0)
    return totals


def comparisons():
    levels = 12
    stats = Counter()
    label_stats = Counter()
    visits = [START]
    counts = []
    for k in range(levels+1):
        counts.append(Counter(node[2] for node in visits))
        labels(k, Counter(abs(node[2]) for node in visits), label_stats)
        if k < levels:
            visits = [step(node, e) for node in visits for e in (1, -1)]
    for h in range(8):
        rows = graph(h)
        size = len(rows)
        period = 2*size
        modulus = 4*period
        det = determinant(rows)
        for j, coeff in enumerate(det):
            assert valuation(coeff, period) == min(period, (j*j+1)//2)
        stats["det coefficients"] += len(det)
        print("h, degree", h, max(j for j, value in enumerate(det) if value))
        powers = traces(det, 2*levels+1, period)
        assert powers == closed_walks(mobius(h), 2*levels+1)
        stats["independent traces"] += 2*levels+1
        for k, visits_at_k in enumerate(counts):
            n = 2*k+1
            expected = Counter()
            for x, count in visits_at_k.items():
                expected[x % (modulus//2)] ^= count & 1
            observed = {target(pow(5, j, modulus), n, modulus)
                        for j in range(period) if powers[n] >> j & 1}
            for w in range(1, modulus//2, 4):
                bit = w*w % modulus in observed
                assert bit == expected[w]
                stats["addresses"] += 1
                stats["odd"] += bit
                stats["wrong class"] += bit != (5*w*w % modulus in observed)
                stats["wrong root"] += bit != ((w+2)**2 % modulus in observed)
                if h:
                    paired = (w+modulus//4)**2 % modulus
                    stats["one less bit"] += paired in observed
                    assert paired != w*w % modulus
    assert all(stats[name] for name in ("wrong class", "wrong root", "one less bit"))
    print("Integer labels", dict(label_stats))
    print("Cyclic answers", dict(stats))


if __name__ == "__main__":
    word_check()
    comparisons()
