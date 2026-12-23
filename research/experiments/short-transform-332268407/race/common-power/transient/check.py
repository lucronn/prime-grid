"""Compare the rank-one formula against direct sections on every branch."""

from collections import Counter
from functools import cache
from math import isqrt


def times(a, b, width):
    answer = 0
    while b:
        bit = b & -b
        answer ^= a << (bit.bit_length() - 1)
        b ^= bit
    return answer & ((1 << width) - 1)


def divide(a, b, width):
    assert b & 1
    answer = 0
    while a:
        bit = a & -a
        answer |= bit
        a ^= (b << (bit.bit_length() - 1)) & ((1 << width) - 1)
    return answer


def valuation(a):
    return (a & -a).bit_length() - 1


def xor(values):
    answer = 0
    for value in values:
        answer ^= value
    return answer


def delta(width):
    return sum(1 << (j*j) for j in range(1, isqrt(width - 1)+1, 2))


def powers(k):
    D = 1 << k
    return [pow(5, i, 4*D) for i in range(D)]


def weights(k):
    # Lucas coefficients of (1+z)^i.
    return [sum(1 << j for j in range(i+1) if i & j == j) for i in range(1 << k)]


def lambert(k):
    """Compute W(q) directly through q^D and R(t) through t^(D-1)."""
    D = 1 << k
    chi = {}
    for a, w in zip(powers(k), weights(k)):
        chi[a] = chi[4*D-a] = w
    W = [0]*(D+1)
    for d in range(1, 2*D+2, 2):
        for j in range(d//2, D+1, d):
            W[j] ^= chi[d]
    # Divide by sqrt(Delta/q).
    squares = [j*j//2 for j in range(3, isqrt(2*D+1)+1, 2)]
    for j in range(D+1):
        W[j] ^= xor(W[j-s] for s in squares if s <= j)
    assert W[0] == 1
    ratio = []
    for j in range(D):
        ratio.append(W[j] ^ xor(times(W[s], ratio[j-2*s], D)
                                for s in range(1, j//2+1)))
    t = delta(D+1)
    tp = 1
    for j in range(D):
        for s in range(j+1, D):
            if tp >> s & 1:
                ratio[s] ^= ratio[j]
        tp = times(tp, t, D)
    assert ratio[0] == 1 and valuation(ratio[1]) == 1
    assert all(not r or valuation(r) >= j for j, r in enumerate(ratio))
    C = times(chi[2*D-1], xor(W[D-j] for j in range(D+1) if t >> j & 1), D)
    assert valuation(C) == k
    return W, ratio, C


def transient(k, n, width):
    """Compute the second summand of (5) as q rows of packed z bits."""
    D = 1 << k
    L = D-k-n
    assert 0 < L and 2*L < D and 2*n+k >= D
    mask = (1 << L)-1
    W, R, C = lambert(k)

    def mul(a, b):
        return times(a, b, L)

    # T has only L relevant rows. All right shifts take place at precision D.
    matrix = [[]]
    for row in range(1, L+1):
        entries = []
        for e in range(1, min(2*row, L)+1):
            j = 2*row-e
            coefficient = (R[j] << e) >> (row+1)
            if coefficient & mask:
                entries.append((e, coefficient & mask))
        matrix.append(entries)

    def T(vector):
        return [xor(mul(value, vector[e]) for e, value in row) for row in matrix]

    def project(vector):
        for _ in range(1 << (L-1).bit_length()):
            vector = T(vector)
        return vector

    # Solve P=U(1)+zT(P-1) on the positive rows.
    initial = [0] + [(R[2*j] >> j) & mask for j in range(1, L+1)]
    positive = initial
    for _ in range(L):
        positive = [a ^ mul(2, b) for a, b in zip(initial, T(positive))]
    projection = project([0, 1] + positive[1:L])
    step = T(projection)
    beta = divide(step[1], projection[1], L)
    assert step == [mul(beta, b) for b in projection]
    assert project(projection) == projection

    scale = C >> k
    for _ in range(n):
        scale = mul(scale, beta)
    scale = divide(scale, 1 ^ mul(beta, beta) << 2, L)
    # Substitute x=z Delta(q), divide by z and multiply by W.
    polynomial = [0]*width
    t = delta(width)
    tp = 1
    for j in range(1, L+1):
        tp = times(tp, t, width)
        coeff = mul(projection[j] << (j-1), scale)
        for i in range(width):
            if tp >> i & 1:
                polynomial[i] ^= coeff
    result = [xor(mul(W[s], polynomial[i-s]) for s in range(i+1)) << (k+n)
              for i in range(width)]
    assert valuation(result[1]) == k+n
    return result


@cache
def children(e, r):
    choices = []
    c = 2*r+1
    while True:
        if c <= r and (c+e) % 2 == 0:
            choices.append(((e+c)//2, r-c))
        if not c:
            break
        c = (c-1) & (2*r+1)
    return choices


def sections(terms, count):
    for _ in range(count):
        result = set()
        for e, r in terms:
            result.symmetric_difference_update(children(e, r))
        if result == terms:
            return result
        terms = result
    return terms


def direct(k, m, A, width):
    """Sum all shifted H rows and remove their eventual stationary part."""
    D = 1 << k
    terms = set()
    for a in range(1, A+1):
        terms ^= sections({(1-2*D+(1 << (2*a)), D)}, m)
    fixed = sections(terms, D+1)
    assert sections(fixed, 1) == fixed
    terms ^= fixed
    assert all(e > 0 for e, r in terms)
    t = delta(width)
    tp = [1]
    for _ in range(width):
        tp.append(times(tp[-1], t, width))
    result = [0]*width
    for a, weight in zip(powers(k), weights(k)):
        h = []
        for j in range(k):
            period = 4 << j
            b = period//2 - 1
            series = ((a >> (j+1)) ^ (a >> (j+2))) & 1
            for sign in (-1, 1):
                for d in range(sign*a*b % period, width, period):
                    for l in range(d, width, d):
                        series ^= 1 << l
            h.append(series)
        H = [1]
        for r in range(1, D):
            j = valuation(r)
            H.append(times(H[r-(1 << j)], h[j] ^ (r >> (j+1) & 1), width))
        bits = xor(times(tp[e], H[r], width) for e, r in terms if e < width)
        for i in range(width):
            if bits >> i & 1:
                result[i] ^= weight
    return result


def check():
    totals = Counter()
    for k in range(3, 7):
        D = 1 << k
        width = D
        for n in sorted({(D-k+1)//2, (D-k)*2//3, D-k-1}):
            for A in ((D+k+2-n)//2, (D+k+2-n)//2 + 3):
                m = 2*A+n
                assert m-k-1 >= D
                actual = direct(k, m, A, width)
                expected = transient(k, n, width)
                assert actual == expected, (k, n, m)
                totals["shifted cases"] += 1
                totals["shifts"] += A
                totals["branch coefficients"] += D*width
    print(dict(totals))


if __name__ == "__main__":
    check()
