"""Finite checks of the leading pivots, decomposition and shifted formula."""

from check import divide, lambert, times, valuation, xor


def leading(k):
    D = 1 << k
    _, R, _ = lambert(k)
    r = [v >> j & 1 for j, v in enumerate(R)]
    assert r == [int(j & (j-1) == 0) for j in range(D)]
    pivots = []
    for i in range(1, D//2+1):
        row = sum(r[2*i-j] << (j-1) for j in range(1, 2*i+1))
        for j, pivot in enumerate(pivots):
            if row >> j & 1:
                row ^= pivot
        assert valuation(row) == i-1
        pivots.append(row)
    return len(pivots)


def spectral(k, J, n, A):
    D = 1 << k
    mask = (1 << D)-1
    _, R, _ = lambert(k+1)
    L = 2*A-k-1
    B = n+L
    eps = L % 2
    length = L//2
    assert (J+1)*n-1 >= D and n-2+(J+1)*(L+2)-1 >= D

    def mul(a, b):
        return times(a, b, D)

    def add(x, y):
        assert len(x) == len(y)
        return [a ^ b for a, b in zip(x, y)]

    def scale(a, x):
        return [mul(a, b) for b in x]

    def product(x, y):
        assert len(x) == len(y)
        return xor(mul(a, b) for a, b in zip(x, y) if a and b)

    def apply(matrix, x):
        return [product(row, x) for row in matrix]

    def power(a, b):
        value = 1
        for _ in range(b):
            value = mul(value, a)
        return value

    def iterate(matrix, v, count):
        for _ in range(count):
            v = apply(matrix, v)
        return v

    # Work at z precision D on scaled positive coordinates 1,...,D-1.
    full = [[((R[2*i-j] << j) >> i) & mask if j <= 2*i else 0
             for j in range(D)] for i in range(D)]
    M = [row[1:] for row in full[1:]]
    tail = M
    changes = []
    eigenvalues = []

    for s in range(1, J+1):
        a = tail[0][0]
        b = tail[0][1:]
        c = [row[0] for row in tail[1:]]
        F = [row[1:] for row in tail[1:]]
        assert valuation(a) == s

        def ratio(vector, scalar):
            assert valuation(scalar) == s
            return [divide(v >> s, scalar >> s, D-s) for v in vector]

        u = [0]*len(c)
        for _ in range(D):
            u = ratio(add(c, apply(F, u)), a ^ product(b, u))
        value = a ^ product(b, u)
        assert add(c, apply(F, u)) == scale(value, u)
        eigenvalues.append(value)
        tail = [add(row, scale(v, b)) for row, v in zip(F, u)]
        assert all(not v or valuation(v) >= i for i, row in enumerate(tail, s+1)
                   for v in row)
        transpose = list(zip(*tail))
        ell = [0]*len(b)
        for _ in range(D):
            ell = ratio(add(b, apply(transpose, ell)), value)
        assert add(b, apply(transpose, ell)) == scale(value, ell)
        changes.append((u, ell))

    def split(x):
        values = []
        for u, ell in changes:
            w = add(x[1:], scale(x[0], u))
            values.append(x[0] ^ product(ell, w))
            x = w
        return values, x

    def join(values, w):
        for value, (u, ell) in reversed(list(zip(values, changes))):
            first = value ^ product(ell, w)
            w = [first] + add(w, scale(first, u))
        return w

    zeros = [0]*len(tail)
    for i in range(D-1):
        v = [int(i == j) for j in range(D-1)]
        values, w = split(v)
        assert join(values, w) == v
        after = [mul(a, b) for a, b in zip(values, eigenvalues)]
        assert join(after, apply(tail, w)) == apply(M, v)
        skipped = [mul(a, power(b, B)) for a, b in zip(values, eigenvalues)]
        assert join(skipped, zeros) == iterate(M, v, B)

    # Check (3) on a synthetic profile with both fixed and transient parts.
    P = iterate(full, [1] + [0]*(D-1), D)
    assert apply(full, P) == P
    positive = [1 << (i-1) for i in range(1, D)]
    values, w = split(positive)
    profile = add(P, [0] + positive)
    direct = [0]*(D-1)
    for r in range(length+1):
        before = iterate(full, profile, eps+2*r)
        after = iterate(M, before[:-1], n+2*(length-r))
        direct = add(direct, after)

    answer = []
    for j, lam in enumerate(eigenvalues, 1):
        def geometric(mu):
            if mu == lam:
                return power(lam, 2*length) if length % 2 == 0 else 0
            order = min(valuation(mu), j)
            size = D+2*order

            def exact_power(x, b):
                out = 1
                for _ in range(b):
                    out = times(out, x, size)
                return out

            numerator = exact_power(mu, 2*length+2) ^ exact_power(lam, 2*length+2)
            denominator = exact_power(mu, 2) ^ exact_power(lam, 2)
            return divide(numerator >> (2*order), denominator >> (2*order), D)

        # Invert I+(tail/lam)^2 by fixed point iteration.
        reduced = [[divide(v >> j, lam >> j, D-j) for v in row] for row in tail]
        rest = w
        for _ in range(D):
            rest = add(w, iterate(reduced, rest, 2))
        rest = scale(power(lam, 2*length), iterate(tail, rest, eps))
        inner = [mul(a, mul(power(mu, eps), geometric(mu)))
                 for a, mu in zip(values, eigenvalues)]
        assembled = add(scale(geometric(1), P), [0]+join(inner, rest))
        mode = split(assembled[:-1])[0][j-1]
        answer.append(mul(power(lam, n), mode))
    assert join(answer, zeros) == direct
    return {"k": k, "m": 2*A+n, "A": A, "slopes": list(map(valuation, eigenvalues))}


if __name__ == "__main__":
    print("Leading principal minors", leading(7))
    for case in [(4, 3, 5, 5), (5, 6, 5, 5), (5, 3, 9, 7)]:
        print(spectral(*case))
