"""All odd traces and the cubic sign split, with tiny direct field controls."""

from collections import Counter
from math import isqrt

from quadratic_line_radius_strip_singular_grid_blocktheta import POLYNOMIALS


def field_rows(n, checks):
    """Compute signed elliptic traces by the affine equation over a binary field."""
    q = 1 << n

    def multiply(a, b):
        result = 0
        while b:
            if b & 1:
                result ^= a
            a <<= 1
            if a & q:
                a ^= POLYNOMIALS[n]
            b >>= 1
        return result

    square = [multiply(t, t) for t in range(q)]
    cube = [multiply(square[t], t) for t in range(q)]
    assert len(set(cube)) == q
    tr = []
    for t in range(q):
        value = t
        for _ in range(n-1):
            value = square[value] ^ t
        assert value in (0, 1)
        tr.append(value)

    # Bit t is the affine point test Tr(t + a/t^2), for t nonzero.
    reciprocal_squares = []
    for t in range(1, q):
        u = t
        for _ in range(n-2):
            u = multiply(square[u], t)
        reciprocal = square[square[u]]
        assert multiply(reciprocal, square[t]) == 1
        reciprocal_squares.append(reciprocal)
    fixed = sum(tr[t] << (t-1) for t in range(1, q))
    linear = [sum(tr[multiply(1 << j, v)] << i
                  for i, v in enumerate(reciprocal_squares)) for j in range(n)]

    trace = [1-q]*q
    for b in range(1, q):
        value = fixed
        for j, term in enumerate(linear):
            if cube[b] & (1 << j):
                value ^= term
        trace[b] = 2*value.bit_count()-(q-1)
        assert trace[b] % 4 == 1
        assert (trace[b] % 3 != 0) == tr[b]
        checks["parameters"] += 1

    seen = Counter()
    for w in range(q):
        b = 1 ^ square[square[w]] ^ w
        seen[b] += 1
        sign = (-1)**(1+n//4+tr[cube[w] ^ w])
        assert trace[b] % 3 == sign % 3
        wrong = (-1)**(1+n//4+tr[cube[w]])
        checks["wrong signs"] += trace[b] % 3 != wrong % 3
        checks["signs"] += 1
    assert all(seen[b] == 2*tr[b] for b in range(q))
    return trace[1:]


def moments(word, width):
    """The low coefficients of the polynomial in z, stored as bits."""
    bits = 0
    for m in word:
        for j in range(width):
            if j & m == j:
                bits ^= 1 << j
    return bits


def check(heights):
    counts = Counter()
    for n in heights:
        q, k = 1 << n, n//2
        traces = field_rows(n, counts)
        histogram = Counter(traces)
        bound = isqrt(4*q)
        assert min(traces) >= -bound and max(traces) <= bound
        for x in range(-bound, bound+1):
            if x % 4 != 1:
                continue
            label = 4*q-x*x
            pairs = sum(label % r == 0 for r in range(1, isqrt(label)+1))
            assert histogram[x] % 2 == pairs % 2
            counts["traces"] += 1

        def m(x):
            return (q+x-1)//4

        values = [m(x) for x in traces]
        divisible = [m(x) for x in traces if x % 3 == 0]
        units = [m(x) for x in traces if x % 3]
        assert moments(values, n+1) == (1 << n)+1
        assert moments(divisible, k+1) == (1 << k)+1
        assert moments(units, k+1) == 1 << k
        for sign in (1, -1):
            selected = [m(x) for x in traces if (x-sign) % 3 == 0]
            assert moments(selected, k) == ((k+1)//2 % 2) << (k-1)
        for power in range(n.bit_length()+1):
            width = 1 << power
            odd = {j for j, c in Counter(v % width for v in values).items() if c % 2}
            assert (odd == {0}) == (width <= n)
            if width == n+1:
                assert odd == set(range(1, width))
            counts["tables"] += 1
    assert counts["wrong signs"] > 0
    print(heights, dict(counts))


if __name__ == "__main__":
    check((3, 5, 7))
    check((9, 11))
