"""Exact low-digit biases of the signed address at a fixed central suffix."""

from itertools import product

from quadratic_line_radius_strip_singular_grid_cmspinjoin import spin


def signed_output(bits):
    signs = [1 - 2*b for b in bits]
    signs[0] *= -1
    signs[-1] *= -1
    return spin(signs, False)[1]


def signed_log(bits):
    return LOG[signed_output(bits) % 32]


LOG = {pow(5, j, 32): j for j in range(8)}
ENDS = ((5, 1), (5, 5), (1, 3), (1, 7))


def linear(r, suffix):
    first = suffix[0]
    if len(suffix) == 1:
        last = (7 + 2*first) % 8
    else:
        last = (5 + 2*first + 4*suffix[1] + 4*(len(suffix) == 2)) % 8
    values = [5, 1] + [5]*(r-2)
    if last % 4 == 3:
        values[-2] ^= 4
    values[-1] = last
    return values


def compare(start, stop):
    words = missing = balanced = cells = 0
    for r in range(start, stop):
        for length in range(1, 4):
            for suffix in product((0, 1), repeat=length):
                base = signed_log((0,)*r + suffix)
                coeff = linear(r, suffix)
                counts = [0]*8
                for b in product((0, 1), repeat=r):
                    y = (signed_log(b + suffix) - base) % 8
                    counts[y] += 1
                    single = sum(a*t for a, t in zip(coeff, b))
                    adjacent = sum(x*y for x, y in zip(b, b[1:]))
                    skip = sum(x*y for x, y in zip(b, b[2:]))
                    assert y == (single + 2*adjacent + 4*skip) % 8
                    missing += y != (single + 2*adjacent) % 8
                    words += 1
                re, im = (counts[i]+counts[i+4]-counts[i+2]-counts[i+6]
                          for i in range(2))
                factor = 1 if r % 3 != 2 else 1 + (1 if coeff[-1] % 4 == 1 else -1)
                assert re*re + im*im == factor << r
                assert counts[:4] != counts[4:]
                balanced += factor == 0
                cells += 1
    print("Prefix range", start, stop-1, "words", words, "omissions", missing,
          "suffix cells", cells, "balanced at two bits", balanced)


# Ring (Z/9)[T]/(T^4+1), coefficients constant first.
ZERO = (0, 0, 0, 0)
ONE = (1, 0, 0, 0)


def rotate(c, shift):
    return tuple((c[(j-shift) % 4] * (1 if (j-shift) % 8 < 4 else -1)) % 9
                 for j in range(4))


def step(a, k):
    result = []
    for b in range(2):
        pairs = list(zip(a[b], a[2+b]))
        result.append(tuple((x+y) % 9 for x, y in pairs))
        result.append(rotate(tuple((x-y) % 9 for x, y in pairs), k+2*b))
    return result


def period():
    for col in range(4):
        a = [ZERO]*4
        a[col] = ONE
        for _ in range(273):
            a = step(a, 5)
        expected = [ZERO]*4
        expected[col] = (0, 7, 0, 2)
        assert a == expected
    a = step(step([ONE, ZERO, ZERO, ZERO], 5), 1)
    total = failures_mod_three = 0
    for r in range(4, 277):
        if r % 3 == 2:
            for k in (3, 7):
                final = step(step(a, 1), k)
                differences = [sum(x) % 9 for x in zip(*final)]
                assert any(differences)
                failures_mod_three += all(x % 3 == 0 for x in differences)
                total += 1
        a = step(a, 5)
    print("Period checks", total, "missed by modulus three", failures_mod_three)


# Evaluate at the four primitive eighth roots in the prime field.
P = 998244353


def advance(a, coeff, powers):
    u, v, w, x = a
    return ((u+w) % P, powers[coeff]*(u-w) % P,
            (v+x) % P, powers[(coeff+2) % 8]*(v-x) % P)


def apply(matrix, vector):
    return tuple(sum(x*y for x, y in zip(row, vector)) % P for row in matrix)


def skip_bulk(a, n, powers):
    columns = [advance([int(i == j) for i in range(4)], 5, powers) for j in range(4)]
    matrix = tuple(zip(*columns))
    while n:
        if n % 2:
            a = apply(matrix, a)
        matrix = tuple(zip(*(apply(matrix, col) for col in zip(*matrix))))
        n //= 2
    return a


def production(height, cap):
    differences = {}
    for index in (1, 3, 5, 7):
        root = pow(3, index*((P-1)//8), P)
        assert pow(root, 4, P) == P-1
        powers = [pow(root, i, P) for i in range(8)]
        a = advance(advance((1, 0, 0, 0), 5, powers), 1, powers)
        a = skip_bulk(a, height-cap-4, powers)
        for length in range(cap, 0, -1):
            for j, k in ENDS:
                value = sum(advance(advance(a, j, powers), k, powers)) % P
                for b in range(4):
                    key = length, j, k, b
                    differences[key] = (differences.get(key, 0) + value*powers[-b]) % P
            a = advance(a, 5, powers)
    assert all(differences.values())
    print("Nonzero conditional differences", len(differences))


def bank_checks(m):
    width = 4*m*m - 2*m + 2
    size = 1 << m
    logs = {pow(5, j, 4*size): j for j in range(size)}

    def read(settings):
        bits = [0]*(3*width)
        for index, setting in enumerate(settings):
            start = index*width + m + 1
            bits[start] = setting % 2
            for s in range(1, m):
                center = start + (2*s-1)*2*m
                bits[center+s] = 1
                bits[center] = (setting >> s) & 1
                bits[center+2*m] = 1 - bits[center]
        return logs[signed_output(bits + [1, 0]) % (4*size)]

    base = read([0, 0, 0])
    for j in range(3):
        outputs = []
        for t in range(size):
            settings = [0, 0, 0]
            settings[j] = t
            outputs.append((read(settings)-base) % size)
        assert len(set(outputs)) == size
        assert all(outputs[1 << s] % (2 << s) == 1 << s for s in range(m))
        if j == 0:
            reference = outputs
        assert outputs == reference
    if m == 2:
        for settings in product(range(size), repeat=3):
            assert read(settings) == (base + sum(reference[t] for t in settings)) % size
    print("Independent groups", m, "settings", 3*size)


if __name__ == "__main__":
    compare(3, 7)
    compare(7, 9)
    period()
    production(166490646, 128)
    for bits in (2, 3, 4):
        bank_checks(bits)
