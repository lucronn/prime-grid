"""Reduced arithmetic checks for odd lengths in generalized Fermat squares."""

from itertools import count
from math import isqrt, prod


def primes(step, start=1):
    for multiplier in count(start):
        p = multiplier * step + 1
        if all(p % j for j in range(2, isqrt(p) + 1)):
            yield p


def root(order, p):
    for candidate in range(2, p):
        z = pow(candidate, (p - 1) // order, p)
        if all(pow(z, order // i, p) != 1 for i in range(2, order + 1) if order % i == 0):
            return z
    raise ArithmeticError("missing root")


def transform(row, eta, p, inverse=False):
    """Direct evaluation at odd powers of eta or coefficient recovery."""
    n = len(row)
    step = pow(eta, -1, p) if inverse else eta
    powers = [pow(step, i, p) for i in range(2 * n)]
    scale = pow(n, -1, p) if inverse else 1
    result = []
    for j in range(n):
        offset, stride = (j, 2 * j) if inverse else (0, 2 * j + 1)
        total = sum(x * powers[(offset + i * stride) % (2 * n)] for i, x in enumerate(row))
        result.append(total * scale % p)
    return result


def odd_square(row, p, fold):
    if len(row) == 3 and fold == 2:
        x, y, z = row
        basic = [(x*x + 4*y*z) % p, (2*x*y + 2*z*z) % p, (y*y + 2*x*z) % p]
        s0, s1, sm, s2, high = x*x, (x+y+z)**2, (x-y+z)**2, (x+2*y+4*z)**2, z*z
        twice_middle = s1 + sm - 2*s0 - 2*high
        tail = s2 - s0 - 2*twice_middle - 16*high - s1 + sm
        scaled = (6*s0 + 2*tail, 3*(s1-sm) - tail + 12*high, 3*twice_middle)
        assert [value * pow(6, -1, p) % p for value in scaled] == basic
        return basic
    r = len(row)
    result = [0] * r
    for i, x in enumerate(row):
        for j, y in enumerate(row):
            result[(i + j) % r] += x * y * (fold if i + j >= r else 1)
    return [x % p for x in result]


def binary_square(digits, phase, h, p, signs=True, fold=2):
    r = len(digits) // h
    eta = root(2 * h, p)
    rows = [[0] * h for _ in range(r)]
    sign = [-1 if signs and (i // h) % 2 else 1 for i in range(len(digits))]
    for i, x in enumerate(digits):
        rows[phase[i]][i % h] = sign[i] * x
    images = [transform(row, eta, p) for row in rows]
    squares = [odd_square(col, p, fold) for col in zip(*images)]
    out = [transform(col, eta, p, True) for col in zip(*squares)]
    return [sign[i] * out[e][i % h] % p for i, e in enumerate(phase)]


def twisted_square(digits, phase, r, p):
    t = next(t for t in range(2, p) if pow(t, r, p) == 2)
    weights = [pow(t, e, p) for e in phase]
    eta = root(2 * len(digits), p)
    image = transform([x * w % p for x, w in zip(digits, weights)], eta, p)
    raw = transform([x * x % p for x in image], eta, p, True)
    return [x * pow(w, -1, p) % p for x, w in zip(raw, weights)]


def direct(digits, ceilings):
    m = len(digits)
    result = [0] * m
    for i, x in enumerate(digits):
        for j, y in enumerate(digits):
            shift = ceilings[i] + ceilings[j] - ceilings[i + j]
            assert shift in (0, 1)
            value = x * y << shift
            result[(i + j) % m] += -value if i + j >= m else value
    return result


def lift(digits, phase, h, bound, d, use_parity, expected_first):
    # The first field divides d and has no odd-order r-th root of unity.
    p = d
    m = len(digits)
    r = m // h
    assert (p - 1) % r
    words = binary_square(digits, phase, h, p)
    product = p
    for p in primes(2 * h, 65536 // (2 * h)):
        if product > (1 if use_parity else 2) * bound:
            break
        if p == d:
            continue
        inverse = pow(product, -1, p)
        residues = binary_square(digits, phase, h, p)
        words = [x + product * ((y - x) * inverse % p) for x, y in zip(words, residues)]
        product *= p
    if use_parity:
        parity = [0] * m
        lookups = 0
        for i in range(m // 2):
            if 2 * phase[i] < r:
                parity[2*i] = (digits[i] + digits[i + m//2]) % 2
                lookups += 1
        assert lookups == m * (r + 1) // (4*r)
        wrong_first = words[0] if words[0] % 2 != parity[0] else words[0] - product
        assert wrong_first != expected_first and (wrong_first - expected_first) % product == 0
        return [x if x % 2 == bit else x - product for x, bit in zip(words, parity)]
    return [x if x * 2 <= product else x - product for x in words]


def carry(words, radices, fused=False):
    q = []
    for i, (x, radix) in enumerate(zip(words, radices)):
        if fused:
            x = x * radices[i - 1] + (words[i - 1] if i else -words[-1])
            radix *= radices[i - 1]
        q.append((x + radix // 2) // radix)
    incoming = [-q[-1]] + q[:-1]
    return [x - radix * u + v for x, radix, u, v in zip(words, radices, q, incoming)]


def bounded(words, radices, margin):
    return all(2 * abs(x) <= radix + 2 * margin for x, radix in zip(words, radices))


def run(r, s, a, k, d, use_parity, fused):
    h = 2**s
    m = r * h
    b = a << (k - s)
    common = d ** (2 ** (k - s))
    ceilings = [(b * i + r - 1) // r for i in range(2 * m)]
    w = [common**i << ceilings[i] for i in range(m + 1)]
    modulus = w[-1] + 1
    assert modulus == ((2**a * d**r) ** (2**k)) + 1
    radices = [w[i + 1] // w[i] for i in range(m)]
    phase = [(-b * i) % r for i in range(m)]
    assert len(set(zip(phase, (i % h for i in range(m))))) == m
    sizes = [h * (2*r - 1 - phase[(i + 2) % m]) * radices[i] * radices[(i + 1) % m]
             for i in range(m)]
    lo = min(radices)
    limit = h * (2*r - 1)
    if use_parity:
        margin = limit + 2
        assert lo >= 16 * margin
    else:
        margin = 1
        assert 4 * lo**3 > 4 * lo**2 + 2 * lo + 3 * (lo + 2)**2 * limit
    bounds = [size * (lo + 2 * margin)**2 // (4 * lo**2) for size in sizes]

    def evaluate(words):
        return sum(x * weight for x, weight in zip(words, w)) % modulus

    target = next(i for i in range(1, m, 2) if sizes[i] == max(sizes))
    digits = [radix // 2 for radix in radices]
    for i in range(target + 1, m):
        if i < target + m - i:
            digits[i] = -digits[i]
    expected = direct(digits, ceilings)
    if lo % 2 == 0:
        assert 4 * expected[target] == max(sizes)

    fields = primes(2 * m)
    split = next(p for p in fields if pow(2, (p - 1) // r, p) == 1)
    inert = next(p for p in primes(2 * m) if pow(2, (p - 1) // r, p) != 1)
    assert twisted_square(digits, phase, r, split) == [x % split for x in expected]
    reference = [x % inert for x in expected]
    assert binary_square(digits, phase, h, inert) == reference
    bad_sign = binary_square(digits, phase, h, inert, signs=False) != reference
    bad_fold = binary_square(digits, phase, h, inert, fold=1) != reference

    two_sweep_failures = 0
    for factor in (1, 3, 1, 3):
        assert bounded(digits, radices, margin)
        expected = direct(digits, ceilings)
        raw = lift(digits, phase, h, max(bounds), d, use_parity, expected[0])
        assert raw == expected
        assert all(abs(x) <= lim for x, lim in zip(raw, bounds))
        value = evaluate(digits)**2 * factor % modulus
        digits = [factor * x for x in raw]
        assert evaluate(digits) == value
        sweeps = 2 if use_parity else 3
        for step in range(1 if fused else sweeps):
            digits = carry(digits, radices, fused)
            assert evaluate(digits) == value
            if step == 1 and not bounded(digits, radices, margin):
                two_sweep_failures += 1
        assert bounded(digits, radices, margin)
    return m, bad_sign, bad_fold, two_sweep_failures


if __name__ == "__main__":
    for d, use_parity, fused in ((257, False, False), (65537, True, False), (65537, True, True)):
        cases = [run(r, s, a, k, d, use_parity, fused) for r in (3, 5, 7, 9) for s in (1, 2, 3, 4)
                 for a, k in ((1, s), (r - 1, s + 2))]
        print("d, fused, fixtures, squares, words", d, fused, len(cases), 4*len(cases), 4*sum(x[0] for x in cases))
        print("bad signs, bad folds, second sweep failures", [sum(col) for col in list(zip(*cases))[1:]])
        assert all(x[1] and x[2] for x in cases)
