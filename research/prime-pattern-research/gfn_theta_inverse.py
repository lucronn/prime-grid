"""Small formal-series checks for the direct inverse of the weighted quartic."""

from collections import Counter
from math import isqrt

from gfn_theta_join import odd_squares, terms, theta
from gfn_theta_walk import multiply, power, valuation
from gfn_theta_weights import substitution


LIMIT = 4097
DEGREE = LIMIT - 1
LEVELS = range(2, 7)
MASK = (1 << (DEGREE + 1)) - 1
DELTA = odd_squares(1, LIMIT)


def field_product(a, b):
    value = 0
    while b:
        if b & 1:
            value ^= a
        b >>= 1
        a <<= 1
        if a & 16:
            a ^= 0b10011
    return value


# One little-endian byte per coefficient, with only its low nibble used.
TIMES = tuple(bytes(field_product(a, b) for b in range(16)) + bytes(240)
              for a in range(16))


def field_power(value, exponent):
    answer = 1
    while exponent:
        if exponent & 1:
            answer = TIMES[value][answer]
        value = TIMES[value][value]
        exponent >>= 1
    return answer


def coefficient(poly, degree):
    return (poly >> (8 * degree)) & 255


def sparse(poly, limit, spacing=1):
    groups = {}
    for i in range(limit // spacing + 1):
        value = coefficient(poly, i)
        if value:
            groups.setdefault(value, []).append(8 * i * spacing)
    return groups


def field_times(poly, groups, limit):
    data = poly.to_bytes(limit + 1, "little")
    result = 0
    for c, shifts in groups.items():
        multiple = poly if c == 1 else int.from_bytes(data.translate(TIMES[c]), "little")
        for shift in shifts:
            result ^= multiple << shift
    return result & ((1 << (8 * (limit + 1))) - 1)


def binary_inverse():
    # W(Delta)=Delta/z. Eliminate powers of Delta one leading term at a time.
    residual = DELTA >> 1
    result = 0
    basis = 1
    for i in range(DEGREE + 1):
        if residual >> i & 1:
            residual ^= basis
            result |= 1 << i
        basis = multiply(basis, DELTA, MASK)
    assert residual == 0
    return result


def marked_inverse(eta, limit):
    # U=V/z computed by the quartic recursion, before any inversion.
    unit = bytearray(limit + 1)
    for i in range(1, limit + 2):
        if i % 4 == 0:
            unit[i - 1] = TIMES[eta][field_power(unit[i // 4 - 1], 4)]
        elif i % 2 and isqrt(i)**2 == i:
            unit[i - 1] = 1
    packed = int.from_bytes(unit, "little")
    # P -> P(V) multiplies terms whose i-th index bit is set by U^(2^i),
    # high bits first. Undo the factors low bits first. On the selected
    # part the same-bit multiplier is the even section, (Delta/z)^(2^i).
    inverse_even = power(DELTA >> 1, (1 << limit.bit_length()) - 1, (1 << (limit + 1)) - 1)
    result = packed
    stages = []
    for i in range(limit.bit_length()):
        step = 1 << i
        selected = int.from_bytes(bytes(255 if j & step else 0 for j in range(limit + 1)), "little")
        coeffs = bytes(field_power(c, step) for c in unit[:limit // step + 1])
        extra = sparse(int.from_bytes(coeffs, "little") ^ 1, limit, step)
        shifts = [8 * j * step for j in range(limit // step + 1) if inverse_even >> j & 1]
        recovered = field_times(result & selected, {1: shifts}, limit)
        result ^= field_times(recovered, extra, limit)
        stages.append((selected, extra))
    check = result
    for selected, extra in reversed(stages):
        check ^= field_times(check & selected, extra, limit)
    assert check == packed
    return result


def pascal():
    # binom(-3k-2,k) = (-1)^k binom(4k+1,k). Retain Pascal rows for the folds.
    rows = []
    positive = []
    row = 1
    for n in range(4 * 4095 + 2):
        if n <= DEGREE // 16:
            rows.append(row)
        if n % 4 == 1 and row >> (n // 4) & 1:
            positive.append(n // 4)
        row ^= row << 1
    assert positive == [(4**j - 1) // 3 for j in range(7)]
    print("Pascal support", positive)
    return rows


def components(w_series):
    step = power(w_series, 16, MASK)
    current = w_series
    direct = {}
    comparisons = 0
    for n in range(17, LIMIT + 1, 16):
        current = multiply(current, step, MASK)
        marks = Counter()
        for b in range(1, isqrt(n - 1) + 1):
            a = isqrt(n - b * b)
            if a % 2 and a * a + b * b == n:
                marks[valuation(b)] += 1
        for j in range(7):
            degree = n - 1 - 4**j
            actual = (current >> degree) & 1 if degree >= 0 else 0
            assert actual == marks[j] % 2
            comparisons += 1
        direct[n] = tuple(j for j, count in marks.items() if count % 2)
    print("Direct binary components", comparisons)
    return direct


def binary_sections(w_series):
    sections = {}
    for h in LEVELS:
        q = 4**h
        leads = []
        for j in range(2, h + 1):
            section = 0
            for a in range(1, (DEGREE + 4**j) // q + 1):
                section |= ((w_series >> (q * a - 4**j)) & 1) << (a - 1)
            sections[h, j] = section
            if j == h:
                limit = DEGREE // q
                change = substitution(DELTA, limit)
                assert change(section) == terms(theta(q // 4, limit))
                change.cache_clear()
                continue
            bound = (4**(2 * j - 1) - 1) // q
            first = valuation(section) if section else None
            assert first is None or first >= bound
            if 2 * j - 1 >= h and bound < DEGREE // q:
                assert first == bound
            leads.append((j, bound, first))
        print("h, unary coefficients, (j, bound, first)", h, DEGREE // q + 1, leads)
    return sections


def folded(n, h, eta, twist, sections, rows, correct=True):
    value = 0
    for j in range(2, h + 1):
        weight = field_power(eta, (4**j - 1) // 3)
        for ell in range((n - 1) // 3 + 1):
            a = n - 3 * ell
            top = a - 1 - (correct and j == h)
            assert top >= -1
            if (top == -1 or rows[top] >> ell & 1) and sections[h, j] >> (a - 1) & 1:
                value ^= weight
            weight = TIMES[weight][twist]
    return value


def scalar_checks(eta, inverse, direct, counts):
    step = sparse(inverse, DEGREE, 16)
    current = inverse
    answers = {}
    for n, marks in direct.items():
        current = field_times(current, step, DEGREE)
        truth = 0
        for j in marks:
            truth ^= field_power(eta, (4**j - 1) // 3)
        answers[n] = truth
        actual = coefficient(current, n - 2)
        assert actual == truth
        counts["original"] += 1
        wrong = actual ^ TIMES[eta][coefficient(current, n - 5)]
        counts["Jacobian errors"] += wrong != truth
    return answers


def checks(eta, direct, sections, rows):
    counts = Counter()
    inverse = marked_inverse(eta, DEGREE)
    answers = scalar_checks(eta, inverse, direct, counts)
    for h in LEVELS:
        q = 4**h
        limit = DEGREE // q
        twist = field_power(eta, q)
        conjugate = marked_inverse(twist, limit)
        assert all(coefficient(conjugate, i) == field_power(coefficient(inverse, i), q)
                   for i in range(limit + 1))
        factor = sparse(conjugate, limit)
        current = 1
        section = []
        for w in range(1, limit + 1):
            n = 1 + q * w
            actual = coefficient(inverse, q * w - 1)
            assert actual == folded(w, h, eta, twist, sections, rows)
            section.append(actual)
            counts["section"] += 1
            wrong = folded(w, h, eta, twist, sections, rows, False)
            counts["last errors"] += wrong != actual
            wrong = folded(w, h, eta, eta, sections, rows)
            counts["twist errors"] += wrong != actual
            current = field_times(current, factor, limit)
            contracted = 0
            for i, value in enumerate(section):
                contracted ^= TIMES[value][coefficient(current, w - 1 - i)]
            assert contracted == answers[n]
            counts["contracted"] += 1
            if w % 2:
                low = 0
                for j in direct[n]:
                    if j <= h:
                        low ^= field_power(eta, (4**j - 1) // 3)
                if w < q // 4 - 1:
                    assert low == answers[n]
                    counts["short"] += 1
                else:
                    counts["long"] += 1
                    counts["long errors"] += low != answers[n]
    assert counts["Jacobian errors"] and counts["last errors"] and counts["long errors"]
    assert counts["twist errors"] or eta == 1
    print("eta", eta, dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    pascal_rows = pascal()
    binary = binary_inverse()
    panel = components(binary)
    parts = binary_sections(binary)
    for point, order in ((1, 1), (field_power(2, 3), 5), (2, 15)):
        assert next(k for k in range(1, 16) if field_power(point, k) == 1) == order
        checks(point, panel, parts, pascal_rows)
