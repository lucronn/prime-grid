"""Check the two-variable strip formulas against literal digit triples."""

from time import process_time

# s tracks four times the input weight. Keep two extra s degrees for s^-2.
M = 256
CUTOFF = M // 2
ORDER = CUTOFF + 2
# At s degree j the ordinary factors have y degree at most 8j+8.
# Reserve another M/2 places for clearing the negative dyadic shifts.
STRIDE = 8 * ORDER + M // 2 + 32
KEEP = (1 << (STRIDE * ORDER)) - 1
OUTPUT = (1 << (STRIDE * CUTOFF)) - 1
POWERS = tuple(1 << i for i in range(M.bit_length() - 2))
FOURS = tuple(p for p in POWERS if p >= 4 and p.bit_length() % 2)
SQUARES = [
    sum((byte >> i & 1) << (2 * i) for i in range(8)).to_bytes(2, "little")
    for byte in range(256)
]


def product(a, b):
    """Carryless product with s^j y^i at bit j*STRIDE+i."""
    if a.bit_count() > b.bit_count():
        a, b = b, a
    result = 0
    while a:
        bit = a.bit_length() - 1
        result ^= b << bit
        a ^= 1 << bit
    return result & KEEP


def frobenius(poly, exponent):
    """Dyadic powering by spreading the occupied bit positions."""
    assert exponent > 0 and exponent & (exponent - 1) == 0
    while exponent > 1:
        data = poly.to_bytes((poly.bit_length() + 7) // 8, "little")
        poly = int.from_bytes(b"".join(SQUARES[n] for n in data), "little") & KEEP
        exponent //= 2
    return poly


def inverse(unit, mask=KEEP):
    """Invert a binary unit at the requested series precision."""
    tail = unit ^ 1
    assert unit & 1
    result = 1
    while tail:
        result ^= product(result, tail) & mask
        tail = frobenius(tail, 2) & mask
    return result


def series():
    """Return L, D, J, U, V and the two small positive cutoffs."""
    root = sum(1 << (STRIDE * j + 4) for j in range(1, ORDER, 2))
    r = frobenius(root, 2)
    ell = product(root, inverse(1 ^ r)) << 3
    ell2 = frobenius(ell, 2)
    ell4 = frobenius(ell2, 2)
    denominator = 1 ^ ell ^ (ell2 >> 2)
    inv = inverse(denominator)
    j = product(ell, inv)

    # Select powers of the argument L modulo four before substitution.
    ell3 = product(ell, ell2)
    ell5 = product(ell, ell4)
    ell7 = product(ell3, ell4)
    inv4 = frobenius(inv, 4)
    j1 = product(ell ^ (ell5 >> 2) ^ (ell5 >> 4), inv4)
    j3 = product(ell3 ^ (ell3 >> 2) ^ (ell7 >> 6), inv4)
    assert j1 ^ j3 == j ^ frobenius(j, 2)
    u = (j1 ^ j3) >> 1

    def odd(first, third):
        # Multiply by L before applying the two negative s shifts.
        a = product(ell, first)
        b = product(ell, third)
        first_term = (a >> (2 * STRIDE)) ^ product(r, a)
        third_term = b ^ (product(r, b) >> (2 * STRIDE))
        return (first_term ^ third_term) >> 4

    v = odd(j1, j3)
    return ell, denominator, j, u, v, odd(ell, 0), odd(ell, ell3 >> 2)


def formulas():
    """Compute the individual kernels and the separately telescoped sum."""
    ell, denominator, j, u, v, small2, small4 = series()
    kernels = {2: small2, 4: small4}
    current = v
    correction = product(ell, j) >> 1
    for p in POWERS[2:]:
        if p in FOURS:
            current ^= frobenius(u, p)
        poly = product(frobenius(denominator, p), current)
        if p in FOURS:
            poly ^= frobenius(correction, p)
        kernels[2 * p] = poly
    kernels[0] = current

    def shifted(poly, lower):
        # Clear y^(-M/2) from the aggregate by multiplying by y^(M/2).
        value = 0
        for p in POWERS:
            if p >= lower:
                value ^= poly << (M // 2 - 2 * p)
        return value

    z = ell >> 2
    combined = (small2 << (M // 2 - 2)) ^ (small4 << (M // 2 - 4))
    combined ^= shifted(v, 4)
    combined ^= product(v, frobenius(z, 4)) << (M // 2)
    endpoint = product(z, frobenius(j, 2)) >> 1
    for sigma in FOURS:
        combined ^= shifted(frobenius(u, sigma), sigma)
        combined ^= frobenius(endpoint, sigma) << (M // 2)
    return {key: value & OUTPUT for key, value in kernels.items()}, combined & OUTPUT


def literal():
    """Use the digit inequalities and set bits directly for every x<M/8."""
    cuts = (0,) + tuple(2 * p for p in POWERS)
    answers = dict.fromkeys(cuts, 0)
    triples = 0
    for x in range(M // 8):
        for t in range(1, 2 * x + 2):
            if (2 * t - 2) & ~(2 * x + t - 1):
                continue
            for w in range(1, 2 * t + 1):
                if (2 * t - w) & (2 * w - 2):
                    continue
                sigma = w & -w
                if sigma.bit_length() % 2 == 0:
                    continue
                for r in range(2 * w):
                    if r & ~(2 * w - r - 1):
                        continue
                    triple = 1 << (4 * x * STRIDE + 8 * t + 3 * w - sigma - r)
                    triples += 1
                    for cut in answers:
                        if cut == 0 or cut >= 2 * w - r:
                            answers[cut] ^= triple
    return answers, triples


def roots(a, mask):
    """Solve the three quadratics in T by valuation and geometric squaring."""
    order, unit = 0, 1
    for level, exponent in ((3, 1), (4, 3), (5, 7)):
        inverse_unit = inverse(unit, mask)
        step = (frobenius(inverse_unit, 2) << (exponent - 2 * order)) & mask
        tail = 0
        while step:
            tail ^= step
            step = frobenius(step, 2) & mask
        residue = min(a % (1 << level), -a % (1 << level))
        target = (residue - 1) // 2
        if target == order:
            unit = product(unit, 1 ^ tail) & mask
        else:
            assert target == exponent - order
            unit = inverse(product(unit, 1 ^ tail) & mask, mask)
        order = target
        if level == 3:
            alpha = unit << order
    return alpha & mask, order, inverse(unit, mask)


def check_poles(unshifted, shifted):
    """Compare the two Laurent traces against the original y coefficients."""
    pole = 14 * (M // 8 - 1) + 5
    width = pole + M // 4 + 1
    mask = (1 << width) - 1
    shifts = sum(1 << p for p in POWERS)
    rows = [[0, 0] for _ in range(M // 8)]
    for a in range(1, 16, 2):
        alpha, order, inv_unit = roots(a, mask)
        scale = shifts ^ alpha ^ 1
        step = frobenius(inv_unit, 4) & mask
        unit = 1
        for x, row in enumerate(rows):
            base = pole + (14 - 4 * order) * x
            term = product(unit, inv_unit) << (base + 2 - order)
            if x and (x & -x).bit_length() % 2:
                term ^= unit << (base + 2 * (x & -x))
            row[0] ^= term & mask
            row[1] ^= product(term & mask, scale) & mask
            unit = product(unit, step) & mask

    def to_y(value):
        reversed_bits = int(format(value, f"0{width}b")[::-1], 2)
        return frobenius(reversed_bits, 2)

    row_mask = (1 << STRIDE) - 1
    for x, (plain, total) in enumerate(rows):
        position = 4 * x * STRIDE
        assert to_y(plain) == ((unshifted >> position) & row_mask) << (M // 2)
        assert to_y(total) == (shifted >> position) & row_mask
    print("Laurent trace rows", 2 * len(rows))


def main():
    start = process_time()
    expected, triples = literal()
    actual, total = formulas()
    assert actual == expected
    direct = 0
    for cut, value in expected.items():
        if cut:
            direct ^= value << (M // 2 - cut)
    assert total == direct
    check_poles(expected[0], direct)
    print("Scale, weights, triples", M, M // 8, triples)
    counts = [(cut, poly.bit_count()) for cut, poly in expected.items()]
    print("Cutoff and surviving coefficients", counts)
    print("Combined positive-cutoff coefficients", total.bit_count())
    print("CPU seconds", round(process_time() - start, 4))


if __name__ == "__main__":
    main()
