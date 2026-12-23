"""Small exact binary-series controls for the polar ternary transfer."""

from collections import Counter
from itertools import product
from math import comb, isqrt

from primitive import multiply
from quadratic_line_radius_strip_primitive_hecke import euler_product
from quadratic_line_radius_strip_primitive_orbits import tables


def unit_power(series, exponent, degree):
    assert series & 1
    mask = (1 << (degree + 1)) - 1
    exponent %= 1 << degree.bit_length()
    value = 1
    while exponent:
        if exponent & 1:
            value = multiply(value, series) & mask
        exponent >>= 1
        series = multiply(series, series) & mask
    return value


def sparse_indices(degree):
    index = 0
    while index <= degree:
        yield index
        index = 4*index + 1


def normalized_phi(steps, degree):
    """Y_i(x), normalized by the leading monomial and packed in x = X^8."""
    mask = (1 << (degree + 1)) - 1
    value = 1
    for i in range(steps):
        shift = 3**i
        if shift > degree:
            return unit_power(value, 3**(steps-i), degree)
        arg = (unit_power(value, 8, degree) << shift) & mask
        inner = 1
        for k in sparse_indices(degree//shift):
            if k:
                inner = 1 ^ (multiply(arg, unit_power(inner, 4, degree)) & mask)
        value = multiply(unit_power(value, 3, degree), inner) & mask
    return value


def terminal(M, J):
    assert M % 8 == 0
    degree = J//8
    steps = 0
    while 3**steps <= degree:
        steps += 1
    exponent = (M//8)*pow(3**steps, -1, 1 << degree.bit_length())
    compressed = unit_power(normalized_phi(steps, degree), exponent, degree)
    return sum(((compressed >> j) & 1) << (8*j) for j in range(degree+1))


def lucas(a, b):
    j, remainder = divmod(a - 3*b, 8)
    return j >= 0 and not remainder and not j & (b + 3*j)


def one_step():
    limit = 511
    mask = (1 << (limit+1)) - 1
    phi = sum(1 << (3+8*j) for j in sparse_indices((limit-3)//8))
    theta = sum(1 << (i*i) for i in range(1, isqrt(limit)+1, 2))
    value = 1
    composition = 0
    for i in range(1, limit+1):
        value = multiply(value, theta) & mask
        if (phi >> i) & 1:
            composition ^= value
    assert composition == sum(1 << (3*i*i) for i in range(1, isqrt(limit//3)+1, 2))
    power = 1
    ones = 0
    for b in range(1, limit//3+1):
        power = multiply(power, phi) & mask
        for a in range(1, limit+1):
            index = a - 3*b
            direct = index >= 0 and comb(4*(a-b), index) % 2
            assert direct == lucas(a, b) == ((power >> a) & 1)
            ones += direct
    print("ternary coefficients", b*limit, "positive", ones)


def parameters(A, B):
    P = 1 << A.bit_length()
    L = P*((A*pow(P, -1, B)) % B)
    M, rem = divmod(L-A, B)
    assert M > 0 and not rem and not M % 8
    return L, M, (A-B-5)//(8*B)


def packets():
    count = 0
    for length in (1, 4, 7, 10):
        bound = 3 + 40*(16**length - 1)//15
        start = 9 + 13 + 24*bound
        A = start + (136-start) % 144
        L, M, _ = parameters(A, 9)
        first = (L-13)//3
        assert lucas(L-5, first)
        targets = set()
        for digits in product((1, 10), repeat=length):
            j = 3 + 4*sum(d << (4*i) for i, d in enumerate(digits))
            second, rem = divmod(first - 8*j, 3)
            assert not rem and second >= M+1 and lucas(first, second)
            targets.add(second)
        assert len(targets) == 1 << length
        count += len(targets)
    r = 83_048_200
    assert r % 3 == 1 and 4*r + 7 < 332_192_810
    print("packet poles", count, "target lower bound exponent", r)


def polar(A, steps):
    B = 3**steps
    L, M, J = parameters(A, B)
    support = {L-5}
    peak = 1
    for i in range(1, steps+1):
        lower = (M+1)*3**(steps-i)
        out = set()
        for a in support:
            for j in range(2*a % 3, (a-3*lower)//8+1, 3):
                b = (a-8*j)//3
                if not j & (b+3*j):
                    out.symmetric_difference_update((b,))
        support = out
        peak = max(peak, len(support))
        if i == 1:
            assert support == {(L-13)//3}
    assert all(0 <= b-M-1 <= 8*J and (b-M-1) % 8 == 0 for b in support)
    return sum(1 << ((b-M-1)//8) for b in support), M, J, peak


def direct_weights(M, J, G):
    euler = euler_product(J, (1,))
    result = 0
    for j in range(J+1):
        unit = unit_power(euler, -3*(M+1+8*j), j)
        result |= ((multiply(unit, G) >> j) & 1) << j
    return result


def conversion():
    mismatches = Counter()
    J = 256
    triangular = euler_product(J, (1, 2))
    for M in (8, 24, 40, 120, 256, 520, 1000):
        expected = direct_weights(M, J, triangular)
        assert terminal(M, J) == expected
        compressed = sum(((expected >> (8*j)) & 1) << j for j in range(J//8+1))
        for steps, correct in ((3, True), (4, False)):
            exponent = (M//8)*(pow(3**steps, -1, 64) if correct else 1)
            trial = unit_power(normalized_phi(steps, J//8), exponent, J//8)
            mismatches[steps] += (trial ^ compressed).bit_count()
    assert all(mismatches.values())
    degree = (1 << 33)-1
    products = sum(1 + len(list(sparse_indices(degree//3**i))) for i in range(21))
    print("inverse controls", 7*(J+1), "early/uncorrected errors", dict(mismatches),
          "production products <=", products + 32)


def triangular(u):
    return (u*u-1)//8


def bisect(classes, modulus, J):
    """Split signed residue ratios, choosing the higher-valuation AS solution."""
    children = {}
    mask = (1 << (J+1)) - 1
    for r, parent in classes.items():
        other = modulus//2 - r
        degree = J - triangular(other)
        higher = 0
        if degree >= 0:
            partner = modulus//4 - r
            c = parent >> triangular(r)
            d = classes[partner] >> triangular(partner)
            ratio = multiply(d, unit_power(c, -1, degree))
            shift = triangular(other) - triangular(r)
            term = (unit_power(ratio, 2, degree) << shift) & mask
            solution = 0
            while term:
                solution ^= term
                term = multiply(term, term) & mask
            higher = multiply(parent, solution) & mask
        children[r] = parent ^ higher
        children[other] = higher
    return children


def balanced():
    J = 256
    mask = (1 << (J+1)) - 1
    triangular_series = euler_product(J, (1, 2))
    theta = sum(1 << (u*u) for u in range(1, isqrt(J)+1, 2))
    basis = [triangular_series]
    for _ in range(J):
        basis.append(multiply(basis[-1], theta) & mask)
    classes = {1: 1}
    checks = nonempty = 0
    for k in range(3, 9):
        modulus = 1 << k
        classes = bisect(classes, modulus, J)
        if k == 3:
            assert classes[3] == sum(1 << (1 << i) for i in range(J.bit_length()))
        for r, series in classes.items():
            direct = sum(1 << triangular(u) for u in range(1, isqrt(8*J+1)+1, 2)
                         if u % modulus in (r, modulus-r))
            evaluated = 0
            for j, term in enumerate(basis):
                if (series >> j) & 1:
                    evaluated ^= term
            assert evaluated == direct
            checks += 1
            nonempty += bool(direct)
    n = 1 << 18
    minimum = (n-1)*(triangular(2*n-1) + 1) - n*(n-1)*(n+1)//6
    print("signed children", checks, "nonempty", nonempty, "bits", checks*(J+1),
          "target dense higher-child bits >=", minimum)


def rows(exponents, marker):
    counts = Counter()
    for s in exponents:
        B = 3**s
        # Include a second odd-square term at s = 7, 9.
        for gap in (0, 8*B) if s >= 7 else (0,):
            start = B + gap + 13
            stop = start + (2400 if s < 7 else 1600)
            for A in range(start + (136-start) % 144, stop, 144):
                if A % 5 not in (1, 4) or A % 7 not in (1, 2, 4):
                    continue
                poles, M, J, peak = polar(A, s)
                base = terminal(M, J)
                counts["max poles"] = max(peak, counts["max poles"])
                counts["centers"] += 1
                counts["s"+str(s)] += 1
                positions = [(u, (u*u-1)//8, marker[A-B*u*u])
                             for u in range(1, isqrt((A-5)//B)+1, 2)]
                assert all((A-B*u*u) % 24 == 13 and (A-B*u*u) % 5 and (A-B*u*u) % 7
                           for u, _, _ in positions)
                counts["positions"] += len(positions)
                counts["markers"] += sum(m for _, _, m in positions)
                selectors = [("all", lambda u, t: True), ("d3", lambda u, t: u % 3 == 0),
                             ("d5", lambda u, t: u % 5 == 0)]
                selectors.extend(("bit", lambda u, t, j=j: (t >> j) & 1)
                                 for j in range(J.bit_length()))
                for name, choose in selectors:
                    G = sum(1 << t for u, t, m in positions if choose(u, t))
                    truth = sum(m for u, t, m in positions if choose(u, t)) % 2
                    weights = direct_weights(M, J, G)
                    if name == "all":
                        assert weights == base
                    if name == "d3":
                        factor = normalized_phi(2, J) << 1
                        assert weights == multiply(base, factor) & ((1 << (J+1))-1)
                    assert (weights & poles).bit_count() % 2 == truth
                    counts["answers"] += 1
                    counts["ones"] += truth
                    counts[name] += 1
    assert all(counts["s"+str(s)] for s in exponents)
    assert 0 < counts["ones"] < counts["answers"]
    print("rows", dict(counts))


if __name__ == "__main__":
    one_step()
    packets()
    conversion()
    balanced()
    _, marks = tables(9*3**9 + 1613)
    rows((1, 3, 5), marks)
    rows((7, 9), marks)
