"""Certify exact density bounds for the first two C1 section substitutions."""
from typing import NamedTuple

from flint import arb, ctx, nmod_poly

from grid_joint_tree import DEPTH, FIRST, direct_leaves
from grid_read_repair import correction
from grid_run_inverse import theta
from grid_run_theta import odd_pairs


class Series(NamedTuple):
    """Low-bit first linear representation, with packed binary columns."""
    maps: tuple
    start: int
    output: int


def apply(columns, word):
    value = 0
    while word:
        i = word.bit_length()-1
        value ^= columns[i]
        word ^= 1 << i
    return value


def transpose(columns):
    return [sum(((v >> j) & 1) << i for i, v in enumerate(columns))
            for j in range(len(columns))]


def eliminate(pivots, word):
    combination = 0
    while word and word.bit_length() in pivots:
        column, label = pivots[word.bit_length()]
        word ^= column
        combination ^= label
    return word, combination


def insert(pivots, word):
    residue, _ = eliminate(pivots, word)
    if residue:
        pivots[residue.bit_length()] = residue, 0


def rank(columns):
    pivots = {}
    for column in columns:
        insert(pivots, column)
    return len(pivots)


def orbit(children, start):
    """Enumerate a linear basis closed under both children."""
    nodes = []
    pivots = {}

    def coordinates(word):
        residue, combination = eliminate(pivots, word)
        if not residue:
            return combination
        label = 1 << len(nodes)
        pivots[residue.bit_length()] = residue, combination ^ label
        nodes.append(word)
        return label

    coordinates(start)
    edges = [tuple(coordinates(child) for child in children(v)) for v in nodes]
    return nodes, tuple(zip(*edges))


def restrict(maps, start, output):
    """Restrict to reachable states, then to distinguishable functionals."""
    basis, reachable = orbit(lambda v: [apply(m, v) for m in maps], start)
    final = sum(((v & output).bit_count() % 2) << j for j, v in enumerate(basis))
    dual = [transpose(m) for m in reachable]
    tests, edges = orbit(lambda v: [apply(m, v) for m in dual], final)
    initial = sum((v & 1) << j for j, v in enumerate(tests))
    return Series(tuple(map(transpose, edges)), initial, 1)


def add(left, right):
    shift = len(left.maps[0])
    maps = [list(a)+[v << shift for v in b] for a, b in zip(left.maps, right.maps)]
    return restrict(maps, left.start ^ (right.start << shift),
                    left.output ^ (right.output << shift))


def tensor(left, right, width):
    value = 0
    while right:
        j = right.bit_length()-1
        value ^= left << (j*width)
        right ^= 1 << j
    return value


def multiply(left, right):
    """Cauchy product, with one carry for the sum of the input indices."""
    m, n = len(left.maps[0]), len(right.maps[0])
    maps = ([], [])
    for carry in (0, 1):
        for j in range(n):
            for i in range(m):
                row = [0, 0]
                for a in (0, 1):
                    for b in (0, 1):
                        high, bit = divmod(a+b+carry, 2)
                        term = tensor(left.maps[a][i], right.maps[b][j], m)
                        row[bit] ^= term << (high*m*n)
                maps[0].append(row[0])
                maps[1].append(row[1])
    return restrict(maps, tensor(left.start, right.start, m),
                    tensor(left.output, right.output, m))


def second_ratio():
    """Build the exact diagonal for rho_2 from the certified quartic."""
    # F(XY,1+Y)/Y for F(x,r) = P(x,xr)/x^2.
    terms = ((3, 0), (4, 0), (0, 1), (0, 2), (2, 2), (3, 3),
             (4, 4), (5, 4), (9, 4), (10, 4))
    denominator = set()
    for i, power in terms:
        for j in range(power+1):
            if j & ~power == 0:
                denominator.symmetric_difference_update([(i, i+j-1)])
    assert (0, 0) in denominator and min(j for _, j in denominator) == 0

    # The diagonal numerator is XY times (D + Y F_r(XY,1+Y)).
    numerator = set(denominator)
    for i, j in denominator:
        if (j+1-i) % 2:
            numerator.symmetric_difference_update([(i, j+1)])
    word = sum(1 << (16*(i+1)+j+1) for i, j in numerator)

    def children(state):
        out = [0, 0]
        while state:
            k = state.bit_length()-1
            state ^= 1 << k
            a, b = divmod(k, 16)
            for i, j in denominator:
                row, col = a+i, b+j
                if row % 2 == col % 2:
                    assert col//2 < 16
                    out[row % 2] ^= 1 << (16*(row//2)+col//2)
        return out

    basis, maps = orbit(children, word)
    final = sum((v & 1) << j for j, v in enumerate(basis))
    return restrict(maps, 1, final)


def mask_series():
    """A_j(k) tests 3k+j in H. State 9 is A_1(x^2)."""
    def child(state, bit):
        if state == 9:
            return 1 << 1 if bit == 0 else 0
        if state < 3:
            return 1 << (3+2*state+bit)
        j, low = divmod(state-3, 2)
        carry, digit = divmod(j+3*(low+2*bit), 4)
        return 0 if digit == 3 else 1 << carry

    maps = tuple([child(state, b) for state in range(10)] for b in (0, 1))
    # Of the single-bit sections only A_0(2k+1) vanishes at k=0.
    output = (1 << 10)-1-(1 << 4)
    return Series(maps, 1 << 9, output), Series(maps, 1 << 2, output)


def joint_masks(ratio):
    pair, odd = mask_series()
    # Basis 1, x, rho_1, x*rho_1 with rho_1 = 1+x+x^2*rho_1^2.
    first_ratio = Series(([1, 0, 9, 2], [0, 1, 1, 9]), 4, 5)
    translated = multiply(first_ratio, odd)
    sections = [Series(translated.maps, apply(m, translated.start), translated.output)
                for m in translated.maps]
    high, low = [add(pair, section) for section in sections]
    return add(pair, multiply(ratio, pair)), add(low, multiply(ratio, high))


def density(series, dimensions):
    """Certify a nonzero quotient reached after every possible binary word."""
    pivots = {}
    while True:
        old = len(pivots)
        for matrix in series.maps:
            extended = pivots.copy()
            for i, column in enumerate(matrix):
                residue, relation = eliminate(extended, column)
                relation ^= 1 << i
                if residue:
                    extended[residue.bit_length()] = residue, relation
                else:
                    insert(pivots, relation)
        for word, _ in list(pivots.values()):
            for matrix in series.maps:
                insert(pivots, apply(matrix, word))
        if len(pivots) == old:
            break

    # These independent rank checks suffice regardless of how the subspace arose.
    space = [word for word, _ in pivots.values()]
    size = len(series.maps[0])
    assert (size, size-len(space)) == dimensions
    assert rank(space+[series.start]) == len(space)+1
    for matrix in series.maps:
        assert rank(space+[apply(matrix, v) for v in space]) == len(space)
        assert rank(space+list(matrix)) == size
    dual = [transpose(m) for m in series.maps]
    tests = [series.output]
    for _ in range(7):
        tests = [apply(m, v) for m in dual for v in tests]
    assert rank(tests) == size
    print("State, quotient and seven-digit output dimensions", *dimensions, rank(tests))


def ratio_density(ratio):
    states = [ratio.start]
    indices = {ratio.start: 0}
    edges = []
    for state in states:
        row = []
        for matrix in ratio.maps:
            child = apply(matrix, state)
            if child not in indices:
                indices[child] = len(states)
                states.append(child)
            row.append(indices[child])
        edges.append(row)
    counts = [(v & ratio.output).bit_count() % 2 for v in states]
    for _ in range(16):
        counts = [counts[a]+counts[b] for a, b in edges]
    assert (len(states), min(counts), max(counts)) == (923, 28193, 33547)
    print("Ratio states and sixteen-digit weight range", len(states), min(counts), max(counts))


def coefficients(series, size):
    states = [series.start]
    while len(states) < size:
        states = [apply(m, v) for m in series.maps for v in states]
    return [(v & series.output).bit_count() % 2 for v in states[:size]]


def polynomial(bits):
    return nmod_poly(bits, 2)


def check_quartic(coeffs, ratio):
    size = len(coeffs)//4
    direct = polynomial(coeffs[2::4]).mul_low(
        polynomial(coeffs[::4]).inverse_series_trunc(size), size)
    x = polynomial([0, 1])
    y = direct
    residual = (x**5+x**6+x*y+(1+x**2)*y**2+x**2*y**3
                +(x**2+x**3+x**7+x**8)*y**4)
    assert not residual.truncate(size)
    assert direct == polynomial(coefficients(ratio, size))
    assert direct[0] == 0 and direct[1] == 1

    # Norm bound in W. This turns the finite residual check into an identity.
    theta_degree = 2**(2*3-4)+2**(2*4-4)
    section_degree = 12*theta_degree+8
    cleared_degree = 3*section_degree+14*24
    norm_degree = 4*(32*24+4*(cleared_degree+2*24))
    assert norm_degree == 21120 and 24*4*size > norm_degree
    print("Quartic coefficients checked and norm degree bound", size, norm_degree)


def check_masks(coeffs, masks):
    size = len(coeffs)//4
    first = polynomial(coeffs[1::2]).mul_low(
        polynomial(coeffs[::2]).inverse_series_trunc(2*size), 2*size)
    second = polynomial(coeffs[2::4]).mul_low(
        polynomial(coeffs[::4]).inverse_series_trunc(size), size)
    for h, n in [(6, 1), (7, 3), (8, 2)]:
        leaves = direct_leaves(h, n)
        top = 4**h*n+(4**h-1)//3
        last, rem = divmod(top-7, 6)
        assert not rem and last < size
        original = sum(coeffs[j] for j in leaves) % 2
        width = 2*last+2
        even = polynomial([int(2*i in leaves) for i in reversed(range(width))])
        odd = polynomial([int(2*i+1 in leaves) for i in reversed(range(width))])
        assert max(leaves) < 2*width
        for full, mask in enumerate(masks):
            current = even+first.mul_low(odd, width) if full else even
            high = polynomial([int(current[i]) for i in range(0, width, 2)])
            low = polynomial([int(current[i]) for i in range(1, width, 2)])
            collapsed = low+second.mul_low(high, last+1)
            prefix = 1 << (2*h-3)
            assert prefix <= last+1
            assert collapsed.truncate(prefix) == polynomial(coefficients(mask, prefix))
            bit = sum(coeffs[4*(last-i)] for i, v in enumerate(collapsed) if v) % 2
            if not full:
                bit ^= sum(coeffs[j] for j in leaves if j % 2) % 2
            assert bit == original
            print("Tree h, n, both steps, input count, multiple-of-four count, bit",
                  h, n, full, len(leaves), sum(map(int, collapsed)), bit)


def check_projection(coeffs):
    size = 512
    x = polynomial([0, 1])
    c = polynomial([coeffs[i//3] if i % 3 == 0 else 0 for i in range(size)])
    w = theta(size)
    jacobian = 1+w.pow_trunc(3, size)
    raw = polynomial([odd_pairs(17+24*i) for i in range(size)])
    for h in range(5):
        modulus = 2*4**h
        offset = (modulus-2)//3
        weight = (1+x+x*x).pow_trunc((modulus+1)//3, size).mul_low(c, size)
        def normalized(series):
            part = polynomial([int(series[i]) if i % modulus == offset else 0
                               for i in range(size)])
            return part.mul_low(series.inverse_series_trunc(size), size)
        left = normalized(weight).compose_mod(w, x**size)
        assert left.mul_low(jacobian.pow_trunc(modulus-1, size), size) == normalized(raw)
    print("Projected normalized identities", 5*size)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    ratio = second_ratio()
    ratio_density(ratio)
    masks = joint_masks(ratio)
    density(masks[0], (104, 24))
    density(masks[1], (100, 18))
    size = 1 << 17
    values = list(map(int, correction(1, size-1).coeffs()))
    values.extend([0]*(size-len(values)))
    check_quartic(values, ratio)
    check_masks(values, masks)
    check_projection(values)
    assert (DEPTH, FIRST) == (166_096_401, 6_989_131)
    assert (DEPTH+FIRST) % 3 == 1 and FIRST > 6*2**20
    assert 2*DEPTH-3-7 == 332_192_792
    log_m = (2*DEPTH+1)*arb(2).log()
    assert 24*2**27 > 9*(arb(24).log()+log_m)
    print("Lower log2 bounds for final inputs and truncated orbit",
          2*DEPTH-10, 2*DEPTH+1-27)


if __name__ == "__main__":
    main()
