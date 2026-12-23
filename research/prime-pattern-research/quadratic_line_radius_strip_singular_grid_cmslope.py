"""Binary Mahler eigenvectors and the odd-order pairs of the closed transfer."""
from collections import Counter
from functools import cache

from quadratic_line_radius_strip_singular_grid_cmcycle import (
    closed_walks, determinant, graph, mobius, target,
)
from quadratic_line_radius_strip_singular_grid_cmdyadic import multiply, positions
from quadratic_line_radius_strip_singular_grid_cmfivebranch import START, step


def translate(word):
    """Substitute 1+X for X in a binary polynomial."""
    result = 0
    for j in positions(word):
        bits = j
        while bits:
            result ^= 1 << bits
            bits = (bits-1) & j
        result ^= 1
    return result


def scalar(pair, factor):
    """Scale packed columns a + omega*b by factor in 0,1,omega,1+omega."""
    a, b = pair
    return ((0, 0), pair, (b, a ^ b), (a ^ b, a))[factor]


def add(x, y):
    return x[0] ^ y[0], x[1] ^ y[1]


def digit(pair, index):
    return ((pair[0] >> index) & 1) + 2*((pair[1] >> index) & 1)


def mask_pair(pair, mask):
    return pair[0] & mask, pair[1] & mask


def mult(x, y, mask):
    a, b = x
    c, d = y
    ac = multiply(a, c, mask)
    return ac ^ multiply(b, d, mask), ac ^ multiply(a ^ b, c ^ d, mask)


def power(pair, n, bits):
    result = (1, 0)
    mask = (1 << bits)-1
    while n:
        if n & 1:
            result = mult(result, pair, mask)
        pair = mult(pair, pair, mask)
        n >>= 1
    return result


def submask_columns(values, size):
    """For every j pack the evaluations of binomial(value,j) into a bitset."""
    return [sum(1 << i for i, value in enumerate(values) if value & j == j)
            for j in range(size)]


@cache
def scaled_table(size, precision):
    """Map each input monomial to the interleaved even and odd output jets."""
    degree = 2*size+precision+1
    h = degree.bit_length()
    edges = mobius(h)[:size]
    table = [[0]*size for _ in range(precision+1)]
    for sign in range(2):
        dests = submask_columns([row[sign][0] for row in edges], 2*size+2)
        powers = submask_columns([row[sign][1] for row in edges], degree)
        for i in range(size):
            delta = translate(1 << i)
            for j, destinations in enumerate(dests):
                active = delta & destinations
                offset = 2*(i-j//2)
                if active and offset+precision >= 0:
                    for d in range(max(0, -offset), precision+1):
                        if (active & powers[offset+d]).bit_count() % 2:
                            table[d][i] ^= 1 << j
    for i in range(size):
        shifted = translate(1 << i)
        even = sum(1 << (2*j) for j in positions(shifted ^ (1 << i)))
        odd = sum(1 << (2*j+1) for j in positions(shifted))
        assert table[0][i] == even | odd
    return table


def apply(columns, vector):
    def binary(bits):
        result = 0
        for j in positions(bits):
            result ^= columns[j]
        return result
    return binary(vector[0]), binary(vector[1])


@cache
def interpolate(data, index):
    """Polynomial below degree 2i given the lower i jets at both points."""
    mask = (1 << index)-1
    zero = one = 0
    for j in positions(data & ((1 << (2*index))-1)):
        zero ^= 1 << (j//2)
        if j%2:
            one ^= 1 << (j//2)
    # Divide by (1+X)^i modulo X^i using a power of two at least i.
    inverse = translate(1 << ((1 << index.bit_length())-index))
    remaining = multiply(one ^ translate(zero), inverse, mask)
    return zero ^ (translate(remaining) << index)


def eigenpair(index, bits, table):
    """Solve the scaled left eigenvector equations, normalizing p[2i]=1."""
    central = 2*index
    low = (1 << central)-1
    high = -1 << (central+1)
    inputs = [((translate(1 << index) << index), 0)]
    outputs = [apply(table[0], inputs[0])]
    gamma = (0, 1)
    inverse = (1, 1)

    def solve(d, previous):
        rhs = (0, 0)
        for j in range(d):
            for delay in range(1, d-j+1, 2):
                source = d-j-delay
                if central+1 >= delay:
                    # The pair ends at an even column. At zero only it remains.
                    end = central+1-delay
                    which = (3 << end) >> 1
                    left = inputs[source]
                    rhs = add(rhs, scalar(mask_pair(left, which), digit(gamma, j)))
                right = mask_pair(outputs[source], 3 << (central+delay))
                rhs = add(rhs, scalar(right, digit(inverse, j)))
        top = mask_pair(rhs, high)
        known = add(previous, apply(table[0], top))
        required = add(rhs, known)
        bottom = tuple(interpolate(part, index) for part in required)
        p = add(top, bottom)
        output = add(known, apply(table[0], bottom))
        error = add(output, rhs)
        assert mask_pair(error, low) == (0, 0)
        return p, output, digit(error, central)

    for d in range(1, bits+1):
        previous = (0, 0)
        for a in range(1, d+1):
            previous = add(previous, apply(table[a], inputs[d-a]))
        if d > 1:
            mask = (1 << d)-1
            inverse = mult(gamma, mult(inverse, inverse, mask), mask)
        p, output, discrepancy = solve(d, previous)
        if discrepancy:
            assert d > 1
            # Derivative of u+1+1/u at omega is omega squared.
            change = scalar((0, 1 << (d-1)), discrepancy)
            gamma = add(gamma, change)
            inverse = mult(gamma, mult(inverse, inverse, mask), mask)
            p, output, check = solve(d, previous)
            assert check == 0
        assert max(x.bit_length() for x in p) <= central+d+1
        inputs.append(p)
        outputs.append(output)
    return gamma


def normalized_residual(coefficients, index, gamma, bits):
    """Compute z^(2i(i+1)) times the determinant at z^(-2i-1)/gamma."""
    mask = (1 << bits)-1
    inverse = power(gamma, 3*(1 << (bits-1).bit_length())-1, bits)
    assert mult(inverse, gamma, mask) == (1, 0)
    result = (0, 0)
    for j in reversed(range(len(coefficients))):
        numerator = coefficients[j] << (2*index*(index+1))
        shift = (2*index+1)*j
        assert numerator & ((1 << shift)-1) == 0
        result = add(mult(result, inverse, mask), ((numerator >> shift) & mask, 0))
    return result


def check_determinant(roots, bits):
    coeffs = [translate(c) for c in determinant(graph(6))]
    safe = []
    for i in range(7):
        # Beyond j=16 the convex valuation bound is already increasing here.
        uncertainty = min(max(128, (j*j+1)//2)+2*i*(i+1)-(2*i+1)*j
                          for j in range(17))
        precision = min(bits, uncertainty)
        assert normalized_residual(coeffs, i, roots[i], precision) == (0, 0)
        safe.append(precision)
    assert safe[-1] == 4
    residual = normalized_residual(coeffs, 6, roots[6], 5)
    assert digit(residual, 4) != 0
    print("Cone precisions", safe, "overclaimed digit residual", digit(residual, 4))


def trace_word(roots, n, period, bits):
    """Recover the full group-basis power trace at the given finite depth."""
    assert period-n <= bits
    word = 0
    index = 0
    while (order := (2*index+1)*n) < period:
        word ^= power(roots[index], n, period-order)[1] << order
        index += 1
    return translate(word)


def compare_walks(roots, bits):
    stats = Counter()
    nodes = [START]
    tree = {}
    for k in range(13):
        tree[2*k+1] = Counter(node[2] for node in nodes)
        if k < 12:
            nodes = [step(node, sign) for node in nodes for sign in (1, -1)]
    for h in range(6):
        period = 2 << h
        modulus = 4*period
        walks = closed_walks(graph(h), 40)
        for n in range(max(1, period-bits), len(walks)):
            word = trace_word(roots, n, period, bits)
            assert word == walks[n]
            stats["traces"] += 1
            if n not in tree:
                continue
            parity = Counter()
            for x, count in tree[n].items():
                parity[x % (modulus//2)] ^= count & 1
            adjusted = {target(pow(5, j, modulus), n, modulus) for j in positions(word)}
            raw = {pow(5, j, modulus) for j in positions(word)}
            for w in range(1, modulus//2, 4):
                square = w*w % modulus
                answer = square in adjusted
                assert answer == parity[w]
                stats["addresses"] += 1
                stats["odd"] += answer
                stats["unadjusted errors"] += (square in raw) != answer
    assert stats["unadjusted errors"]
    print("Closed walks", dict(stats))


def check_variation(roots, bits, n):
    mask = (1 << bits)-1
    for i, gamma in enumerate(roots):
        assert digit(gamma, 0) == 2
        if i:
            assert mask_pair(add(roots[i-1], gamma), 3) == (0, 0)
    assert mult(roots[0], roots[2], mask) != power(roots[1], 2, bits)
    normalized = [power(g, n, bits)[1] for g in roots]
    order = 3*(1 << (bits-1).bit_length())
    assert all(power(g, n % order, bits)[1] == v for g, v in zip(roots, normalized))
    counts = {}
    for gap in (2, 4, 8, 16, 32):
        prefix = (1 << (gap+1))-1
        for i in range(len(roots)-gap):
            assert mask_pair(add(roots[i], roots[i+gap]), prefix) == (0, 1 << gap)
            assert (normalized[i] ^ normalized[i+gap]) & prefix == 1 << gap
        counts[gap] = len(roots)-gap
    print("Normalized roots", ["".join(str(digit(g, j)) for j in range(4))
                               for g in roots[:4]])
    print("Sharp shifts", counts, "power", n, "reduced", n % order)
    print("First normalized trace, low bit first",
          "".join(str((normalized[0] >> j) & 1) for j in range(bits)))


def check_perturbations(roots, bits):
    stats = Counter()
    for h, n, block in ((3, 1, 4), (4, 1, 8), (4, 7, 2), (5, 31, 1)):
        period = 2 << h
        baseline = trace_word(roots, n, period, bits)
        for i in range(block):
            degree = period-1-(2*i+1)*n
            assert block < degree < bits
            altered = list(roots)
            for j in range(i, len(roots), block):
                altered[j] = add(altered[j], (0, 1 << degree))
            for gap in (2, 4, 8, 16, 32):
                prefix = (1 << (gap+1))-1
                for j in range(len(roots)-gap):
                    assert mask_pair(add(altered[j], altered[j+gap]), prefix) == (0, 1 << gap)
            change = baseline ^ trace_word(altered, n, period, bits)
            assert change == (1 << period)-1
            stats["perturbations"] += 1
            stats["changed slots"] += change.bit_count()
    print("Restricted model", dict(stats))


if __name__ == "__main__":
    precision = 34
    table = scaled_table(114, precision)
    pairs = [eigenpair(i, precision, table) for i in range(40)]
    height = 166096422
    length = 2*height+1
    assert length % 6 == 1 and 2*length+1 < 1 << 30
    check_variation(pairs, precision, length)
    check_determinant(pairs, precision)
    compare_walks(pairs, precision)
    check_perturbations(pairs, precision)
