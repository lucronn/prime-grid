"""Top-block binomials, formal progression identities and complete polar rows."""

from collections import Counter
from math import isqrt

from primitive import multiply
from quadratic_line_radius_strip_primitive_orbits import tables
from quadratic_line_radius_strip_singular_section import (
    lucas, normalized_phi, parameters, polar, unit_power,
)


def kernel(height, size):
    """Return K_h(j) for 0 <= j < size by the center-free recursion."""
    modulus = 1 << (3*size+1).bit_length()
    inverse = pow(3**height, -1, modulus)
    if height == 2:
        return [int((3*j+1) & ~(inverse-j) == 0) for j in range(size)]
    previous = kernel(height-1, 3*size-1)
    result = []
    for j in range(size):
        parity = 0
        for i in range(3*j+2):
            if (3*j+1-i) & ~(4*(j-i)-inverse) == 0:
                parity ^= previous[i]
        result.append(parity)
    return result


def two_steps():
    # A state (p, b) represents binom(p/9 - n, 3n+b) in the binary field.
    states = [(1, 1)]
    transitions = []
    for p, b in states:
        row = []
        for digit in (0, 1):
            top = p-9*digit
            bottom = b+3*digit
            if bottom % 2 > top % 2:
                row.append(-1)
                continue
            child = ((top-9*(top % 2))//2, bottom//2)
            if child not in states:
                states.append(child)
            row.append(states.index(child))
        transitions.append(row)
    output = sum(1 << i for i, (p, b) in enumerate(states) if not b & ~p)
    # Close the columns of the matrix of all reachable residual sequences.
    basis = {}
    pending = [output]
    while pending:
        column = pending.pop()
        while column and column.bit_length() in basis:
            column ^= basis[column.bit_length()]
        if not column:
            continue
        basis[column.bit_length()] = column
        for digit in (0, 1):
            pending.append(sum(1 << i for i, row in enumerate(transitions)
                               if row[digit] >= 0 and (column >> row[digit]) & 1))

    length = 4096
    values = kernel(2, length)
    P = 1 << 20
    L = P*pow(P, -1, 9)
    first = (L-13)//3
    assert 8*9*length < P and lucas(L-5, first)
    for j, bit in enumerate(values):
        state = 0
        value = j
        while value and state >= 0:
            state = transitions[state][value % 2]
            value //= 2
        read = int(state >= 0 and (output >> state) & 1)
        assert bit == read == lucas(first, (L-37)//9-8*j)
    print("two steps, checks, ones, nonsink states, dimension",
          length, sum(values), len(states), len(basis))


def progression():
    length = 64
    mask = (1 << length)-1
    _, marks = tables(1+(4+8*(length-1))*3**5)
    triangular = sum(1 << (n*(n+1)//2) for n in range(length) if n*(n+1)//2 < length)
    argument = (unit_power(triangular, 8, length-1) << 1) & mask
    for height in (2, 3, 4, 5):
        r = 3**height
        values = kernel(height, length)
        composed = 0
        for bit in reversed(values):
            composed = (multiply(composed, argument) ^ bit) & mask
        factor = unit_power(triangular, 4+pow(r, -1, length), length-1)
        direct = sum(marks[1+(4+8*j)*r] << j for j in range(length))
        assert multiply(composed, factor) & mask == direct
        dropped = multiply(composed, unit_power(triangular, 4, length-1)) & mask
        errors = (direct ^ dropped).bit_count()
        assert errors
        print("height, coefficients, kernel ones, marks, omitted errors",
              height, length, sum(values), direct.bit_count(), errors)


def contract(A, s, h):
    B, r = 3**s, 3**h
    L, M, J = parameters(A, B)
    top = (L-1)//r-4
    width, remainder = divmod(top-3**(s-h)*(M+1), 8)
    assert remainder == 0
    if width < 0:
        return 0
    packed = sum(bit << j for j, bit in enumerate(kernel(h, width+1)))
    inner = normalized_phi(s-h, width)
    result = 0
    for j in range(J+1):
        degree = width-3**(s-h)*j
        if degree < 0:
            break
        lower = unit_power(inner, M+1+8*j, degree)
        result |= ((multiply(packed, lower) >> degree) & 1) << j
    return result


def rows(exponents):
    stride = 27*32
    residue = 32*pow(32, -1, 27)
    stats = Counter()
    for s in exponents:
        B = 3**s
        start = (9 if s == 7 else 1)*B+5
        first = start+(residue-start) % stride
        _, marks = tables(first+5*stride)
        for A in range(first, first+6*stride, stride):
            bits, M, J, _ = polar(A, s)
            assert A % 27 == 1 and M % 32 == 0 and J < 32
            assert bits == contract(A, s, 2) == contract(A, s, 3)
            truth = sum(marks[A-B*t*t] for t in range(1, isqrt((A-5)//B)+1, 2)) % 2
            assert truth == bits & 1
            stats["rows"] += 1
            stats["scalars one"] += truth
            stats["neighbors"] += J
            stats["neighbors one"] += (bits >> 1).bit_count()
    print("row checks", exponents, dict(stats))


def limits():
    exponent = 332_192_700
    r = 3**19
    # Test the last excluded dimension. Cancel 2^t before comparing.
    t = 332_192_581
    assert t < 2*r//3
    assert r**3*(8*t+6) < 8*(1 << (exponent-t))
    assert r.bit_length()+exponent < 332_192_789
    assert 9**3*(8+6) < 8*(1 << 11)
    print("r, log2 prefix, minimum linear dimension, dense PiB",
          r, exponent, t+1, (t+1)**2/2**53)


if __name__ == "__main__":
    limits()
    two_steps()
    progression()
    rows((3, 5))
    rows((7,))
