"""Lift the individual unit parts of the eigenvalues of the raw carry matrix."""
from pathlib import Path
import json
import sys

from unit import Transfer, mul


def bits(x):
    while x:
        bit = x & -x
        yield bit.bit_length() - 1
        x ^= bit


def columns(size, precision):
    # Each coefficient of v in a column is a binary vector, low row first.
    transfer = Transfer(size)
    q = [1] + [0] * (precision - 1)
    transfer.product(q)
    return [[sum(((poly >> (2*j + 1 - i)) & 1) << i
                 for i in range(min(2*j + 2, size)))
             for poly in q] for j in range(size)]


def eliminate(matrix, count):
    """Triangularize the first count columns modulo v, tracking combinations."""
    basis = []
    for j in range(count):
        value, label = matrix[j][0], 1 << j
        for i, (vector, combination) in enumerate(basis):
            if value >> i & 1:
                value ^= vector
                label ^= combination
        assert value & ((1 << (j + 1)) - 1) == 1 << j
        basis.append((value, label))
    return basis


def solve(basis, k, rhs):
    # First k columns of B(0), then columns of the identity.
    solution = 0
    for i in range(k):
        if rhs >> i & 1:
            vector, combination = basis[i]
            rhs ^= vector
            solution ^= combination
    assert rhs >> k << k == rhs
    return solution ^ rhs


def residual(matrix, k, vector, sigma, degree):
    # Scale eigenvector coordinate j by v^max(k-j,0), then divide
    # both sides of the eigenvalue equation by v^k.
    value = 0
    for t in range(degree + 1):
        for j in bits(vector[t]):
            left = degree - t - max(0, j - k)
            if left >= 0:
                value ^= matrix[j][left]
            right = degree - t - max(0, k - j)
            if right >= 0 and sigma >> right & 1:
                value ^= 1 << j
    return value


def lift(matrix, basis, k, precision):
    """Slope k, normalized by the central coordinate z_k = 1."""
    vector = [1 << k] + [0] * (precision - 1)
    sigma = 0
    for degree in range(precision):
        rhs = residual(matrix, k, vector, sigma, degree)
        correction = solve(basis, k, rhs)
        if correction >> k & 1:
            sigma |= 1 << degree
            if degree:
                # The new scalar bit also multiplies the constant eigenvector
                # tail. These rows have identity columns in the linearization.
                correction ^= (vector[0] >> (k + 1)) << (k + 1)
        correction &= ~(1 << k)
        vector[degree] ^= correction
        assert sigma & 1
        assert residual(matrix, k, vector, sigma, degree) == 0
    return sigma


def modes(count, precision):
    size = count + precision - 1
    matrix = columns(size, precision)
    basis = eliminate(matrix, count)
    return [lift(matrix, basis, k, precision) for k in range(count)]


def check_traces(values, precision):
    assert len(values) >= precision
    mask = (1 << precision) - 1
    transfer = Transfer(precision)
    assert values[0] == transfer.unit()
    traces = {}
    for r in (1, 3, 5, 9):
        trace = 0
        for k, sigma in enumerate(values):
            if k*r >= precision:
                break
            power = 1
            for _ in range(r):
                power = mul(power, sigma, mask)
            trace ^= (power << (k*r)) & mask
        assert trace == transfer.trace(r)
        traces[str(r)] = hex(trace)
    return traces


def report(count=64, precision=32):
    values = modes(count, precision)
    checks = {}
    d = 1
    while 2*d < count and d < precision:
        for i in range(count - 2*d):
            diff = values[i] ^ values[i + 2*d]
            assert diff & -diff == 1 << d
        checks[str(2*d)] = count - 2*d
        d *= 2
    return dict(precision=precision, modes=[hex(x) for x in values],
                checked_by_shift=checks, traces=check_traces(values, precision))


if __name__ == "__main__":
    result = report()
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
    assert result == json.loads(path.read_bytes())
    print(len(result["modes"]), result["precision"], result["checked_by_shift"])
