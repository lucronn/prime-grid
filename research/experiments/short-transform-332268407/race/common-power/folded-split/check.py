"""Check the inverse graph and shortest shared recurrence by binary elimination."""
from math import gcd
import json
from pathlib import Path


def add_vector(basis, row):
    while row:
        pivot = row.bit_length() - 1
        if pivot not in basis:
            basis[pivot] = row
            return
        row ^= basis[pivot]


def has_recurrence(width, slopes, degree):
    # A coefficient is a cyclic bit vector, multiplication by Y^r a cyclic shift.
    # Stack the necessary simultaneous equations at u=0 for all slopes.
    def column(j, shift):
        return sum(1 << (width * i + (j * slope + shift) % width)
                   for i, slope in enumerate(slopes))

    basis = {}
    for j in range(degree):
        for shift in range(width):
            add_vector(basis, column(j, shift))
    before = len(basis)
    add_vector(basis, column(degree, 0))
    return len(basis) == before


def check(s):
    width = 1 << s
    step = 6 * width
    modulus = step * width
    target = 5 * width * width - 1
    slopes = set()
    basis = {}
    rows = positions = 0
    for r in range(1, step, 4):
        if gcd(r, 6) != 1:
            continue
        t = target * pow(r, -1, step) % step
        carry = (r * t - target) // step
        slope = pow(r, -2, width)
        slopes.add(slope)
        intercept = -carry * pow(r, -1, width) % width
        row = 0
        for u in range(width):
            # Invert the original a independently modulo the entire progression.
            a = r + step * u
            b = target * pow(a, -1, modulus) % modulus
            v, low = divmod(b, step)
            assert low == t and v == (slope * u + intercept) % width
            row |= 1 << (width * u + v)
            positions += 1
        add_vector(basis, row)
        rows += 1
    assert slopes == set(range(1, width, 8))
    degree = 0
    valuation = 0
    while valuation < width:
        degree += 1
        valuation += 8 * (degree & -degree)
    assert not has_recurrence(width, sorted(slopes), degree - 1)
    assert has_recurrence(width, sorted(slopes), degree)
    assert len(basis) >= degree
    return dict(s=s, width=width, rows=rows, positions=positions,
                binary_rank=len(basis), least_recurrence=degree)


def target():
    s = 332_192_808 // 2
    low = s - 30
    high = s - 29
    # V(2^low) < 2^s <= V(2^high-1), with the large powers canceled.
    assert 4 * (low + 2) < 1 << (s - low)
    assert 4 * high >= 1 << (s - high)
    return dict(s=s, strict_lower_exponent=low, strict_upper_exponent=high)


if __name__ == "__main__":
    result = dict(controls=[check(s) for s in range(3, 9)], target=target())
    path = Path(__file__).with_name("result.json")
    if path.exists():
        assert json.loads(path.read_text()) == result
    print(json.dumps(result, indent=2))
