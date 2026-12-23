"""Reproduce small finite section ranks with Python integers and no dependencies."""

import json
from pathlib import Path
import sys


LAYERS = 6
PRECISION = 4 * (1 << LAYERS) ** 2
LANE = 16


def mask(terms):
    # Separate coefficients by 16 bits. Ordinary multiplication has at most
    # PRECISION summands in each lane before reducing it modulo two.
    return ((1 << (LANE * terms)) - 1) // ((1 << LANE) - 1)


def next_layer(previous, layer):
    """Double the precision with Y_j = Y_(j-1) * (1 + t^d Y_j^2)."""
    shift = LANE * ((1 << layer) - 1)
    current = 1
    terms = 1
    while terms < PRECISION:
        terms = min(PRECISION, 2 * terms)
        keep = mask(terms)
        square = current * current & keep
        factor = 1 | ((square << shift) & keep)
        current = (previous & keep) * factor & keep
    return current


def independent_check(coefficients, layer):
    """Verify x_j(q) Y_j(Delta(q))^2 = Delta(q) directly at 512 terms."""
    terms = 512
    keep = mask(terms)
    delta = sum(1 << (LANE * x * x) for x in range(1, 23, 2))
    modulus = 1 << (layer + 2)
    xj = 0
    for a in range(1, terms, 2):
        if a % modulus in (1, modulus - 1):
            for n in range(a, terms, 2 * a):
                xj ^= 1 << (LANE * n)
    power = 1
    value = 0
    delta_squared = delta * delta & keep
    for coefficient in coefficients[:terms // 2]:
        if coefficient:
            value ^= power
        power = power * delta_squared & keep
    if xj * value & keep != delta:
        raise ArithmeticError("independent Lambert sum mismatch")


def binary_rank(rows):
    pivots = {}
    for row in rows:
        vector = int.from_bytes(row, "little")
        while vector:
            col = vector.bit_length()
            if col not in pivots:
                pivots[col] = vector
                break
            vector ^= pivots[col]
    return len(pivots)


def check():
    if PRECISION >= 1 << LANE:
        raise ArithmeticError("coefficient lanes are too narrow")
    current = 1
    results = []
    for i in range(1, LAYERS + 1):
        current = next_layer(current, i)
        coefficients = current.to_bytes(PRECISION * 2, "little")[::2]
        independent_check(coefficients, i)
        degree = 1 << i
        columns = 4 * degree
        full = binary_rank(coefficients[a::degree][:columns] for a in range(degree))
        fixed = binary_rank(
            coefficients[(1 << (k - 1)) - 8::1 << k][:columns]
            for k in range(5, i + 1)
        )
        if full != degree or fixed != max(0, i - 4):
            raise ArithmeticError(f"more precision needed at layer {i}")
        results.append(dict(layer=i, columns=columns, full=full, offset16=fixed))
    return results


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("use --record once or no argument to replay")
    output = Path(__file__).with_name("ranks.json")
    results = check()
    if sys.argv[1:]:
        with output.open("x") as file:
            json.dump(results, file, indent=2)
            file.write("\n")
    if json.loads(output.read_bytes()) != results:
        raise ArithmeticError("recorded ranks changed")
    print(results)
