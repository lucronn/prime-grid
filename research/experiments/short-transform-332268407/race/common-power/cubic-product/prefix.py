"""Independent shared integer norm check against all original prize-size inputs."""
import json
from hashlib import sha256
from math import prod
from pathlib import Path

from flint import fmpz

from product import triangular_product


def multiply(left, right):
    a, b = left
    c, d = right
    return a * c - b * d, a * d + b * c + b * d


def determinant_norm(left, right):
    p, q = left
    u, v = right
    e, f = multiply(p, v)
    g, h = multiply(q, u)
    a, b = e - g, f - h
    return a * a + a * b + b * b


def integer_product(length):
    # A value a+bX is represented by the pair (a,b).
    points = [((2 * (j + 1), -1), (2, 0)) for j in range(length + 1)]
    points.extend(((j + 1, 0), (1, 0)) for j in range(length))
    rows = []
    for i in range(length):
        a, b = 2 - 2 * 3**i, 4 * 3**i - 2
        ray = (((i + 1) * a - 1, (i + 1) * b), (a, b))
        rows.append(fmpz(prod(determinant_norm(ray, point) for point in points)))
        points.append(ray)
    return prod(rows)


def check_prefix(length):
    here = Path(__file__).resolve().parent
    source = json.loads((here.parent / "leading-sparse" / "result.json").read_bytes())["screen"]
    skipped = {w for w, _ in source["eliminated_with_divisor"]}
    value = integer_product(length)
    assert value > 0
    for m in (2**61 - 1, 2**127 - 1):
        assert value % m == triangular_product(length, m)
    digest = sha256(str(value).encode()).hexdigest()
    modulus = value // value.gcd(fmpz(6) ** value.bit_length())
    tested = 0
    hits = []
    for w in range(source["w_first"], source["w_last"] + 1, source["w_step"]):
        if w in skipped:
            continue
        base = fmpz(3**source["t"] * w * w)
        x = pow(base, source["D"], modulus)
        factor = (x * x - x + 1).gcd(modulus)
        if factor != 1:
            hits.append([w, str(factor)])
        tested += 1
    assert tested == source["survivors"]
    return {"length": length, "candidates": tested, "pairs": tested * length * (5 * length + 1) // 2,
            "bits": value.bit_length(), "coprime_to_six_bits": modulus.bit_length(),
            "decimal_sha256": digest, "hits": hits}


if __name__ == "__main__":
    print(json.dumps(check_prefix(32), indent=2))
