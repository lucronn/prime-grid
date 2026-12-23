"""Compare the tree with individual determinants and original convergents."""
import json
from math import gcd, isqrt, prod
from time import process_time

from product import triangular_product


def rays(length, modulus, x):
    a = [(2 * (j + 1) - x, 2) for j in range(length + 1)]
    b = []
    c = [(j + 1, 1) for j in range(length)]
    power = 1
    for j in range(length):
        d = (1 + (2 * power - 1) * (2 * x - 1)) % modulus
        b.append((((j + 1) * d - 1) % modulus, d))
        power = 3 * power % modulus
    return a, b, c


def direct(length, modulus, x):
    a, b, c = rays(length, modulus, x)
    other = a + c
    result = 1
    for s, t in b:
        for u, v in other:
            result = result * (s * v - t * u) % modulus
        other.append((s, t))
    return result


def original_gcd(length, x):
    n = x * x - x + 1
    p, q = x - 1, 1
    a, b, c, d = 1, 0, 0, 1
    points = []
    value = 1
    root = isqrt(n)
    for i in range(3 * length + 1):
        h = (root + p) // q
        a, b, c, d = a * h + b, a, c * h + d, c
        p = h * q - p
        q = (n - p * p) // q
        for j, (u, v) in enumerate(points):
            if i % 3 == 1 or j % 3 == 1:
                value = value * (a * v - c * u) % n
        points.append((a, c))
    return gcd(n, value)


def controls():
    tested = pairs = poles = hits = extras = 0
    for length in [*range(1, 13), 17, 23, 31]:
        rows = []
        for u in (1, 5, 7, 13, 25, 35, 49, 55, 121, 289):
            x = 3**length * u
            n = x * x - x + 1
            one = triangular_product(length, n, x)
            assert one == direct(length, n, x)
            assert gcd(n, one) == original_gcd(length, x)
            conjugate = direct(length, n, 1 - x)
            rows.append((n, one * conjugate % n))
            poles += sum(gcd(t, n) > 1 for _, t in rays(length, n, x)[1])
            hits += int(1 < gcd(one, n) < n)
            extras += int(gcd(one, n) == 1 and gcd(conjugate, n) > 1)
            tested += 1
            pairs += length * (5 * length + 1) // 2
        # One norm computation per length covers all ten moduli, even with overlap.
        batch = prod(n for n, _ in rows)
        shared = triangular_product(length, batch)
        assert all(shared % n == target for n, target in rows)
    return {"inputs": tested, "oriented_pairs": pairs, "poles": poles,
            "proper_gcds": hits, "additional_conjugate_hits": extras,
            "shared_norm_batches": tested // 10}


def timed(function, *args):
    start = process_time()
    result = function(*args)
    return result, round(process_time() - start, 6)


def timing():
    modulus = 2**61 - 1
    x = next(-pow(a, (modulus - 1) // 3, modulus) % modulus
             for a in range(2, 100) if pow(a, (modulus - 1) // 3, modulus) != 1)
    rows = []
    for length in (128, 512, 2048):
        simple, simple_time = timed(direct, length, modulus, x)
        tree, tree_time = timed(triangular_product, length, modulus, x)
        assert simple == tree and tree != 0
        shared, shared_time = timed(triangular_product, length, modulus)
        assert shared == tree * triangular_product(length, modulus, 1 - x) % modulus
        rows.append({"length": length, "pairs": length * (5 * length + 1) // 2,
                     "product": tree, "norm": shared,
                     "direct_cpu_s": simple_time, "tree_cpu_s": tree_time,
                     "norm_cpu_s": shared_time})
    return {"modulus": modulus, "X": x, "rows": rows}


if __name__ == "__main__":
    print(json.dumps({"controls": controls(), "timing": timing()}, indent=2))
