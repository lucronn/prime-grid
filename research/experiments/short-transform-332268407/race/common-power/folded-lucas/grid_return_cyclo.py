"""A deterministic short readout for the divisor grid's cyclotomic roots."""
from math import gcd, isqrt, prod
from pathlib import Path
from time import process_time

import numpy as np
from flint import nmod_poly

from grid_return_supply import BLOCKS, M, products

Q = 4_398_046_511_087
T_EXP = 110_731_054


def ratios(blocks, modulus):
    out = [1]
    for p in blocks:
        width = 2 if p == 5 else 1
        choices = [pow(p, j, modulus) for j in range(-width, width + 1)]
        out = [a * b % modulus for a in out for b in choices]
    return out


def quotient_axis(blocks):
    # Last thirteen blocks are 1 modulo 3. Only ratios 1 modulo 3
    # from the first group can meet them, so split before joining.
    assert all(p % 3 == 1 for p in blocks[9:])
    left = [a % Q for a in ratios(blocks[:9], 3 * Q) if a % 3 == 1]
    right = ratios(blocks[9:], Q)
    values = np.fromiter((a * b % Q for a in left for b in right),
                         np.uint64, count=len(left) * len(right))
    values.sort()
    assert np.count_nonzero(values == 1) == 1
    return values


def separation():
    assert Q % 4 == 3 and all(Q % j for j in range(2, isqrt(Q) + 1))
    assert all(gcd(p, 3 * Q) == 1 for p in BLOCKS)
    assert M + 353 <= 3 * (T_EXP + 1) and 2 * (T_EXP + 2) <= M
    # Certify enough distinct steps for interpolation even at the entire grid size.
    order = Q - 1
    rest = Q - 1
    p = 2
    while p * p <= rest:
        while rest % p == 0:
            rest //= p
            if pow(2, order // p, Q) == 1:
                order //= p
        p += 1
    if rest > 1 and pow(2, order // rest, Q) == 1:
        order //= rest
    assert order >= 50_331_648 and T_EXP + 50_331_648 <= M
    print("Number of distinct steps", order)
    left = quotient_axis(BLOCKS[:13])
    right = quotient_axis(BLOCKS[13:])
    places = np.searchsorted(left, right)
    inside = places < len(left)
    matches = right[inside][left[places[inside]] == right[inside]]
    assert matches.tolist() == [1]
    print("Two quotient tables and common entries", len(left), len(right), matches)


def decode(count, first, second, t):
    if count == 0:
        return []
    if count == 1:
        return [first]
    assert count == 2
    pair = (second - first) * pow(t, -1, Q) % Q
    total = (2 * first - second) % Q
    delta = pow((total * total - 4 * pair) % Q, (Q + 1) // 4, Q)
    return sorted((total + sign * delta) * pow(2, -1, Q) % Q for sign in (-1, 1))


def small():
    # Count the roots directly, including composite labels with shared factors.
    cases = [([17], [17]), ([65, 145], []), ([17, 97], [17, 97]),
             ([17, 65], [17]), ([17, 65, 97], [17, 97])]
    for labels, hits in cases:
        assert hits == [n for n in labels if all(n % j for j in range(2, isqrt(n) + 1))]
        residues = []
        # The small example uses 8 and 16 as the required orders.
        for t in (4, 8):
            n = prod(labels)
            # A zero at x modulo n has gcd(x^t+1,n) choices for the
            # second coordinate, since y(x^t+1) = 0 modulo n.
            roots = 0
            for x in range(n):
                v = pow(x, t, n) + 1
                if not (x * v) % n:
                    roots += gcd(v, n)
            assert roots == prod(1 + t * p for p in hits)
            residues.append((roots - 1) // t)
        count = residues[0] % 4
        assert count == len(hits) and decode(count, *residues, 4) == hits
    print("Reduced direct counts verified", 2 * len(cases))


def addresses():
    rows = sorted(a for a in products(BLOCKS[:13]) if a % 3 == 1)
    cols = sorted(products(BLOCKS[13:]))
    mask = Path(__file__).with_name("grid_return_rows.bits").read_bytes()
    total = sum(x.bit_count() for x in mask)
    assert total == 11_459_326 < 2**24
    positions = []
    for i in (0, 143, 3032, 6143):
        row = int.from_bytes(mask[1024 * i:1024 * (i + 1)], "little")
        j = (row & -row).bit_length() - 1
        assert j >= 0
        positions.append((i, j))
    inverse_cols = {pow(b, -1, Q): j for j, b in enumerate(cols)}
    scale = pow(2, M, Q)
    t = pow(2, T_EXP, Q)
    for size in range(5):
        hits = [(1 + scale * rows[i] * cols[j]) % Q for i, j in positions[:size]]
        # The constant term in each prime is 1 modulo 2^24.
        assert size == sum((1 + pow(2, M, 2**24) * rows[i] * cols[j]) % 2**24
                           for i, j in positions[:size])
        values = [((prod(1 + step * p for p in hits) - 1) // step) % Q
                  for step in (t, 2 * t)]
        if size <= 2:
            assert decode(size, *values, t) == sorted(hits)
            print("Synthetic hits, readouts", positions[:size], values)
        else:
            # At k hits interpolate the degree k-1 polynomial from k samples.
            points = [pow(2, T_EXP + h, Q) for h in range(size)]
            poly = nmod_poly([], Q)
            for step in points:
                value = (prod(1 + step * p for p in hits) - 1) // step % Q
                basis = nmod_poly([1], Q)
                den = 1
                for other in points:
                    if step != other:
                        basis *= nmod_poly([-other, 1], Q)
                        den *= step - other
                poly += basis * (value * pow(den, -1, Q) % Q)
            coeffs = [1] + [(-1)**(i + 1) * int(poly[i]) for i in range(size)]
            roots = sorted(int(r) for r, e in nmod_poly(coeffs[::-1], Q).roots())
            assert roots == sorted(hits)
        recovered = []
        for p in hits:
            inverse_d = scale * pow(p - 1, -1, Q) % Q
            for i, a in enumerate(rows):
                j = inverse_cols.get(inverse_d * a % Q)
                if j is not None:
                    recovered.append((i, j))
        assert recovered == positions[:size]
    print("Mask size, synthetic locations checked", total, positions)


if __name__ == "__main__":
    start = process_time()
    small()
    separation()
    addresses()
    print("CPU seconds", process_time() - start)
