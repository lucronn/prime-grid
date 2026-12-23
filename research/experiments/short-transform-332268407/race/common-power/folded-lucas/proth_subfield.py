"""Bound shared polynomial roots on the archived Proth shift grid."""

import json
from math import gcd, isqrt, prod

from flint import fmpq_poly, fmpz

from paired_band import COUNT, DATA, REPORT, TAG, population
from transfer import PARENT, RECORD, digest, source


M = 332_192_752
MAX_V = 6 * COUNT - 5
LIMIT = 90_000


def proth_mask():
    """Restore the Proth half alone, checking each stored digest."""
    pool = json.loads((PARENT / "pool.json").read_bytes())
    report = json.loads(REPORT.read_bytes())["result"]
    proth = report["families"]["proth"]
    assert pool["design"]["m"] == M and pool["design"]["a"] == 5**24
    assert COUNT == 2**27 and report["upper"] == 2**30
    with (PARENT / "candidates.bits").open("rb") as stream:
        stream.seek(COUNT // 8)
        mask = bytearray(stream.read())
    assert len(mask) == COUNT // 8 and digest(mask) == pool["native"]["kept_sha256"]
    for j, _ in RECORD.iter_unpack(source()):
        mask[j // 8] &= ~(1 << (j % 8))
    assert digest(mask) == proth["before_sha256"]
    data = DATA.read_bytes()
    assert digest(data) == report["certificate_sha256"]
    for index, _ in RECORD.iter_unpack(data):
        if index & TAG:
            j = index ^ TAG
            mask[j // 8] &= ~(1 << (j % 8))
    assert digest(mask) == proth["after_sha256"]
    assert population(mask) == proth["after"] == 7_826_559
    return mask


def group_size(mask, u):
    total = 0
    for s in range(1, isqrt(MAX_V // u) + 1):
        if gcd(s, 6) == 1:
            j = (u * s * s - 1) // 6
            total += mask[j // 8] >> (j % 8) & 1
    return total


def group_counts():
    mask = proth_mask()
    assert group_size(mask, 1) == 597
    groups = []
    for u in range(7, LIMIT + 1, 6):
        if all(u % (r * r) for r in range(5, isqrt(u) + 1, 2)):
            groups.append((group_size(mask, u), u))
    groups.sort(reverse=True)
    max_s = isqrt(MAX_V // (LIMIT + 1))
    outside = sum(gcd(s, 6) == 1 for s in range(1, max_s + 1))
    assert outside == 31 < groups[127][0] == 36
    assert groups[:2] == [(288, 7), (145, 31)]
    totals = {k: sum(count for count, u in groups[:k]) for k in (1, 8, 16, 32, 52, 64, 128)}
    assert totals[128] == 7141 and totals[52] + 13 < totals[128]
    print("groups checked, outside s limit, outside count", len(groups), max_s, outside)
    print("largest groups", groups[:5])
    print("cumulative counts", totals)


def grid_bounds():
    odd = (151, 359, 383)
    assert all(fmpz(r).is_prime() for r in odd)
    assert M == 16 * prod(odd)
    assert gcd(151, 8 * prod(r - 1 for r in odd)) == 1
    assert 5**12 <= MAX_V < 5**13
    assert 2**55 < 5**24 and 5**24 * MAX_V < 2**86
    assert MAX_V + 1 < 2**30
    assert 2 * 256 + (30 + 2 * 648_798) * 256 < M + 55
    limits = {}
    for d in (2, 4, 8, 16, 151, 359, 383, 2416, 5744, 6128):
        assert M % d == 0
        # Require 2^256 (d 2^b)^256 (2^86)^255 < 2^(M/d).
        fixed_bits = 256 + 86 * 255 + (d**256).bit_length()
        b = (M // d - fixed_bits) // 256
        assert fixed_bits + 256 * b <= M // d < fixed_bits + 256 * (b + 1)
        limits[d] = b
    assert limits[16] == 81_011
    print("uniform coefficient bit exponents", limits)


def small():
    """Compare modular tests with literal remainders in the rational polynomial ring."""
    x = fmpq_poly([0, 1])
    shift = 2**128
    total = hits = 0
    for d in (2, 4, 8, 16):
        modulus = 1 + 7 * x**d
        n = 1 + 7 * shift**d
        for e in (2, 4, 8, 16):
            assert 8 * (2 * d)**e * 7**(e - 1) < shift
            for k in range(d):
                denominator = x**k
                inverse = pow(shift**k, -1, n)
                for a in range(-2, 3):
                    for b in range(-2, 3):
                        numerator = a + b * x
                        value = (a + b * shift) * inverse % n
                        for c in (7, 1, -2):
                            modular = (pow(value, e, n) + c) % n == 0
                            exact = (numerator**e + c * denominator**e) % modulus == 0
                            assert modular == exact
                            if modular:
                                assert c == 7 and d % e == 0
                            total += 1
                            hits += modular
    print("small root checks, hits", total, hits)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    grid_bounds()
    small()
    group_counts()
