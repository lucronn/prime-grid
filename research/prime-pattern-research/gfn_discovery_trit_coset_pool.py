"""Conservative mixed-phase arithmetic budget on any full quota from the original grid."""

from fractions import Fraction as F
from math import gcd, prod

from flint import arb, ctx
import numpy as np

from gfn_discovery_parity_grid import SIZE, axis, select
from gfn_discovery_trit_coset import EXTRA, FIXED, N, R, SMALL, VARIABLE
from gfn_discovery_trit_coset_price import LOG, WIDTHS, price, switches
from gfn_discovery_trit_narrow_price import binary, group
from gfn_discovery_trits import BLOCK, first, second


JOBS = 1_582_313
MIN_BITS = 332_192_429 - (9 * N - 1)
MAX_BITS = 330_727_760


def scale_check():
    # Every input scale in a rotation field can be absorbed into the S exit row.
    count = 0
    plans = (first(), second())
    for q in VARIABLE:
        if q % 3 != 2:
            continue
        inverse = pow(3, -1, q - 1)
        for width, _, _ in WIDTHS:
            if (q - 1) % (2 * N // width):
                continue
            m = N // width
            for plan in plans:
                rotations = [v for v in VARIABLE if plan.radix % v == 0 and v != q]
                part = prod(rotations[:4]) * prod(EXTRA)
                sigma = pow(R**2 * pow(m * part, -1, q), inverse, q)
                assert (m * part * sigma**3 - R**2) % q == 0
                for x in (1, q // 2, q - 1):
                    scaled = x * sigma % q
                    assert m * part * scaled**3 % q == R**2 * x**3 % q
                count += 1
    print("Guaranteed fields and checked scales", sum(q % 3 == 2 for q in VARIABLE), count)


def histogram():
    columns = axis()
    rows = select(columns)
    masks = [0] * 4
    for i, (_, triple) in enumerate(columns):
        masks[sum(VARIABLE[j] % 3 == 2 for j in triple)] |= 1 << i
    counts = [0] * 6
    for row in rows:
        extra = sum(VARIABLE[j] % 3 == 2 for j in row.pair)
        for k, mask in enumerate(masks):
            counts[k + extra] += (mask & row.unique).bit_count()
    assert sum(counts) == 5_801_814

    # Recompute using only integer axis products, gcd and unpacked geometry.
    fields = prod(q for q in VARIABLE if q % 3 == 2)

    def degree(key):
        part = gcd(key, fields)
        return (part.bit_length() - 1 + 30) // 31

    assert all(29 * k > 31 * (k - 1) for k in range(1, 6))
    assert all(2**29 < q < 2**31 for q in VARIABLE)
    column_counts = np.array([degree(key) for key, _ in columns], dtype=np.int8)
    check = np.zeros(6, dtype=np.int64)
    for row in rows:
        packed = np.frombuffer(row.unique.to_bytes((SIZE + 7) // 8, "little"), dtype=np.uint8)
        live = np.unpackbits(packed, count=SIZE, bitorder="little").astype(bool)
        check += np.bincount(column_counts[live] + degree(row.key), minlength=6)
    assert counts == list(check)
    remaining = JOBS
    credit = 0
    for k, count in enumerate(counts):
        take = min(remaining, count)
        remaining -= take
        credit += k * take
    assert remaining == 0
    assert credit == 1_606_193
    print("Guaranteed roots by multiplicity, minimum total and mean", counts, credit, credit / JOBS)
    return F(credit, JOBS)


def bounds(credit):
    # log2(3) is strictly between LOG and LOG+10^-17.
    log = arb(3).log() / arb(2).log()
    low = arb(LOG.numerator) / LOG.denominator
    assert low < log < low + arb("1e-17")
    min_blocks = int(MIN_BITS / (LOG + F(1, 10**17))) // BLOCK
    max_blocks = int((MAX_BITS + 1) / LOG) // BLOCK
    prep = (3**BLOCK - 1) // 2
    overhead = 3 + (prep.bit_length() - 1) + 2 * (prep.bit_count() - 1 + max_blocks)
    print("Blocks min/max and overhead ceiling in binary units", min_blocks, max_blocks, overhead)

    # Reserve all five second roots here. Subtract only the guaranteed count later.
    worst = []
    for w in switches():
        step = binary(w)[1]
        rotations = [price(q, w) for q in VARIABLE]
        assert rotations.count(max(rotations)) >= 5
        transform = 5 * max(rotations) + sum(price(q, w) for q in FIXED + SMALL)
        carry = 54 + 11 * w + group(6, 12, w) + group(12, 6, w)
        gap = LOG * step - (transform + carry + 9)
        assert gap > 0
        allowed = min_blocks * BLOCK * (gap + credit) / step - overhead
        worst.append((allowed, w))
        if w in (1, F(12, 11), 2):
            print("Mixed price, binary steps/job, %, steps/block",
                  w, float(allowed), float(100 * allowed / MAX_BITS), float(allowed / max_blocks))
    floor, where = min(worst)
    assert floor > 94_658 and where == F(12, 11)
    print("Uniform price floor at", where, "net steps/job", float(floor),
          "net %", float(100 * floor / MAX_BITS), "steps/block", float(floor / max_blocks))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    ctx.prec = 256
    scale_check()
    bounds(histogram())
