"""Compare rounded binary-power transitions with exact tests on small progression labels."""
from math import gcd, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_circle_certified import verify
from grid_strip_holdout import small_primes


def rounded(n, high, low):
    """Exact local reachability with upper residue and quotient bins and low residue bits."""
    values = np.arange(n, dtype=np.int64)
    units = np.gcd(values, n) == 1
    cell = (((values << high) // n) << low) + (values % (1 << low))
    tags, next_value = {}, {}
    for c in (1, 2):
        quotient, next_value[c] = np.divmod(c * values ** 2, n)
        upper = (quotient << high) // (c * n)
        # The normalized quotient varies by less than three bins within a residue bin.
        tags[c] = (cell << 2) + (upper & 3)
        # The low quotient digits are already fixed by the two low residues.
        mask = (1 << low) - 1
        predicted = ((c * (values & mask) ** 2 - (next_value[c] & mask))
                     * pow(n, -1, 1 << low)) & mask
        assert np.array_equal(quotient & mask, predicted)
    # The first leading bit sends the exact starting value 1 to 2.
    reachable = values == 2
    present = np.empty(1 << (high + low + 2), dtype=bool)
    for bit in bin(n - 1)[3:]:
        c = 1 + int(bit)
        present.fill(False)
        present[tags[c][reachable]] = True
        expanded = units & present[tags[c]]
        reachable.fill(False)
        reachable[next_value[c][expanded]] = True
    return bool(reachable[1])


def control():
    step = 2 * 29 * 31
    x = 2 ** 17
    start = 1 + step * (x // step + 1)
    wheel = prod(small_primes(31))
    labels = [n for n in range(start, 2 * x + 1, step) if gcd(n, wheel) == 1]
    prime = [bool(fmpz(n).is_prime()) for n in labels]
    assert len(labels) == 22 and sum(prime) == 14
    proofs = [any(verify(n, (29, 31), base) for base in range(2, 17)) for n in labels]
    assert proofs == prime
    begin = process_time()
    for _ in range(2000):
        exact = [pow(2, n - 1, n) == 1 for n in labels]
    assert exact == prime
    print("Labels, proofs, CPU seconds per exact Fermat panel",
          len(labels), sum(prime), (process_time() - begin) / 2000)
    for high, low in ((2, 2), (4, 4), (5, 8), (6, 10), (6, 11), (6, 12)):
        begin = process_time()
        result = [rounded(n, high, low) for n in labels]
        assert all(not p or ok for p, ok in zip(prime, result))
        if high + low == 18:
            assert result == exact
        print("High, low, retained primes, retained composites, CPU seconds",
              high, low, sum(prime), sum(result) - sum(prime), process_time() - begin)


def bounds():
    nbits = 332_192_810
    retained = 83_046_640
    limit = arb(150_000_000)
    omega = (nbits + 1) // 27
    log2 = arb(2).log()
    t = 1 / limit.sqrt()
    extra = (omega * ((1 + t) / (1 - t)).log() + 2 * (2 + (nbits + 1) * log2).log()) / log2
    assert 1 - omega / limit > arb("0.91")
    assert extra < 2955
    # Each chosen cell has length at least n * 2^(-retained-3).
    margin = arb(nbits) / 2 - 2 * (retained + 3) - 1 - extra
    assert margin > 160
    print("Fourier overhead bits and relative-error margin", extra, margin)


if __name__ == "__main__":
    ctx.prec = 128
    ctx.threads = 1
    bounds()
    control()
