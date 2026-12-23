"""A split small-divisor screen on all 2^23 scalar bitmap positions."""

from hashlib import sha256
from math import prod
from struct import pack
from time import process_time

import numpy as np
from flint import ctx, fmpz

FIRST = 1 << 26
END = FIRST + (1 << 15)
S = 235_387_244
BITS = 328
R = 15
LOW = 12
WIDTH = 1 << LOW
SEEDS = 256
PARITY = 1 + (1 << 24)
EXPECTED = "a28bb5c200ef7331f0397fb623358e296507d13ec1d14c83fdcd12432a88b74e"


def residual_batches(wheel, primes):
    """Share the first division of the 96-million-bit wheel."""
    groups = [primes[i:i + 64] for i in range(0, len(primes), 64)]
    moduli = [prod(fmpz(p) for p in group) for group in groups]
    common = wheel % prod(moduli)
    for group, modulus in zip(groups, moduli, strict=True):
        remainder = common % modulus
        scales = [(-int(remainder % p) * pow(2, S, p)) % p for p in group]
        yield group, np.array(scales, dtype=np.int64)


def products(factors, p):
    """Rows are primes, columns are subset masks."""
    result = np.ones((len(p), 1 << len(factors)), dtype=np.int64)
    for bit, factor in enumerate(factors):
        half = 1 << bit
        result[:, half:2*half] = result[:, :half] * factor[:, None] % p[:, None]
    return result


def split(primes, scale):
    p = np.array(primes, dtype=np.int64)
    powers = np.array([pow(2, BITS, q) for q in primes], dtype=np.int64)
    factors = []
    for _ in range(R):
        factors.append((1 + powers) % p)
        powers = powers * powers % p

    # Match 1/u_low to -FW beta u_high c. A vanishing low factor
    # can never strike, so give that side a key outside the residue field.
    inverses = [np.array([pow(int(x), q - 2, q) for x, q in zip(row, primes, strict=True)],
                         dtype=np.int64) for row in factors[:LOW]]
    left = products(inverses, p)
    left = np.where(left == 0, p[:, None], left)
    low_parity = np.bitwise_count(np.arange(WIDTH, dtype=np.uint16)) % 2
    left = 2 * left + low_parity

    high = products(factors[LOW:], p)
    beta = np.empty((len(p), SEEDS), dtype=np.int64)
    current = (3 << 24) % p
    for h in range(SEEDS):
        beta[:, h] = (1 + current) % p
        current = current * 2 % p
    base = (scale[:, None] * beta % p[:, None])[:, :, None]
    right = (base * high[:, None, :] % p[:, None, None]).reshape(len(p), -1)
    high_parity = np.bitwise_count(np.arange(high.shape[1], dtype=np.uint16)) % 2
    parity = np.tile(high_parity, SEEDS)
    changed = right * PARITY % p[:, None]
    even = 2 * np.where(parity, changed, right)
    odd = 2 * np.where(parity, right, changed) + 1

    # A shared key has a unique boundary between low and high tags.
    packed = np.concatenate((left, even, odd), axis=1)
    assert packed.shape[1] == 2 * WIDTH
    packed *= 2 * WIDTH
    packed += np.arange(2 * WIDTH)
    packed.sort(axis=1)
    values = packed // (2 * WIDTH)
    tags = packed % (2 * WIDTH)
    cross = ((values[:, :-1] == values[:, 1:]) &
             (tags[:, :-1] < WIDTH) & (tags[:, 1:] >= WIDTH))
    for row, col in zip(*np.nonzero(cross), strict=True):
        first, last = np.searchsorted(values[row], [values[row, col], values[row, col] + 1])
        for low in tags[row, first:col + 1]:
            for tag in tags[row, col + 1:last]:
                h, high_mask = divmod((int(tag) - WIDTH) % (WIDTH // 2), high.shape[1])
                yield primes[row], h, int(low) + (high_mask << LOW)


def verify(wheel, hits):
    """Re-evaluate every reported label by independent scalar powers."""
    primes = sorted({p for p, _, _ in hits})
    remainder = wheel % prod(fmpz(p) for p in primes)
    for p, h, t in hits:
        assert 0 <= h < SEEDS and 0 <= t < 1 << R
        u = prod(1 + pow(2, BITS << j, p) for j in range(R) if t & (1 << j))
        beta = 1 + (3 << (24 + h))
        c = PARITY if t.bit_count() % 2 else 1
        assert (1 + pow(2, S, p) * int(remainder % p) * beta * c * u) % p == 0


def direct(wheel, p):
    """Scan all 8,388,608 labels at one prime with no split or inversion."""
    scale = int(wheel % p) * pow(2, S, p) % p
    values = [scale]
    for j in range(R):
        factor = 1 + pow(2, BITS << j, p)
        values.extend([x * factor % p for x in values])
    for t in range(1 << R):
        if t.bit_count() % 2:
            values[t] = values[t] * PARITY % p
    coeff = np.array(values, dtype=np.int64)
    found = []
    for h in range(SEEDS):
        beta = (1 + (3 << (24 + h))) % p
        roots = np.flatnonzero((coeff * beta + 1) % p == 0)
        found.extend((p, h, int(t)) for t in roots)
    return found


def main():
    ctx.threads = 1
    begin = process_time()
    wheel = fmpz.primorial_ui(FIRST) // 6
    assert wheel.bit_length() == 96_805_568 and wheel % 3 == 1
    prepared = process_time()
    primes = [p for p in range(FIRST + 1, END, 2) if fmpz(p).is_prime()]
    hits = sorted(hit for batch in residual_batches(wheel, primes) for hit in split(*batch))
    screened = process_time()
    verify(wheel, hits)
    assert len(hits) == len(set(hits))
    labels = {(h, t) for p, h, t in hits}
    divisors = {p for p, h, t in hits}
    digest = sha256(b"".join(pack("<III", *row) for row in hits)).hexdigest()
    assert (len(primes), len(hits), len(labels), len(divisors)) == (1784, 214, 214, 198)
    assert digest == EXPECTED
    print("Primes, strikes, distinct labels, divisors, left",
          len(primes), len(hits), len(labels), len(divisors), (SEEDS << R) - len(labels))
    print("SHA-256 of ordered little-endian uint32 triples (p,h,t)", digest)
    print("First examples", hits[:4])
    p = 67_111_381
    control = direct(wheel, p)
    assert control == [row for row in hits if row[0] == p] == [(p, 84, 12416), (p, 205, 15724)]
    print("Direct control", control)
    print("Wheel, screen, combined verification and control CPU s",
          prepared - begin, screened - prepared, process_time() - screened)


if __name__ == "__main__":
    main()
