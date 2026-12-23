"""Rank complete rows by the multiplicative order of two, before reading any labels."""

from hashlib import sha256
from math import prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_pell_six import primes_through

SHIFT = 24
SCALE = 3 << SHIFT
END = 1 << 26


def period(p):
    order = p - 1
    for prime, _ in fmpz(order).factor():
        q = int(prime)
        while order % q == 0 and pow(2, order // q, p) == 1:
            order //= q
    assert pow(2, order, p) == 1
    return order


def has_root(a, p, order):
    if not a:
        return False
    target = -(a + 1) * pow(SCALE * a, -1, p) % p
    return pow(target, order, p) == 1


def adjusted(t, bits):
    product = prod(1 + (1 << (bits << j)) for j in range(t.bit_length()) if t & (1 << j))
    return product * (1 + (1 << SHIFT) if t.bit_count() % 2 else 1)


def ranking_tables():
    tables = []
    for p in primes_through(257):
        if p < 5:
            continue
        order = period(p)
        table = [order - int(has_root(a, p, order)) for a in range(p)]
        # Check the predicted residue counts against direct enumeration.
        orbit = {pow(2, j, p) for j in range(order)}
        assert len(orbit) == order
        for a in range(p):
            count = sum((1 + a + a * SCALE * u) % p == 0 for u in orbit)
            assert count == order - table[a]
        tables.append((p, table))
    return tables


def rank(tables, wheel, initial):
    groups = []
    for s in range(initial, initial + 32, 2):
        scale = wheel << s
        assert scale % 3 == 1
        rows = [scale * adjusted(t, 2) for t in range(32)]
        scores = [prod(table[a % p] for p, table in tables) for a in rows]
        ordered = sorted(range(32), key=lambda t: (-scores[t], t))
        groups.extend((k < 8, s, t, rows[t]) for k, t in enumerate(ordered))
    return groups


def classification(groups):
    # Columns and individual labels enter only after the row list is frozen.
    wheel = fmpz.primorial_ui(257)
    sample = [[0, 0, 0], [0, 0, 0]]
    seen = set()
    first = None
    for chosen, s, t, a in groups:
        counts = sample[chosen]
        for h in range(64):
            n = fmpz(1 + a * (1 + (SCALE << h)))
            assert n < 1 << (2 * s) and n % 12 == 5 and n not in seen
            seen.add(n)
            counts[0] += 1
            if n.gcd(wheel) != 1:
                continue
            counts[1] += 1
            if pow(fmpz(3), (n - 1) // 2, n) == n - 1:
                counts[2] += 1
                if chosen and first is None:
                    assert n.is_prime()
                    first = s, t, h
    selected = sample[1]
    total = [sum(column) for column in zip(*sample, strict=True)]
    ratios = [selected[2] * total[i] / (total[2] * selected[i]) for i in (0, 1)]
    print("Selected, all (tested, screened survivors, primes), raw and screened ratios, example",
          selected, total, ratios, first)


def target():
    band = [(period(p), p) for p in range(END + 32769, END + 65536, 2) if fmpz(p).is_prime()]
    band.sort()
    spread = prod(arb(order) / (order - 1) for order, p in band)
    print("New band size, least period, score spread upper bound", len(band), band[0], spread)
    assert spread < arb("1.000330")

    # Use only the eight smallest orders in this new band for a complete row ranking.
    w = fmpz.primorial_ui(END) // 6
    size = 1 << 15
    rows = np.arange(size, dtype=np.uint32)
    parity = np.bitwise_count(rows) % 2
    bad = np.zeros(size, dtype=np.uint8)
    for bit, (order, p) in enumerate(band[:8]):
        a = np.empty(size, dtype=np.int64)
        a[0] = int(w % p) * pow(2, 235_387_244, p) % p
        for j in range(15):
            half = 1 << j
            a[half:2*half] = a[:half] * (1 + pow(2, 328 << j, p)) % p
        a = a * np.where(parity, 1 + (1 << SHIFT), 1).astype(np.int64) % p
        left = -(a + 1) % p
        right = (SCALE * a) % p
        # A subgroup hit requires equal order-th powers, even if a=0 or -1.
        for digit in bin(order)[3:]:
            left = left * left % p
            right = right * right % p
            if digit == "1":
                left = left * (-(a + 1)) % p
                right = right * ((SCALE * a) % p) % p
        bad |= (left == right).astype(np.uint8) << bit
        for j in (0, 13, 234, 4000, 32767):
            assert bool(bad[j] & (1 << bit)) == has_root(int(a[j]), p, order)
    print("Orders and primes", band[:8])
    print("Rows with no orbit strikes, digest", np.count_nonzero(bad == 0),
          sha256(bad.tobytes()).hexdigest())


def translation_bound():
    """Upper bound on the effect of primes that divide a candidate multiplier."""
    # Sum 1/(p-2) on the densest possible progression using a decreasing integral.
    def tail(count, step):
        first = ((END + step - 1) // step) * step - 1
        if not count:
            return arb(0)
        return 1 / arb(first) + (1 + arb((count - 1) * step) / first).log() / step

    total = 10 / arb(END - 1)
    for j in range(15):
        n = 8 << j
        step = 4 * n
        total += tail((n + 1) // 26, step) + tail(40 * n // 26, 41 * step)
    print("Marginal survival spread under independent scale residues", total.exp())
    assert total.exp() < arb("1.0001")


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 144
    begin = process_time()
    tables = ranking_tables()
    samples = [(s, w, rank(tables, w, s + int(w % 3 != 1)))
               for s in (208, 256) for w in (1, int(fmpz.primorial_ui(19) // 6))]
    print("Ranking CPU seconds", process_time() - begin)
    for exponent, w, groups in samples:
        print("Exponent block and wheel", exponent, w)
        classification(groups)
    translation_bound()
    target()
    print("Total CPU seconds", process_time() - begin)
