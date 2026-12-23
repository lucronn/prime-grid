"""Bound every 13-row column around S and C/2 on the unscreened GFN geometry."""

from math import comb, gcd, prod
from time import process_time

from flint import ctx, fmpz
from gmpy2 import powmod
import numpy as np

from gfn_discovery_parity_grid import SIZE, VARIABLE, axis, family_ranks, select, unpack
from structure import primes_through


STEP = 30_030
SHIFTS = tuple(r*STEP for r in range(-6, 7) if r)
LIMIT = 1201
PRIMES = primes_through(LIMIT)
SMALL = prod(PRIMES)
WIDTH = (SIZE+7)//8


def geometry(columns, rows):
    """Keep the first occurrence of each five-set, and all admissible half bases."""
    assert all(q % (1 << 19) == 1 for q in VARIABLE)
    assert all(fmpz(q).is_prime() for q in VARIABLE)
    multipliers = {r.d for r in rows}
    # A prime divisor of C^(2^21)+1 is 1 modulo 2^22. A prime anywhere
    # in these two 13x13 squares already fails the weaker modulus 2^19.
    for u in {1} | {d//2 for d in multipliers}:
        for r in range(-6, 7):
            for c in range(-6, 7):
                if (u, r, c) != (1, 0, 0):
                    assert (u + r*STEP + c - 1) % (1 << 19)
    allowed = {d for d in multipliers if gcd(d//2, STEP) == 1}
    assert len(multipliers) == 61 and len(allowed) == 18
    # Every omitted C/2 row has a common divisor with STEP, so scores zero.
    half = [(r.key//2, r.unique) for r in rows if r.d in allowed]
    seen = np.zeros(comb(len(VARIABLE), 5), dtype=np.bool_)
    active = unpack([r.unique for r in rows])
    pairs = {}
    for i, mask, ranks in family_ranks(columns, rows, active):
        choice = np.zeros(SIZE, dtype=np.bool_)
        choice[mask] = ~seen[ranks]
        seen[ranks] = True
        key = rows[i].key//rows[i].d
        if choice.any():
            pairs[key] = pairs.get(key, 0) | int.from_bytes(
                np.packbits(choice, bitorder="little"), "little")
    assert sum(x.bit_count() for x in pairs.values()) == int(seen.sum())
    print("Distinct S, active half bases, omitted zero-score bases",
          int(seen.sum()), sum(bits.bit_count() for _, bits in half),
          sum(r.unique.bit_count() for r in rows if r.d not in allowed))
    return list(pairs.items()), half


def sieve(weights, triples):
    """A center a*t has a blocked site when t = -shift/a modulo p."""
    blocked = [[0]*12 for _ in weights]
    assert all(gcd(a, STEP) == 1 for a, _ in weights)
    for p in PRIMES:
        if p <= 13:
            continue
        masks = [0]*p
        for j, t in enumerate(triples):
            masks[t % p] |= 1 << j
        for (a, _), row in zip(weights, blocked, strict=True):
            if a % p == 0:
                # No shift is 0 modulo p.
                continue
            unit = STEP*pow(a, -1, p) % p
            for i in range(6):
                residue = (i+1)*unit % p
                row[5-i] |= masks[residue]
                row[6+i] |= masks[-residue]
    count = np.array([i.bit_count() for i in range(4096)], dtype=np.uint8)
    codes = (1 << np.arange(12)).astype(np.uint16)
    possible = np.empty((len(weights), SIZE), dtype=np.uint16)
    for i, ((_, valid), row) in enumerate(zip(weights, blocked, strict=True)):
        raw = b"".join((valid & ~hit).to_bytes(WIDTH, "little") for hit in row)
        bits = np.frombuffer(raw, dtype=np.uint8).reshape(12, WIDTH)
        possible[i] = codes @ np.unpackbits(bits, axis=1, bitorder="little", count=SIZE)
    return possible, count[possible]


def best_column(name, weights, triples):
    start = process_time()
    possible, upper = sieve(weights, triples)
    print(name, "sieve seconds, histogram for 1..12", round(process_time()-start, 4),
          np.bincount(upper.ravel(), minlength=13)[1:].tolist(), flush=True)
    winner, best, tested = None, 0, 0
    # Upper bounds include all true primes. A failed Fermat check is
    # conclusive. Only a fully certified column may improve the lower bound.
    for score in range(12, 0, -1):
        if score <= best:
            break
        for pos in np.flatnonzero(upper == score).tolist():
            i, j = divmod(pos, SIZE)
            x = weights[i][0]*triples[j]
            mask = int(possible[i, j])
            if score == 12:
                assert all(gcd(x+s, SMALL) == 1 for s in SHIFTS)
            remaining = score
            while mask and remaining > best:
                bit = mask & -mask
                mask -= bit
                n = x + SHIFTS[bit.bit_length()-1]
                tested += 1
                if powmod(2, n-1, n) != 1:
                    remaining -= 1
            if remaining > best:
                primes = [s//STEP for s in SHIFTS if fmpz(x+s).is_prime()]
                assert len(primes) <= remaining
                if len(primes) > best:
                    best = len(primes)
                    winner = (x, primes, i, j)
                    if best == score:
                        break
    assert winner and best < 12
    x, primes, i, j = winner
    assert weights[i][1] >> j & 1 and x == weights[i][0]*triples[j]
    assert 1 << 80 < x - 6*STEP < x + 6*STEP < 1 << 160
    assert all((gcd(x+s, SMALL) == 1) == bool(possible[i, j] & (1 << k))
               for k, s in enumerate(SHIFTS))
    print(name, "maximum, center, prime offsets, triple index, Fermat calls, total CPU",
          best, x, primes, j, tested, round(process_time()-start, 4), flush=True)


def main():
    ctx.threads = 1
    columns = axis()
    rows = select(columns)
    triples = [t for t, _ in columns]
    products, half = geometry(columns, rows)
    for name, weights in (("S", products), ("C/2", half)):
        best_column(name, weights, triples)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable geometry checks")
    main()
