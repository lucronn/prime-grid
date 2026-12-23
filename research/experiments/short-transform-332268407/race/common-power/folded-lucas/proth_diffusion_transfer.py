"""Test whether doubling the scale preserves enough information in cycle parities."""

from hashlib import sha256
from itertools import islice
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz, nmod_mat

from proth_diffusion_cycles import direct, orbit, reduce_seed
from proth_diffusion_walk import selected, walk_mask


def two_bits(r):
    scale = 1 << r
    target = 58 * scale**2
    root = isqrt(target)
    bits = []
    for a, b in ((3, 2), (7, 3)):
        first = reduce_seed(target, root, a, b*scale)
        count = sum(x*(x+1)+y*y == target and gcd(2*x+1, y) == 1
                    for x, y in orbit(target, first))
        bits.append(count % 2)
    assert sum(bits) % 2 == len(direct(1+4*target)) % 2
    return tuple(bits)


def cycle_history():
    states = {r: two_bits(r) for r in range(3, 15)}
    assert [states[j] for j in (5, 6, 7)] == [states[j] for j in (9, 10, 11)]
    assert sum(states[8]) % 2 != sum(states[12]) % 2
    print("Class parities", states)
    for size in range(1, 12):
        seen = {}
        for r in range(3+size, 15):
            key = tuple(states[j] for j in range(r-size, r))
            if key in seen and states[seen[key]] != states[r]:
                print("History length and divergent levels", size, seen[key], r)
                break
            seen[key] = r
        else:
            break


def rank(rows):
    pivots = {}
    for word in rows:
        while word:
            bit = word.bit_length()-1
            if bit not in pivots:
                pivots[bit] = word
                break
            word ^= pivots[bit]
    return len(pivots)


def missing_direction(rows):
    # Find the unique width-254 relation on the observed windows.
    basis = {}
    for row in rows:
        for shift in range(3):
            value = (row >> shift) & ((1 << 254)-1)
            while value:
                pivot = value.bit_length()-1
                if pivot not in basis:
                    basis[pivot] = value
                    break
                value ^= basis[pivot]
    free, = set(range(254)) - basis.keys()
    null = 1 << free
    for pivot in sorted(basis):
        if (basis[pivot] & null).bit_count() % 2:
            null |= 1 << pivot
    assert all(((row >> i) & null).bit_count() % 2 == 0 for row in rows for i in range(3))
    print("Unique relation, low and high indices, weight", (null & -null).bit_length()-1,
          null.bit_length()-1, null.bit_count())
    return null


def table():
    mask = walk_mask()
    labels = list(islice((t for t in range(1, 65536, 2) if selected(mask, t)), 128))
    assert len(labels) == 128 and labels[0] == 9 and selected(mask, 63)
    del mask
    wheel = int(fmpz.primorial_ui(1024))
    rows = []
    for t in labels:
        k = 2 + 3*t
        assert k < 1 << 19 and k % 2
        word = 0
        for slot in range(256):
            n = 1 + (k << (2*slot+19))
            if gcd(n, wheel) != 1:
                continue
            passed = pow(fmpz(3), (n-1)//2, n) == n-1
            if passed or slot % 31 == 0:
                assert bool(fmpz(n).is_prime()) == passed
            if passed:
                word |= 1 << slot
        rows.append(word)
    digest = sha256(b"".join(row.to_bytes(32, "little") for row in rows)).hexdigest()
    assert digest == "21b98c2b988640c5f4d32081002213ab8f1c41322e5df76ab18b07ba9ebeee69"
    print("Last label, total primes, table SHA-256", labels[-1],
          sum(row.bit_count() for row in rows), digest, flush=True)
    print("Simple rank", rank(rows))
    for width in (16, 32, 64, 128, 192, 224, 254):
        window = (1 << width)-1
        windows = [[(word >> shift) & window for shift in range(257-width)] for word in rows]
        common = rank(x for group in windows for x in group)
        print("Width, first label rank, common rank", width, rank(windows[0]), common)
        if width in (128, 254):
            sample = rows[:1] if width == 128 else rows
            matrix = [[(word >> (i+j)) & 1 for j in range(width)]
                      for word in sample for i in range(257-width)]
            reference = nmod_mat(matrix, 2).rank()
            assert reference == (rank(windows[0]) if width == 128 else common)
    null = missing_direction(rows)
    # A window shifted by three needs no new bit to disprove this relation.
    assert null == 1 << 205
    failures = [t for t, row in zip(labels, rows) if (row >> 3) & null]
    assert failures == [245, 661]
    print("Fourth-window failures", failures)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    cycle_history()
    table()
    print("CPU seconds", round(process_time()-start, 3))
