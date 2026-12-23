"""Recover the first raw grid hit from isolated coefficients of an inverse theta series."""
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from math import comb, factorial, isqrt
from time import process_time

from flint import arb, ctx, fmpz, nmod_poly
import numpy as np

from grid_run_inverse import inverse_ratio
from grid_run_theta import odd_pairs
from proth_eta import (COUNT, LIMIT, MASK, POSSIBLE, CLEAN, EXPONENT,
                       mask_check, replay_sieve, special_multipliers)
from proth_eta_band import BAND, LE, RECORD_DIGEST
from proth_eta_band31 import DIGEST as SHA31, FILE as BAND31
from proth_eta_band34 import records
from proth_eta_products import even_parity
from proth_eta_shift_extract import shift_mask
from proth_interval_budget import TEST, YEAR

BLOCK = 1 << 16
BLOCKS = COUNT // BLOCK
OFFSETS = (1570, 454, 238, 125, 867, 682, 10, 574)
WINDOW = 36
CODE = 24
PERIOD = 64
SCAN = tuple(1 << (p//2 % 4) if p % 2 == 0 else 0 for p in range(PERIOD))


def response(block, height, offset):
    """[z^((d+1)block-1-r-offset)] R(z)^(3*offset+1) for delay d and residue r."""
    size = block*height
    power = 3*offset + 1
    mask = (1 << size) - 1
    value = 1
    for i in range(power.bit_length()-1, -1, -1):
        if not (power >> i) & 1:
            continue
        result = 0
        bound = (size-1) >> i
        for a in range(1, isqrt(3*bound+1)+1):
            if a % 3:
                result ^= value << ((a*a//3) << i)
        value = result & mask
    shifted = (value << offset) & mask
    data = np.frombuffer(shifted.to_bytes((size+7)//8, "little"), np.uint8)
    return np.unpackbits(data, bitorder="little", count=size).reshape(height, block)[:, ::-1]


def impulse(block, height, offsets):
    assert len(offsets) <= 8 and max(offsets) < block and block & (block-1) == 0
    planes = np.zeros((height, block), np.uint8)
    for bit, u in enumerate(offsets):
        planes |= response(block, height, u) << bit
    return planes


@lru_cache(None)
def mixing(period):
    """Row p of the lower triangular change of coordinates through delay period-1."""
    assert period & (period-1) == 0
    theta = np.zeros(period, np.uint8)
    for a in range(1, isqrt(3*period-2)+1):
        if a % 3:
            theta[a*a//3] = 1
    r = nmod_poly(theta.tolist(), 2)
    step = r.inverse_series_trunc(period).pow_trunc(3, period)
    value = step
    shifts = []
    for p in range(period):
        assert value[0] == 1
        shifts.append(tuple(i for i in range(1, period) if value[i]))
        value = value.mul_low(step, period)
    assert value == step
    return shifts


def dictionary(planes, length):
    height, block = planes.shape
    lag = (planes != 0).argmax(axis=0)
    lag[~planes.any(axis=0)] = height
    counts = Counter()
    keys = {}
    for r, d in enumerate(lag):
        if d+length <= height:
            key = planes[d:d+length, r].tobytes()
            counts[key] += 1
            keys[key] = (r, int(d))
    lookup = {key: pair for key, pair in keys.items() if counts[key] == 1}
    good = np.zeros(block, bool)
    for r, _ in lookup.values():
        good[r] = True
    return lookup, good


def mixed(planes, p, delay):
    """The raw eight-bit response at block p to a hit 'delay' blocks earlier."""
    result = planes[delay].copy()
    for i in mixing(PERIOD)[p % PERIOD]:
        if i > delay:
            break
        result ^= planes[delay-i]
    return result


def coverage(planes, schedule, good):
    height, block = planes.shape
    visible = np.zeros((PERIOD, block), np.uint8)
    for p, bits in enumerate(schedule):
        if not bits:
            continue
        for d in range(height):
            visible[(p-d) % PERIOD] |= mixed(planes, p, d) & bits
    return (visible != 0) & good


def query_index(m, j):
    """Index of the requested bit in the ordinary series w/v(w)."""
    return ((3*j+2) << m)-16


def locate(read, lookup, block=BLOCK, blocks=BLOCKS, offsets=OFFSETS,
           window=WINDOW, length=CODE, schedule=SCAN):
    """Decode a proposal. The caller must verify it by a separate primality test."""
    def sample(p, i):
        return read((p+1)*block-1-offsets[i])

    for trigger in range(blocks):
        flag = schedule[trigger % len(schedule)]
        if flag and sample(trigger, flag.bit_length()-1):
            break
    else:
        return None
    # If the first hit triggered the scan within the window, every earlier
    # block outside this range is empty. Undo the lower triangular mixing.
    start = max(0, trigger-window+1)
    unmixed = bytearray()
    first = None
    for p in range(start, min(trigger+length, blocks)):
        byte = sum(sample(p, i) << i for i in range(len(offsets)))
        for i in mixing(PERIOD)[p % PERIOD]:
            if i > len(unmixed):
                break
            byte ^= unmixed[-i]
        unmixed.append(byte)
        if byte and first is None:
            first = p
        if first is not None and p-first+1 == length:
            pair = lookup.get(bytes(unmixed[-length:]))
            if pair is None:
                return None
            r, lag = pair
            return (first-lag)*block+r if first >= lag else None
    return None


def scaled():
    """Get every X bit from series reversion, independently of the sparse decoder."""
    for m, size in [(5, 96), (7, 40), (9, 12)]:
        theta = inverse_ratio(query_index(m, size-1)+1)
        samples = [int(theta[query_index(m, j)]) for j in range(size)]
        hits = []
        composite = []
        for t in range(size):
            n = 1+((3*t+2) << m)
            if odd_pairs(n):
                hits.append(t)
                if not fmpz(n).is_prime():
                    composite.append(t)
        for block in (4, 8):
            offsets = tuple(range(block))
            height = (size+block-1)//block
            planes = impulse(block, height, offsets)
            for p in range(height):
                value = 0
                for t in hits:
                    q, r = divmod(t, block)
                    if q <= p:
                        value ^= int(mixed(planes[:, r:r+1], p, p-q)[0])
                for i in offsets:
                    j = (p+1)*block-1-i
                    if j < size:
                        assert samples[j] == (value >> i) & 1
        print("Scaled exponent, coefficients, raw hits, composites", m, size,
              len(hits), len(composite))
        if m == 9:
            # The known initial 1025 = 5²·41 contributes bit 1 at t=0.
            # Remove its column explicitly and read the next nonempty block.
            planes = impulse(4, 3, range(4))
            lookup, _ = dictionary(planes, 1)
            def read(j):
                p, u = divmod(j, 4)
                bit = int(mixed(planes[:, :1], p, p)[0]) >> (3-u) & 1
                return samples[j] ^ bit
            found = locate(read, lookup, block=4, blocks=3, offsets=range(4),
                           window=2, length=1, schedule=[1])
            assert found == 7
            prime = 1+((3*found+2) << m)
            assert fmpz(prime).is_prime() and pow(3, (prime-1)//2, prime) == prime-1
            print("Scaled t, prime", found, prime)


def checks(planes, lookup, valid):
    """Plant one isolated signal, then exercise cancellation with two close signals."""
    def example(q, r):
        @lru_cache(None)
        def read(j):
            p, u = divmod(j, BLOCK)
            delay = p-q
            if delay < 0:
                return 0
            assert delay < WINDOW
            i = OFFSETS.index(BLOCK-1-u)
            return (int(mixed(planes[:, r:r+1], p, delay)[0]) >> i) & 1
        expected = q*BLOCK+r
        assert locate(read, lookup) == expected
        return read.cache_info().currsize

    cases = []
    for q in [*range(PERIOD), BLOCKS-WINDOW]:
        visible = np.flatnonzero(valid[q % PERIOD])
        for r in (visible[0], visible[-1], visible[(2671*q) % len(visible)]):
            cases.append(example(q, int(r)))
    assert locate(lambda j: 0, lookup) is None
    print("Planted first hits, largest observed query count", len(cases), max(cases))

    def close_pair(j):
        p, u = divmod(j, BLOCK)
        bit = OFFSETS.index(BLOCK-1-u)
        pair = mixed(planes[:, [9, 19]], p, p)
        return int(pair[0] ^ pair[1]) >> bit & 1
    assert (planes[0, 9] & planes[0, 19] & 1) == 1
    assert locate(close_pair, lookup) is None
    print("Supplied simultaneous hits at labels 9 and 19 cancel the first read")


def support(planes, all_bits):
    """Reconcile exact linear weights with archived divisors, without assuming outcomes."""
    k = 3*BLOCK-1-3*OFFSETS[0]
    assert k == 191897 and k.bit_length()+EXPONENT == 332192825
    # Recheck the first scan with a reciprocal series instead of the positive-power rule.
    r = np.zeros(BLOCK, np.uint8)
    for j in range(1, isqrt(3*BLOCK-2)+1):
        if j % 3:
            r[j*j//3] = 1
    reverse = nmod_poly(r.tolist(), 2).inverse_series_trunc(BLOCK).pow_trunc(k, BLOCK)
    first = np.array([int(reverse[(k-2)//3-i]) if i <= (k-2)//3 else 0
                      for i in range(BLOCK)], dtype=bool)
    assert np.array_equal(first, planes[0] & 1)
    possible = np.unpackbits(np.frombuffer(all_bits[:BLOCK//8], np.uint8), bitorder="little")
    left = first & possible.astype(bool)
    before = int(left.sum())

    def archived():
        for file, checksum in ((BAND, RECORD_DIGEST), (BAND31, SHA31)):
            data = file.read_bytes()
            assert sha256(data).hexdigest() == checksum
            yield from LE.iter_unpack(data)
        yield from records()

    for t, prime in archived():
        if t < BLOCK and left[t]:
            even_parity(t, prime)
            left[t] = False
    print("First read support, unresolved through 28 bits, after later parity witnesses",
          int(first.sum()), before, int(left.sum()))
    live = np.unpackbits(np.frombuffer(shift_mask(), np.uint8), bitorder="little")
    rows = live.reshape(BLOCKS, BLOCK)
    assert rows[0, 9] and rows[0, 19]
    counts = [int(np.count_nonzero(rows[p] & (planes[0] >> (p//2 % 4))))
              for p in range(0, BLOCKS, 2)]
    assert (counts[0], min(counts), sum(counts)) == (1532, 149, 552934)
    print("Current clean labels in first row, minimum diagonal support, distinct total",
          counts[0], min(counts), sum(counts))


def clean_labels():
    clean = np.unpackbits(np.frombuffer(MASK.read_bytes(), np.uint8), bitorder="little")
    clean[list(special_multipliers())] = 0
    assert int(clean.sum()) == CLEAN
    return clean


def probability(counts, lookahead):
    """Bound disjoint successes with an empty prefix through block p+lookahead."""
    ctx.prec = 132
    possible = replay_sieve(mask_check())
    all_bits = possible.to_bytes(COUNT//8, "little")
    rows = np.frombuffer(all_bits, "<u8").reshape(BLOCKS, -1)
    totals = np.bitwise_count(rows).sum(axis=1).cumsum()
    assert int(totals[-1]) == POSSIBLE
    low, high = arb(149)/10**9, arb(151)/10**9
    main = arb(0)
    assert len(counts) + lookahead == BLOCKS
    for p, count in enumerate(counts):
        other = int(totals[p+lookahead])-1
        main += int(count)*low*(1-high)**other
    mu = POSSIBLE*high
    loss = mu**13/factorial(12)
    for d in range(0, 12, 2):
        loss += mu**(d+1)*comb(d+1, 2)/(factorial(d)*(LIMIT-d-2))
    risk = arb(POSSIBLE)/(7*LIMIT)
    lower = main-loss-risk
    print("Covered clean starts", int(counts.sum()))
    print("Comparison, joint allowance, square risk, modeled lower",
          *(float(x) for x in (main, loss, risk, lower)))
    assert lower > arb("0.5")
    return all_bits


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    scaled()
    planes = impulse(BLOCK, WINDOW, OFFSETS)
    lookup, good = dictionary(planes, CODE)
    valid = coverage(planes, SCAN, good)
    print("Unique keys, seen phases and residues, fraction", len(lookup),
          int(valid.sum()), float(valid.mean()))
    checks(planes, lookup, valid)
    limit = BLOCKS//2 + (WINDOW+CODE-1)*len(OFFSETS)
    print("Maximum reads, seconds per read", limit, (YEAR-1000-TEST-564000)/limit)
    rows = clean_labels().reshape(-1, PERIOD, BLOCK)
    counts = np.count_nonzero(rows & valid, axis=2).reshape(-1)[:BLOCKS-WINDOW+1]
    assert int(counts.sum()) == 5498310
    support(planes, probability(counts, WINDOW-1))
    print("CPU seconds excluding child process", round(process_time()-start, 3))


if __name__ == "__main__":
    main()
