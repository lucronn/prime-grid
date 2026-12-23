"""Shared low words and exact transfer bounds on the 127 * 2^j + 1 grid."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
from math import gcd
from random import Random
from statistics import median
from time import process_time

import gmpy2 as g
import numpy as np
from flint import arb, ctx, fmpz

from grid_heritage_binary import H, L, P, extend, sieve

MASK = (1 << 64)-1
LOOK = 48
EXPONENT = P << 22
WORD_DIGEST = "3056551ceeee0f05e64343750b11cbd85694e02702186cd7f32639397b90e81b"
MASK_DIGEST = "879cd1d2617f6bb105e623c6c1c6b0a88283d54f8fc738ca9e24cc36757b4d9d"
STRIKES = (
    (3736, 3548, 597761, 5135),
    (4126, 1936, 165041, 6685),
    (4342, 238, 91183, 6494),
    (4820, 3170, 689261, 9937),
    (4868, 1018, 116833, 7405),
    (4994, 3712, 344587, 5816),
    (5494, 4870, 65929, 5239),
    (5832, 2566, 139969, 8296),
)


def label(j):
    return (g.mpz(P) << j)+1


def words(data, offsets):
    """Return unaligned 64-bit words from the given bit positions."""
    index = offsets >> 6
    shift = offsets & 63
    return (data[index] >> shift) | (data[index+1] << (64-shift))


def reader(value, last):
    x, tail = divmod(value, P*P)
    size = max(2*last, x.bit_length())
    data = np.frombuffer(x.to_bytes(8*((size+63)//64+2), "little"), "<u8")
    return data, int(tail)


def read(data, tail, j):
    """Require X < 2^(3*j-48), j >= 64. Return low words and carry certificates."""
    a = (words(data, j-LOOK) & ((1 << LOOK)-1)).astype(np.int64)
    c = (words(data, 2*j-LOOK) & ((1 << LOOK)-1)).astype(np.int64)
    v = P*P*a-P*c
    d = P << LOOK
    carry, rem = np.divmod(v, d)
    clear = (rem >= P+1) & (rem < d-(P*P+2))
    low = (int(data[0])*P*P+tail) & MASK
    result = np.uint64(low)-P*words(data, j)+words(data, 2*j)-carry.astype(np.uint64)
    return result, clear


def reduced():
    # Check the word formula on random three-chunk inputs, and exercise
    # a case where a carry certificate must decline to decide.
    rng = Random(20261219)
    checked = 0
    for bits in (200, 256, 368, 409, 523, 675):
        start = max(64, (bits+LOOK+2)//3)
        j = np.arange(start, start+128, dtype=np.uint64)
        for _ in range(4):
            x = g.mpz(rng.getrandbits(bits))
            data, tail = reader(x, int(j[-1]))
            answer, clear = read(data, tail, j)
            for k, exponent in enumerate(j):
                if clear[k]:
                    assert int(answer[k]) == (x % label(int(exponent))) & MASK
                    checked += 1
    data, tail = reader(g.mpz(0), 128)
    assert not read(data, tail, np.array([128], dtype=np.uint64))[1][0]
    print("Reduced certified word reads", checked)

    found = 0
    for j in range(8, 258, 2):
        n, m = int(label(j)), int(label(j+2))
        e = (n-1)//2
        assert m == 4*n-3 and gcd(m, n) == 1
        r = pow(3, e, n)
        # One explicit quotient lift for the cross-step formula.
        y = pow(3, e, n*m)
        q = (y-r)//n
        moved = (r+(3*q)*pow(4, -1, m)) % m
        assert moved == pow(3, e, m)
        verdict = pow(moved, 4, m) == m-1
        assert verdict == bool(fmpz(m).is_prime())
        if verdict:
            assert pow(n, (m-1)//2, m) == m-1
            found += 1
    print("Reduced transfers, primes", len(range(8, 258, 2)), found)

    for j in (2, 4, 6, 8):
        n, m = int(label(j)), int(label(j+2))
        length = j//2+3
        values = set()
        for digits in product(range(4), repeat=length):
            value = sum(d*pow(n, k, m) for k, d in enumerate(digits)) % m
            values.add(value)
        assert len(values) == 4**length
        print("Different two-bit digit blocks", j, len(values))


def compare(exponents):
    cases = [(label(j), label(j+2), P << (j-1)) for j in exponents]

    def lift(n, m, e):
        y = g.powmod(3, e, n*m)
        return y % n, g.powmod(y, 4, m)

    def direct(n, m, e):
        return g.powmod(3, e, n), g.powmod(3, 4*e, m)

    reference = [direct(*case) for case in cases]
    times = {direct: [], lift: []}
    for i in range(6):
        for method in ((direct, lift) if i % 2 else (lift, direct)):
            start = process_time()
            result = [method(*case) for case in cases]
            times[method].append(1000*(process_time()-start))
            assert result == reference
    print("Pair count, median CPU ms for two outputs, direct and lift",
          len(cases), median(times[direct]), median(times[lift]))


def successors(live):
    # Jacobi(N_j, N_{j+d}) = Jacobi(N_{j mod d}, 2^d-1).
    table = np.zeros((115, 114), dtype=np.int8)
    for d in range(2, len(table), 2):
        k = (1 << d)-1
        for r in range(0, d, 2):
            table[d, r] = g.jacobi(label(r), k)
            assert table[d, r] == g.jacobi(label(r+d), label(r+2*d))
    counts = np.zeros(3, dtype=np.int64)
    gaps = np.zeros(len(table), dtype=np.int64)
    prev = None
    for start in range(0, len(live), 1 << 18):
        j = L+1+2*(np.flatnonzero(live[start:start+(1 << 18)])+start)
        if prev is not None:
            j = np.concatenate(([prev], j))
        prev = int(j[-1])
        d = np.diff(j)
        assert d.max() <= 114
        gaps += np.bincount(d, minlength=len(gaps))
        symbols = table[d, j[:-1] % d]
        counts += np.bincount(symbols+1, minlength=3)
    assert counts.tolist() == [7_473_737, 0, 6_368_626]
    assert gaps[2] == 2_408_567 and gaps[114]
    print("Adjacent survivors, Jacobi -1, 0, +1, at distance two", *counts, gaps[2])


def rebuild(old):
    copy = old.copy()
    hits = []
    start = process_time()
    for d in range(2, 6145, 2):
        modulus = (g.mpz(1) << d)-1
        x = g.mpz(P)
        for r in range(0, d, 2):
            factor = g.gcd(1+x, modulus)
            x <<= 2
            if factor <= 65536:
                continue
            section = copy[((r-L-1) % d)//2::d//2]
            count = int(section.sum())
            if count:
                hits.append((d, r, int(factor), count))
                section[:] = False
    assert tuple(hits) == STRIKES
    print("Gap census CPU s", process_time()-start)
    return copy


def remaining(old=None):
    if old is None:
        old = extend(sieve())
    live = old.copy()
    for d, r, q, count in STRIKES:
        assert fmpz(q).is_prime() and pow(2, d, q) == 1
        assert P*pow(2, r, q) % q == q-1
        section = live[((r-L-1) % d)//2::d//2]
        assert int(section.sum()) == count
        for position in np.flatnonzero(section):
            j = L+1+(r-L-1) % d+d*int(position)
            assert L < j < H and j % d == r
            assert (pow(2, j+7, q)-pow(2, j, q)+1) % q == 0
        section[:] = False
    assert int(live.sum()) == 13_787_357
    digest = sha256(np.packbits(live, bitorder="little")).hexdigest()
    assert digest == MASK_DIGEST
    print("Extended survivors, mask digest", live.sum(), digest)
    return live


def full(live):
    ctx.prec = 160
    logtwo = arb(2).log()
    logs = [(P << t)*arb(3).log()/logtwo for t in (21, 22)]
    bounds = [int(x.floor().unique_fmpz()) for x in logs]
    assert bounds == [422_136_224, 844_272_448]
    assert logs[0] < bounds[0]+arb(1)/2
    assert arb(P).log()/logtwo > arb(13)/2
    first, last = L+1+2*int(live.argmax()), H-1-2*int(live[::-1].argmax())
    count = int(live.sum())
    assert 3*first-LOOK > bounds[1]+1
    start = process_time()
    value = g.mpz(3)**EXPONENT
    assert value.bit_length() == bounds[1]+1
    data, tail = reader(value, H)
    print("Power bits, stored bytes, preparation CPU s",
          value.bit_length(), data.nbytes, process_time()-start)
    mid = len(live)//2
    middle = L+1+2*(mid+int(live[mid:].argmax()))
    for j in (first, middle, last):
        actual = value % label(j)
        answer, clear = read(data, tail, np.array([j], dtype=np.uint64))
        assert clear[0] and int(answer[0]) == actual & MASK
        print("Direct GMP check", j, f"{int(answer[0]):016x}")
    del value
    digest = sha256()
    certifications = 0
    first_wraps = 0
    min_bound, max_bound = H, 0
    thresholds = [64, 1 << 20, 10_000_000, 50_000_000]
    tallies = np.zeros(len(thresholds), dtype=np.int64)
    start = process_time()
    for offset in range(0, len(live), 1 << 19):
        indices = np.flatnonzero(live[offset:offset+(1 << 19)])+offset
        j = L+1+2*indices
        answer, clear = read(data, tail, j.astype(np.uint64))
        assert clear.all()
        digest.update(answer.astype("<u8", copy=False))
        certifications += len(j)
        early = j+7 <= bounds[0]
        first_wraps += int(early.sum())
        b = np.where(early, bounds[0], bounds[1])
        w = np.minimum(b-j-7, 2*j+12-b)
        min_bound = min(min_bound, int(w.min()))
        max_bound = max(max_bound, int(w.max()))
        for i, cutoff in enumerate(thresholds):
            tallies[i] += (w >= cutoff).sum()
    assert certifications == count
    print("Certified words, aggregate read and count CPU s", certifications, process_time()-start)
    assert digest.hexdigest() == WORD_DIGEST
    assert first_wraps == 9_275_789 and tallies.tolist() == [
        13_842_357, 13_680_147, 12_295_319, 6_108_073]
    print("Word digest", digest.hexdigest())
    print("First wrap 21, first wrap 22", first_wraps, count-first_wraps)
    print("Rational exclusion, min, max, thresholds", min_bound, max_bound,
          dict(zip(thresholds, tallies.tolist())))
    print("Exponent bit bound on sparse updates", (first-23)//128+1)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="also compute the shared 844-million-bit checkpoint")
    parser.add_argument("--rebuild", action="store_true", help="also check every even gap through 6,144")
    args = parser.parse_args()
    ctx.threads = 1
    reduced()
    compare(range(8, 258, 2))
    compare(range(256, 2049, 256))
    old = extend(sieve())
    successors(old)
    live = remaining(old)
    if args.rebuild:
        assert np.array_equal(live, rebuild(old))
    del live
    if args.full:
        full(old)
