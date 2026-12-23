"""Check the first locator bit and the effects of square-dilation filters."""

from hashlib import sha256
from math import isqrt
from pathlib import Path
from subprocess import run
from sys import argv
from tempfile import TemporaryDirectory

import numpy as np
from flint import ctx, fmpz, nmod_poly

from grid_run_inverse import inverse_ratio, theta
from grid_run_locator import BLOCK, OFFSETS, query_index, response
from grid_run_theta import odd_pairs
from grid_strip_holdout import small_primes
from proth_eta import COUNT, EXPONENT, LIMIT, mask_check, replay_sieve
from proth_eta_band import BAND, LE, RECORD_DIGEST
from proth_eta_band31 import FILE as BAND31, DIGEST as SHA31
from proth_eta_band34 import records
from proth_eta_products import even_parity
from proth_eta_shift_extract import shift_mask


FIRST = BLOCK-1-OFFSETS[0]
SHORT = (5, 7, 11, 13, 17, 19, 23, 29, 31, 35, 41, 43, 53, 55, 61, 65,
         67, 83, 89, 95, 139, 751, 1049)
WITNESSES = (
    (41065, 17, 314978233), (9452, 5, 326134519), (50751, 7, 398196047),
    (8227, 5, 398374937), (4740, 7, 406852709), (49527, 5, 458745541),
    (28327, 5, 549149917), (14077, 5, 640069897), (1653, 7, 698598269),
    (25369, 7, 728788169), (23002, 5, 733701077), (63393, 7, 737770771),
    (28452, 5, 1043437723),
)


def controls():
    """Compose the modified series directly, independent of the triangular formula."""
    x = nmod_poly([0, 1], 2)
    for m, length in ((5, 96), (7, 40), (9, 12)):
        precision = query_index(m, length-1)+18
        cutoff = x**precision
        g = inverse_ratio(precision)
        v = g.inverse_series_trunc(precision).left_shift(1).truncate(precision)
        w = theta(precision-1)
        p = w.pow_trunc(17, precision)+w.pow_trunc(20, precision)
        assert p.compose_mod(v, cutoff) == x**17 + x**20
        clean = p
        for d in range(5, isqrt(precision//17)+1):
            if d % 2 and d % 3 and all(e == 1 for _, e in fmpz(d).factor()):
                clean += p.compose_mod(x**(d*d), cutoff)
        corrected = clean.compose_mod(v, cutoff).right_shift(17)
        corrected = corrected.mul_low((1+x**3).inverse_series_trunc(precision), precision)
        corrected = corrected.mul_low(g, precision)
        inverse = theta(3*length+1)
        r = nmod_poly([int(inverse[1+3*i]) for i in range(length)], 2)
        reciprocal = r.inverse_series_trunc(length)
        hits = []
        changed = 0
        for j in range(length):
            n = 1+((3*j+2) << m)
            assert n < 1 << (3*m)
            if fmpz(n).is_prime():
                hits.append(j)
            assert clean[n] == (j in hits) and p[n] == odd_pairs(n)
            row = reciprocal.pow_trunc(3*j+2, j+1)
            target = sum(int(row[j-t]) for t in hits) % 2
            index = query_index(m, j)
            assert corrected[index] == target
            changed += int(g[index] != corrected[index])
        print("Small m, reads checked, changed bits", m, length, changed)


def first_checks():
    assert FIRST == 63_965
    row = response(BLOCK, 1, OFFSETS[0])[0].astype(bool)
    assert int(row.sum()) == 21_313
    for t, p, q in WITNESSES:
        assert row[t] and LIMIT < q < 1 << 30 and fmpz(p).is_prime()
        assert (1+(3*t+2)*pow(2, EXPONENT, p*p)) % (p*p) == 0
        even_parity(t, q)
    print("First read witnesses verified", len(WITNESSES))
    return row


def start(modulus):
    return (-pow(2, -EXPONENT, modulus)-2)*pow(3, -1, modulus) % modulus


def powers_check(dilations):
    """Any odd valuation affected by a dilation needs p^3 | n and p=17 mod 24."""
    selected = set()
    for d in dilations:
        for p, e in fmpz(d).factor():
            assert e == 1 and p > 3 and p.is_prime()
            selected.add(int(p))
    checks = 0
    last = 0
    tests = [(s, pow(2, EXPONENT, s), {x*x % s for x in range(s)})
             for s in small_primes(313) if s > 3]
    for p in sorted(selected):
        if p % 24 != 17:
            continue
        cube = p**3
        root = start(cube)
        assert (1+(3*root+2)*pow(2, EXPONENT, cube)) % cube == 0
        for t in range(root, COUNT, cube):
            witness = next(s for s, b, squares in tests if p*(1+(3*t+2)*b) % s not in squares)
            last = max(last, witness)
            checks += 1
    print("Selected primes, checked cube multiples, largest local witness", len(selected), checks, last)


def square_profiles(packed):
    """Use only as many small primes as needed to cover every marked label."""
    present = np.unpackbits(np.frombuffer(packed, np.uint8), bitorder="little")
    labels = np.flatnonzero(present)
    assert len(labels) == 562_813
    radicals = np.ones(len(labels), dtype=np.uint64)
    left = len(labels)
    for q in small_primes(217_733):
        if q <= 3:
            continue
        square = q*q
        lo = start(square)
        if lo >= COUNT:
            continue
        indices = lo + square*np.flatnonzero(present[lo::square])
        if not len(indices):
            continue
        assert (1+(3*lo+2)*pow(2, EXPONENT, square)) % square == 0
        where = labels.searchsorted(indices)
        left -= int((radicals[where] == 1).sum())
        assert int(radicals[where].max())*q < 1 << 64
        radicals[where] *= q
    assert left == 0 and int(radicals.max()) == 1_176_799
    return labels, radicals


def choose(radicals):
    """Use observed profiles as candidate dilations, in triangular order."""
    profiles = np.unique(radicals).tolist()
    selected = []
    for r in profiles:
        if sum(r % d == 0 for d in selected) % 2 == 0:
            selected.append(r)
    assert all(sum(r % d == 0 for d in selected) % 2 for r in profiles)
    print("Distinct profiles, dilations, largest", len(profiles), len(selected), max(selected))
    return tuple(selected)


def filter_check(labels, radicals, first):
    assert choose(radicals[first]) == SHORT
    marked = np.zeros(len(labels), dtype=bool)
    for d in SHORT:
        marked ^= radicals % d == 0
    assert int(marked.sum()) == 532_585 and marked[first].all()
    print("Short filter total and first row", marked.sum(), len(first))
    long = choose(radicals)
    assert len(long) == 1294 and max(long) == 500_305
    powers_check(long)


def sweep(packed, first_labels):
    """Use the existing wide screen with only the square class enabled."""
    source = Path(__file__).with_name("proth_eta_band34.cpp")
    with TemporaryDirectory() as directory:
        exe = Path(directory)/"screen"
        run(["c++", "-std=c++17", "-O3", "-o", exe, source], check=True)
        result = run([exe, "--wide"], input=packed+bytes(3*len(packed)),
                     capture_output=True, check=True)
    assert list(map(int, result.stderr.split())) == [39_769_185, 26_516_101_782_838_171]
    seen = set()
    hits = []
    words = np.frombuffer(result.stdout, dtype=np.uint64)
    for word in words.tolist():
        q, t = divmod(word, 1 << 28)
        assert LIMIT < q < 1 << 30 and packed[t//8] >> (t % 8) & 1
        even_parity(t, q)
        seen.add(t)
        if t in first_labels:
            hits.append((t, q))
    assert hits == [(t, q) for t, _, q in WITNESSES]
    assert len(words) == 39_043 and len(seen) == 37_694
    print("New witnesses and distinct raw eliminations", len(words), len(seen))
    return seen


def ordinary_check(mask, row):
    def earlier():
        for file, digest in ((BAND, RECORD_DIGEST), (BAND31, SHA31)):
            data = file.read_bytes()
            assert sha256(data).hexdigest() == digest
            yield from LE.iter_unpack(data)
        yield from records()

    clean = np.unpackbits(np.frombuffer(mask.to_bytes(COUNT//8, "little")[:BLOCK//8], np.uint8),
                          bitorder="little").astype(bool)
    clean &= row
    assert int(clean.sum()) == 1848
    for t, p in earlier():
        if t < BLOCK and clean[t]:
            even_parity(t, p)
            clean[t] = False
    live = np.unpackbits(np.frombuffer(shift_mask()[:BLOCK//8], np.uint8), bitorder="little")
    assert int(clean.sum()) == 1532 and np.array_equal(clean, live & row)
    return int(clean.sum())


def full(row):
    mask = mask_check()
    possible = replay_sieve(mask)
    packed = (possible ^ mask).to_bytes(COUNT//8, "little")
    labels, radicals = square_profiles(packed)
    prefix = labels[labels < BLOCK]
    first = np.flatnonzero(row[prefix])
    assert len(first) == 171
    first_labels = set(labels[first].tolist())
    filter_check(labels, radicals, first)
    eliminated = sweep(packed, first_labels)
    clean_count = ordinary_check(mask, row)
    print("First row old bit, after witnesses, after filter",
          clean_count+len(first), clean_count+len(first_labels-eliminated), clean_count)


if __name__ == "__main__":
    if not __debug__ or argv[1:] not in ([], ["--full"]):
        raise SystemExit("Run with assertions and optional --full")
    ctx.threads = 1
    controls()
    row = first_checks()
    powers_check(SHORT)
    if argv[1:]:
        full(row)
