"""Reproduce the shared 31-to-34-bit screen and its canonical binomial projection."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from struct import Struct
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter

from flint import fmpz

from proth_eta import COUNT, EXPONENT, HERE, special_multipliers
from proth_eta_band31 import FILE as PRIOR, LE, current_mask, prime_stats, selected, trial_support


LOWER = 1 << 31
UPPER = 1 << 34
FILE = HERE/"proth_eta_band34.u64le"
DIGEST = "3685316170916c3da1a840f064317b53c8574e3e5dc2e54d02adbd21a8723f45"
MASK_SHA = "dfa4e02bf0221954c94d36237358c7b34b27aeb4dcaddd37e5abb5a9f98ad2f8"
PACKED_SHA = "753fbfbeece8af3e6f5204a86232c76a3e82959219e41da43b605634de3081da"
LIVE = 4_798_678
WORD = Struct("<Q")
NATIVE = Struct("=Q")
STATS = (657_841_546, 6_290_822_442_825_661_184)


def records():
    raw = FILE.read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    for z, in WORD.iter_unpack(raw):
        yield z % COUNT, z//COUNT


def mask34():
    mask = current_mask()
    for t, _ in records():
        mask[t//8] &= ~(1 << (t%8))
    assert sha256(mask).hexdigest() == MASK_SHA
    return mask


def trial31():
    mask = trial_support()
    for t, _ in LE.iter_unpack(PRIOR.read_bytes()):
        mask[t//8] &= ~(1 << (t%8))
    assert int.from_bytes(mask, "little").bit_count() == 5_263_001
    return mask


def replay_native(trial):
    with TemporaryDirectory() as directory:
        exe = Path(directory)/"band"
        subprocess.run(["c++", "-std=c++17", "-O3", "-Wall", "-Wextra",
                        str(HERE/"proth_eta_band34.cpp"), "-o", exe], check=True)
        for a, b, mask in ((30, 31, trial_support()), (31, 34, trial)):
            start = perf_counter()
            run = subprocess.run([exe, str(a), str(b)], input=mask, capture_output=True, check=True)
            elapsed = perf_counter()-start
            stats = tuple(map(int, run.stderr.split()))
            if a == 30:
                assert stats == (50_697_537, 81_507_897_728_041_027)
                raw = b"".join(LE.pack(z%COUNT, z//COUNT) for z, in NATIVE.iter_unpack(run.stdout))
                assert raw == PRIOR.read_bytes()
            else:
                assert stats == STATS
                raw = b"".join(WORD.pack(z) for z, in NATIVE.iter_unpack(run.stdout))
                assert raw == FILE.read_bytes()
            print("Band, stats, seconds", a, b, stats, round(elapsed, 3), flush=True)


def digit_witness(t, p):
    """Find a nonzero carry in the fixed probe C(n_t-1, 2^166096418)."""
    for depth in (3, 7, 15, 31):
        power = p**(depth+1)
        upper = pow(2, EXPONENT, power)*(2+3*t) % power
        lower = pow(2, 166_096_418, power)
        for i in range(1, depth+1):
            upper //= p
            lower //= p
            if lower % p > upper % p:
                return i
    raise ArithmeticError(("no witness in tested digits", t, p))


def verify(mask, trial):
    prior = LOWER
    eligible = Counter()
    others = set()
    widths = Counter()
    squares = [(q, pow(2, EXPONENT, q), {i*i % q for i in range(q)})
               for q in range(5, 314) if fmpz(q).is_prime()]
    witnesses = []
    digits = Counter()
    for t, p in records():
        assert prior < p < UPPER and fmpz(p).is_prime() and selected(trial, t)
        h = 2+3*t
        residue = (1+h*pow(2, EXPONENT, p*p)) % (p*p)
        assert residue and not residue % p
        if p % 24 == 17:
            witnesses.append(next(q for q, w, sq in squares if p*(1+h*w) % q not in sq))
        if selected(mask, t):
            eligible[t] += 1
            widths[p.bit_length()] += 1
        else:
            others.add(t)
        digits[digit_witness(t, p)] += 1
        prior = p
    special = others.intersection(special_multipliers())
    assert (len(eligible), len(others), len(special)) == (463_838, 41, 33)
    assert widths == {32: 167_194, 33: 161_818, 34: 156_544}
    assert Counter(eligible.values()) == {1: 442_782, 2: 20_411, 3: 628, 4: 17}
    assert (len(witnesses), max(witnesses)) == (61_180, 71)
    assert sum(digits.values()) == 485_599 and max(digits) == 18
    updated = bytearray(mask)
    for t in eligible:
        updated[t//8] &= ~(1 << (t%8))
    assert sha256(updated).hexdigest() == MASK_SHA
    assert int.from_bytes(updated, "little").bit_count() == LIVE
    print("Eligible factor records by width, factors per label", widths, Counter(eligible.values()))
    print("New eligible and special exclusions, prior overlaps", len(eligible), len(special), len(others-special))
    print("Fixed-binomial digit witnesses", sorted(digits.items()))
    print("Proven, unresolved special, eligible", COUNT-LIVE-440, 440, LIVE)


def residues(mask):
    harmonics = [Fraction()]
    for j in range(1, 8):
        harmonics.append(harmonics[-1]+Fraction(1, j))
    for t, p in records():
        if selected(mask, t):
            h = harmonics[UPPER//p]
            yield t, p, -h.numerator*pow(h.denominator, -1, p) % p


def fraction(mask):
    # Combine equal-size subtrees, storing one fraction per occupied level.
    tree = {}
    for _, p, h in residues(mask):
        u, v = fmpz(h), fmpz(p)
        level = 0
        while level in tree:
            g, d = tree.pop(level)
            u, v = u*d+g*v, v*d
            level += 1
        tree[level] = u, v
    u, v = fmpz(0), fmpz(1)
    for level in sorted(tree):
        g, d = tree[level]
        u, v = u*d+g*v, v*d
    return u % v, v


def projection(mask):
    u, v = fraction(mask)
    bits = 2*v.bit_length()
    assert bits == 31_537_160 and bits <= EXPONENT
    cap = fmpz(1) << bits
    # Invert modulo a power of two by doubling the number of correct low bits.
    inv = fmpz(1)
    width = 1
    while width < bits:
        width = min(bits, 2*width)
        modulus = fmpz(1) << width
        inv = inv*(2-inv*(v%modulus)) % modulus
    packed = (1+u*inv) % cap
    assert (packed-1)*v % cap == u
    raw = int(packed).to_bytes((bits+7)//8, "little")
    assert sha256(raw).hexdigest() == PACKED_SHA
    print("Denominator bits, packed bytes, low word in byte order", v.bit_length(), len(raw), raw[:8].hex())
    return raw


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--rebuild", action="store_true", help="Regenerate both native intervals and check prime totals")
    args = parser.parse_args()
    trial = trial31()
    if args.rebuild:
        replay_native(trial)
        assert tuple(a-b for a, b in zip(prime_stats(UPPER), prime_stats(LOWER))) == STATS
    eligible = current_mask()
    verify(eligible, trial)
    projection(eligible)
