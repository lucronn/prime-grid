"""Cross-check the signed-words grid and recover exact factors above 30 bits."""

import argparse
from collections import Counter
from hashlib import sha256
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter
import zlib

from flint import arb, ctx, fmpz

from proth_eta import (CLEAN, COUNT, EXPONENT, HERE, LIMIT, POSSIBLE,
                       special_multipliers, two_hit_comparison)
from proth_eta_band import LE, NATIVE, UPPER, selected
from proth_eta_binary import binary_mask, tail_records
from proth_eta_erasure import trial_support, verified_tile
from sieve import prime_stats

STOP = 1 << 31
FILE = HERE/"proth_eta_band31.u32le"


def generate(trial):
    with TemporaryDirectory() as directory:
        exe = Path(directory)/"sieve"
        subprocess.run(["c++", "-O3", "-std=c++17", "-Wall", "-Wextra",
                        str(HERE/"proth_eta.cpp"), "-o", exe], check=True)
        start = perf_counter()
        run = subprocess.run([exe, "--band31"], input=trial, capture_output=True, check=True)
        elapsed = perf_counter()-start
    stats = tuple(map(int, run.stderr.split()))
    assert stats == tuple(a-b for a, b in zip(prime_stats(STOP), prime_stats(UPPER)))
    print("Prime count, sum, elapsed seconds", stats, round(elapsed, 3))
    return b"".join(LE.pack(t, q) for t, q in NATIVE.iter_unpack(run.stdout))


DIGEST = "96fcf9418ff6b61d89be68f4c4ee4952b04f109f0fcd45c2ef1f5594bf83cabc"
LIVE = 5_262_516
OTHER = POSSIBLE-CLEAN-(517-473)  # Remove resolved special cases with verified even parity.
LIVE_SHA = "8d8d99e6d5d53bbb9feead867c96cdb60accfdcbc2996058ed4dd8511e9413f8"


def current_mask():
    """Apply the archived verified records to the preceding selection mask."""
    raw = FILE.read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    mask = binary_mask()
    for t, _ in LE.iter_unpack(raw):
        mask[t//8] &= ~(1 << (t % 8))
    assert sha256(mask).hexdigest() == LIVE_SHA
    return mask


@ctx.workprec(100)
def selection_model():
    low, high = arb(165)/10**9, arb(167)/10**9
    estimate = arb.const_euler().exp()*31/EXPONENT
    assert low < estimate and estimate*(arb(28_612)/(STOP-1)).exp() < high
    independent, error = two_hit_comparison(LIVE, OTHER, low, high)
    risk = arb(LIVE)/(7*STOP)+arb(OTHER)/(7*LIMIT)
    chance = independent-error-risk
    assert chance > arb("0.5062")
    print("Updated model independent, joint loss, square allowance, floor",
          float(independent), float(error), float(risk), float(chance))


def archive_check(trial, found):
    """Map the first 28 rows of the prior T4 result back to the label domain."""
    source = HERE.parents[1]/"signed-words"/"sieve.zlib"
    packed = source.read_bytes()
    assert sha256(packed).hexdigest() == "b60aa453432958c184c801675cbe1cfcfeaf4f53ffc4cd1c07047f740a6d345f"
    data = zlib.decompress(packed)
    width = 8192
    length = 16384*width//8
    assert len(data) == 2*length+8*width
    matches = overlap = first_row = 0
    for shift in range(28):
        for col in range(width//2, width):
            h = (2*col+1-width) << shift
            t, rem = divmod(h, 3)
            if rem != 2 or not selected(trial, t):
                continue
            pos = shift*width+col
            surviving = (data[pos//8]^data[length+pos//8]) >> (pos % 8) & 1
            assert surviving == (t not in found)
            overlap += 1
            if not surviving:
                matches += 1
                if shift == 0:
                    offset = len(data)-4*(width-col)
                    minimum = int.from_bytes(data[offset:offset+4], "little")
                    assert found[t] == minimum
                    first_row += 1
    assert (overlap, matches, first_row) == (1_853, 52, 5)
    print("Signed grid overlap, confirmed marks, exact minima", overlap, matches, first_row)


def verify(trial, raw):
    """Verify factors at full exponent and prove even parity for all exclusions."""
    known = {(t, q) for q, t in verified_tile(trial)+tail_records()}
    special = special_multipliers()
    mask = binary_mask()
    previous = UPPER
    first = {}
    multiples = Counter()
    witnesses = []
    squares = [(p, pow(2, EXPONENT, p), {i*i % p for i in range(p)})
               for p in range(5, 314) if fmpz(p).is_prime()]
    for t, q in LE.iter_unpack(raw):
        assert previous < q < STOP and selected(trial, t) and fmpz(q).is_prime()
        h = 2+3*t
        quotient = (1+h*pow(2, EXPONENT, q*q)) % (q*q)
        assert quotient and quotient % q == 0
        if q % 24 == 17:
            witnesses.append(next(p for p, w, sq in squares if q*(1+h*w) % p not in sq))
        first.setdefault(t, q)
        multiples[t] += 1
        known.discard((t, q))
        previous = q
    assert not known
    archive_check(trial, first)
    new = sum(bool(selected(mask, t)) for t in first)
    resolved = special.intersection(first)
    algebraic = {1_568_424, 47_601_666}
    trial_special = {t for t in special if selected(trial, t)}
    assert len(trial_special) == 485 and algebraic <= trial_special
    assert algebraic.isdisjoint(first)
    for t in first:
        mask[t//8] &= ~(1 << (t % 8))
    live = int.from_bytes(mask, "little").bit_count()
    outside = len(trial_special-resolved-algebraic)
    trial_left = int.from_bytes(trial, "little").bit_count()-len(first)
    additional = trial_left-live-outside-len(algebraic)
    assert (trial_left, additional) == (5_263_001, 10)
    assert (new, len(resolved), outside, live) == (167_090, 10, 473, LIVE)
    assert OTHER == POSSIBLE-CLEAN-(len(special)-outside) == 563_286
    assert Counter(multiples.values()) == {1: 172_986, 2: 2_799, 3: 25}
    assert (len(witnesses), max(witnesses)) == (22_465, 59)
    assert sha256(mask).hexdigest() == LIVE_SHA
    print("Witnesses, distinct labels, multiplicities", len(raw)//8, len(first), Counter(multiples.values()))
    print("Quadratic nonresidue records and largest witness", len(witnesses), max(witnesses))
    print("Additional exclusions from eligible and special", new, len(resolved))
    print("Proven, special, live, digest", COUNT-live-outside, outside, live, sha256(mask).hexdigest())
    return mask


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--rebuild", action="store_true", help="Recompute all 31-bit prime factors")
    args = parser.parse_args()
    trial = trial_support()
    raw = FILE.read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    if args.rebuild:
        assert generate(trial) == raw
    verify(trial, raw)
    selection_model()
