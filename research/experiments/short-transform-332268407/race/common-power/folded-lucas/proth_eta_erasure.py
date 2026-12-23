"""Replay one full divisor interval and recover its contributions on the trial support."""

import argparse
from array import array
from collections import Counter
from hashlib import sha256
from math import comb, factorial, isqrt
from pathlib import Path
from secrets import randbelow
from struct import pack
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

from flint import arb, fmpz

from proth_eta import COUNT, EXPONENT, HERE, MASK
from proth_eta_band import BAND, LE, RECORD_DIGEST, UPPER, selected
from proth_eta_moments import generator_check, live_mask


PRIME = 469_762_049
WIDTH = 1 << 15
STRIDE = (PRIME-1)//WIDTH
LIMIT = COUNT*32//33
FOUR_LIMIT = COUNT*5//6
SUPPORT = 5_438_811
TARGETS = 5_265_118
BASE = pow(2, EXPONENT, PRIME)
RAW_SHA = "95fa143b2344b7ad5599f8d0793c94efd4bc52bec0aca7d3e6634135b85b03d8"
TILE_SHA = "8ebd52bc3f64321d303694dbf3b1acac93ec96f9da75b12f205c873ee3ef21a0"
LIVE_SHA = "da931cbd984fa01f3f1d0007a5c1f70dd3277138526216af3e9c28a911f9af52"
MOMENTS_SHA = "a3cfa3fe086e908437a2e9252982ef024efc8dabca39c84759691beb5eebaf09"
HISTOGRAM_SHA = "da1ec6f2f2ba529b6fbc1ca990d30cb74ce8087f41e73c9563af28a75fa7496f"
PLAN_SHA = "719749a7d50f992c7e9f3ada5b9ccfce8299df4ec4d4ff1b3184ed55ddca243e"


def trial_support():
    """Keep even the trial survivors excluded later or outside the target prefix."""
    mask = bytearray(MASK.read_bytes())
    raw = BAND.read_bytes()
    assert sha256(raw).hexdigest() == RECORD_DIGEST
    for t, _ in LE.iter_unpack(raw):
        mask[t//8] &= ~(1 << (t % 8))
    assert sha256(mask).hexdigest() == RAW_SHA
    assert int.from_bytes(mask, "little").bit_count() == SUPPORT
    return mask


def first_tile(mask, *, full_range=False):
    """Sieve the first interval, optionally including labels past the rounded cutoff."""
    stop = UPPER + UPPER//32
    # Odd numbers UPPER+1+2i. Start each sieve at the first divisible index.
    sieve = bytearray([1])*((stop-UPPER)//2)
    root = isqrt(stop)
    small = bytearray([1])*(root+1)
    for q in range(3, root+1, 2):
        if not small[q]:
            continue
        small[q*q::2*q] = bytes(len(small[q*q::2*q]))
        start = (-(UPPER+1)*((q+1)//2)) % q
        sieve[start::q] = bytes(len(sieve[start::q]))
    assert sum(sieve) == 1_612_818
    records = []
    before = 0
    i = sieve.find(1)
    while i >= 0:
        a = UPPER+1+2*i
        h = a-pow(2, a-1-EXPONENT, a)
        t, rem = divmod(h, 3)
        if rem == 2 and t < COUNT:
            clipped = UPPER*h < 3*LIMIT*a
            before += int(clipped)
            if (full_range or clipped) and selected(mask, t):
                records.append((a, t))
        i = sieve.find(1, i+1)
    assert before == 97_249
    return records


def verified_tile(mask, rebuild=False):
    raw = (HERE/"proth_eta_erasure.u32le").read_bytes()
    assert sha256(raw).hexdigest() == TILE_SHA
    records = list(LE.iter_unpack(raw))
    assert len(records) == 7_920
    prev = UPPER
    for a, t in records:
        h = 2+3*t
        assert prev < a < UPPER+UPPER//32 and fmpz(a).is_prime()
        assert selected(mask, t) and UPPER*h < 3*LIMIT*a
        assert (1+h*pow(2, EXPONENT, a)) % a == 0
        prev = a
    if rebuild:
        assert first_tile(mask) == records
    return records


def update_mask(records):
    counts = Counter(t for a, t in records)
    assert Counter(counts.values()) == {1: 7_910, 2: 5}
    mask = live_mask()
    newly_removed = [t for t in counts if selected(mask, t)]
    assert len(newly_removed) == 7_886
    assert sum(t < LIMIT for t in newly_removed) == 7_767
    for t in newly_removed:
        mask[t//8] &= ~(1 << (t % 8))
    assert int.from_bytes(mask, "little").bit_count() == 5_429_740
    assert sha256(mask).hexdigest() == LIVE_SHA
    assert (int.from_bytes(mask, "little") & ((1 << LIMIT)-1)).bit_count() == TARGETS
    print("First tile", len(records), "pairs,", len(counts), "distinct,", len(newly_removed), "new")
    print("Remaining", 5_429_740, "target prefix", TARGETS, "mask SHA256", sha256(mask).hexdigest())
    return mask


def current_mask():
    return update_mask(verified_tile(trial_support()))


def forecast(targets=TARGETS):
    generator_check(PRIME, 3)
    assert PRIME < UPPER and COUNT < PRIME and STRIDE == 14_336
    assert 33*LIMIT <= 32*COUNT and 3*COUNT < UPPER
    assert (EXPONENT+28)//30 < PRIME
    assert ((-pow(BASE, -1, PRIME)-2)*pow(3, -1, PRIME)) % PRIME == 9_797_751
    low, high = arb(160)/10**9, arb(162)/10**9
    uplift = (arb(1_612_818+198_531)/(UPPER-1)).exp()
    assert arb.const_euler().exp()*30*uplift/EXPONENT < high
    mean = high*targets
    error = mean**13/factorial(13)
    for j in range(2, 13):
        error += mean**j*comb(j, 2)/(factorial(j)*(UPPER-j-1))
    found = 1-(1-low)**targets-error
    chance = found*(1-arb(targets-1)/(2*PRIME))
    assert chance > arb("0.5")
    fixed = 1_000+2*2_256_001
    assert fixed+arb("4.96")*SUPPORT < 365*86_400
    print("Modeled presence, uniform selection", float(found), float(chance))
    print("Moment reduction, seconds allowed", 69_206_016/SUPPORT, (365*86_400-fixed)/SUPPORT)


def run(exe, mode, mask, data=b""):
    result = subprocess.run([exe, mode], input=mask+data, capture_output=True)
    print(result.stderr.decode().strip(), flush=True)
    result.check_returncode()
    return result.stdout


def schedule(exe, mask):
    info = array("I", run(exe, "--plan", mask))
    sizes, need = info[:WIDTH], info[WIDTH:]
    assert len(sizes) == len(need) == WIDTH
    assert min(sizes) == 117 and max(sizes) == 223
    assert sorted(sizes) == sorted(need) and sum(need) == SUPPORT
    assert sha256(array("H", sizes).tobytes()).hexdigest() == HISTOGRAM_SHA
    assert sha256(array("H", need).tobytes()).hexdigest() == PLAN_SHA
    print("Bucket size range", min(sizes), max(sizes), "moments", sum(need))
    return need


def check_source(exe, mask, records, need):
    # One edge per actual divisor. Weight the first band by one.
    edges = pack("<I", len(records))+b"".join(LE.pack(t, 1) for _, t in records)
    raw = run(exe, "--encode", mask, edges)
    assert len(raw) == 4*SUPPORT
    assert sha256(raw).hexdigest() == MOMENTS_SHA
    print("First-tile moments SHA256", sha256(raw).hexdigest(), flush=True)
    # Re-evaluate selected packed entries without buckets or a transform.
    xs = [(1+BASE*(2+3*t)) % PRIME for _, t in records]
    offset = 0
    checks = 0
    for s in range(max(need)):
        row = [r for r, height in enumerate(need) if height > s]
        if s in (0, 1, 116, 117, 165, 199, 222):
            for i in sorted({0, len(row)//2, len(row)-1}):
                j = s+STRIDE*row[i]
                expected = sum(pow(x, j, PRIME) for x in xs) % PRIME
                start = 4*(offset+i)
                assert int.from_bytes(raw[start:start+4], "little") == expected
                checks += 1
        offset += len(row)
    assert offset == SUPPORT
    result = run(exe, "--recover", mask, raw)
    observed = dict(LE.iter_unpack(result))
    assert len(result) == len(observed)*LE.size
    assert observed == Counter(t for a, t in records)
    print("Direct moments checked", checks, "exact bin comparisons", SUPPORT)


def select(exe, mask, target_mask, path, limit):
    """Decode a complete moment file, then select uniformly among eligible zeros."""
    if path.stat().st_size != 4*SUPPORT:
        raise ValueError("expected exactly 5,438,811 little-endian 32-bit moments")
    result = run(exe, "--recover", mask, path.read_bytes())
    for t, value in LE.iter_unpack(result):
        assert selected(mask, t) and 0 < value < PRIME
        target_mask[t//8] &= ~(1 << (t % 8))
    choice = None
    total = 0
    for i, byte in enumerate(target_mask[:(limit+7)//8]):
        while byte:
            bit = byte & -byte
            t = 8*i+bit.bit_length()-1
            if t < limit:
                total += 1
                if randbelow(total) == 0:
                    choice = t
            byte ^= bit
    print("Zeros among targets", total, "uniform selection for Proth proof", choice)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--rebuild", action="store_true", help="Recompute and compare all first-interval pairs")
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--tile", action="store_true", help="Recover the first interval's real contributions")
    action.add_argument("--moments", type=Path, help="Recover a complete screen from packed moments")
    action.add_argument("--four-moments", type=Path, help="Use the shorter prefix for the four-interval screen")
    args = parser.parse_args()
    if sys.byteorder != "little":
        raise RuntimeError("Use a little-endian host for the packed native interface")
    start = perf_counter()
    mask = trial_support()
    records = verified_tile(mask, args.rebuild)
    targets = update_mask(records)
    limit = FOUR_LIMIT if args.four_moments else LIMIT
    size = (int.from_bytes(targets, "little") & ((1 << limit)-1)).bit_count()
    assert size == (4_524_306 if args.four_moments else TARGETS)
    forecast(size)
    if args.tile or args.moments or args.four_moments:
        with TemporaryDirectory() as folder:
            exe = Path(folder)/"erasure"
            subprocess.run(["c++", "-std=c++17", "-O3", "-Wall", "-Wextra",
                            str(HERE/"proth_eta_erasure.cpp"), "-o", str(exe)], check=True)
            need = schedule(exe, mask)
            if args.tile:
                check_source(exe, mask, records, need)
            else:
                select(exe, mask, targets, args.moments or args.four_moments, limit)
    print("Total replay wall seconds", round(perf_counter()-start, 3))
