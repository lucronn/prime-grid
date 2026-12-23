"""One binary coefficient per candidate on the modular inverse graph."""

import argparse
from collections import Counter
from hashlib import sha256
from math import comb, factorial, prod
from pathlib import Path
from secrets import randbelow
import subprocess
import sys
from tempfile import TemporaryDirectory

from flint import arb, fmpz

from proth_eta_erasure import (COUNT, EXPONENT, HERE, LE, LIMIT, UPPER, first_tile,
                               selected, trial_support, verified_tile)
from proth_eta_prefix import log_fraction
from proth_eta_smooth import smooth_mask


TAIL_SHA = "37e4302dd49e23f0c67d43f6819e8ea5933b453abe22196ab8496a119ae4d17b"
LIVE_SHA = "00afd2defdd2abaa1b6cadc65de72c13dd4d0f24a998178473a0166b13064674"
NARROW_SHA = "8e78a91a2ee2e8bcb37c7ae0e89ffb7ab39afd47aef96846d984be3b30d48134"
POSITION_SHA = {
    "compact": "c9d0795bf9b0f04049fc62cbd30fe121b4929f311df4c97869cdf7e77d17a3e4",
    "full": "5ab2ba99b8a87f7200d1a7a07233805d9491e3b6e36b0e18e7e480c7b4f04b50",
    "prefix": "1706e591f02b6f245b7d05e1e83b1038cdbe78c2869ce679fdd09680a84da3d0",
}
SIZES = {"compact": 4_506_911, "full": 5_429_606, "prefix": 5_429_606}


def tail_records():
    raw = (HERE/"proth_eta_binary.u32le").read_bytes()
    assert sha256(raw).hexdigest() == TAIL_SHA
    records = list(LE.iter_unpack(raw))
    assert len(records) == 110
    previous = UPPER
    for a, t in records:
        assert previous < a < UPPER+UPPER//32 and fmpz(a).is_prime()
        h = 2+3*t
        assert LIMIT <= t < COUNT and UPPER*h >= 3*LIMIT*a
        assert (1+h*pow(2, EXPONENT, a)) % a == 0
        previous = a
    return records


def binary_mask():
    mask = smooth_mask()
    for a, t in tail_records():
        assert selected(mask, t)
        mask[t//8] ^= 1 << (t % 8)
    assert sha256(mask).hexdigest() == LIVE_SHA
    assert int.from_bytes(mask, "little").bit_count() == SIZES["full"]
    return mask


def leading_bits(precision):
    """The 31-bit prefix rule uses one fewer bit than the state can hold."""
    return 31 if precision == 31 else precision+1


def code(x, depth, precision):
    """Integer log code. Discard low bits before the fixed-point squarings."""
    i = x.bit_length()-1
    top = x >> max(0, i+1-leading_bits(precision))
    return (i << depth)+log_fraction(top, depth, precision)


def query(h, depth, prefix):
    if prefix:
        return (code(h, depth+4, 31)+4)//16
    return code(h, 58, 63) >> (58-depth)


def estimate(k):
    low, high = arb(160)/10**9, arb(162)/10**9
    uplift = (arb(1_612_818+198_531+28_612)/(UPPER-1)).exp()
    assert arb.const_euler().exp()*30*uplift/EXPONENT < high
    mean = high*k
    error = mean**13/factorial(13)
    for j in range(2, 13):
        error += mean**j*comb(j, 2)/(factorial(j)*(UPPER-j-1))
    presence = 1-(1-low)**k-error
    chance = presence-arb(k)/(14*UPPER)
    assert chance > arb("0.51348")
    print("Target count, modeled presence and selection", k, float(presence), float(chance))
    print("Budget per selected bit", (365*86400-1_000-2*2_256_001)/k)


def native_schedule(mask, method):
    with TemporaryDirectory() as directory:
        exe = Path(directory)/"binary"
        subprocess.run(["c++", "-O3", "-Wall", "-Wextra", "-std=c++17",
                        str(HERE/"proth_eta_binary.cpp"), "-o", str(exe)], check=True)
        raw = subprocess.run([exe], input=mask, stdout=subprocess.PIPE, check=True).stdout
    offset = 0
    grids = {}
    for name in ("compact", "full"):
        n = int.from_bytes(raw[offset:offset+4], "little")
        assert n == SIZES[name]
        offset += 4
        selection = raw[offset:offset+COUNT//8]
        offset += COUNT//8
        assert sha256(selection).hexdigest() == (LIVE_SHA if name == "full" else NARROW_SHA)
        assert int.from_bytes(selection, "little").bit_count() == n
        grids[name] = selection, memoryview(raw)[offset:offset+4*n]
        offset += 4*n
    grids["prefix"] = grids["full"][0], memoryview(raw)[offset:]
    for name, (_, positions) in grids.items():
        assert len(positions) == 4*SIZES[name]
        assert sha256(positions).hexdigest() == POSITION_SHA[name]
    return grids[method]


def zero_candidate(selection, values):
    """Return the count of zero bits and one uniformly selected original label."""
    n = int.from_bytes(selection, "little").bit_count()
    if len(values) != (n+7)//8 or int.from_bytes(values, "little").bit_length() > n:
        raise ValueError("expected one low-first bit per selected position and zero padding")
    count = n-int.from_bytes(values, "little").bit_count()
    if not count:
        return 0, None
    rank = randbelow(count)
    offset = 0
    for i, byte in enumerate(selection):
        while byte:
            low = byte & -byte
            if not (values[offset//8] >> (offset % 8) & 1):
                if rank == 0:
                    return count, 8*i+low.bit_length()-1
                rank -= 1
            byte ^= low
            offset += 1
    raise AssertionError("inconsistent zero count")


def small(m, bits, cutoff):
    """Generate the three inverse sums, then check all eligible labels by factorization."""
    w = 1 << m
    stop = 1 << ((m+bits+3)//2)
    support = [(bits, 63, 2), (bits+1, 63, 2), (bits+1, 31, 3)]
    bins = [set() for _ in support]
    inside = 0
    for a in range(cutoff+1, stop, 2):
        b = pow(a, -1, w)
        if b <= cutoff or a*b % 3 != 2 or (b < stop and a % 3 != 1):
            continue
        inside += 1
        for (depth, precision, width), row in zip(support, bins):
            pos = code(a, depth, precision)+code(b, depth, precision)-(m << depth)
            row.symmetric_difference_update(range(pos, pos+width))
    counts = Counter()
    for t in range(1 << bits):
        h = 2+3*t
        n = 1+w*h
        factors = [(int(q), int(e)) for q, e in fmpz(n).factor()]
        if min(q for q, e in factors) <= cutoff:
            continue
        divisors = prod(e+1 for q, e in factors)
        actual = bool(fmpz(n).is_prime())
        expected = (divisors//2-1) % 2
        counts["eligible"] += 1
        counts["prime"] += actual
        if not actual and not expected:
            counts["alias"] += 1
            assert any(e > 1 for q, e in factors)
        for (depth, precision, width), row in zip(support, bins):
            index = query(h, depth, width == 3)
            if depth == bits and ((h > 2 and query(h-3, depth, False) >= index-1)
                                  or query(h+3, depth, False) <= index+1):
                continue
            assert (index in row) == expected, (m, bits, t, depth, precision, expected)
            counts["checks"] += 1
        if actual:
            assert expected == 0 and pow(3, (n-1)//2, n) == n-1
    print("Small depth, bits, inverse edges, comparisons", m, bits, inside, dict(counts))
    return counts


def archived(rebuild):
    trial = trial_support()
    records = sorted(verified_tile(trial)+tail_records())
    if rebuild:
        assert first_tile(trial, full_range=True) == records
    direct = Counter(t for a, t in records)
    assert Counter(direct.values()) == {1: 8_020, 2: 5}
    # For each edge compute the short prefix of b=(1+Wh)/a without building W.
    # No a in this interval has b below the orientation cutoff.
    for precision, width in ((31, 3), (63, 2)):
        parity = set()
        for a, t in records:
            h = 2+3*t
            delta = -((a-1)//h).bit_length()
            bits = leading_bits(precision)
            top_b = (h << (bits-1-delta))//a
            assert top_b.bit_length() == bits
            assert EXPONENT+delta >= (EXPONENT+29)//2
            index = code(a, 27, precision)+(delta << 27)+log_fraction(top_b, 27, precision)
            parity.symmetric_difference_update(range(index, index+width))
        for t, count in direct.items():
            index = query(2+3*t, 27, width == 3)
            assert (index in parity) == (count % 2)
            assert index < 28 << 27
        # Every emitted bit lies within its own window. Check both neighboring labels.
        # A neighbor with two factors can have a zero after cancellation.
        for t in {j for t in direct for j in (t-1, t+1) if 0 <= j < COUNT}:
            assert (query(2+3*t, 27, width == 3) in parity) == (direct[t] % 2)
    print("Real interval pairs, odd and double counts", len(records), 8_020, 5)


def controls():
    # Inputs sharing their first 31 bits must have the same prefix index.
    for x in (2**30, 1_073_743_397, 2**31-1):
        assert code(x << 80, 27, 31) == code(((x+1) << 80)-1, 27, 31)
    assert 2+arb(3)/(8*arb(2).log()) < arb("2.542")
    assert arb(6)*COUNT/((3*COUNT+2)*arb(2).log()) > arb("2.88")
    assert sum(min(2**(k-1), 3*2**(31-k)) for k in range(1, 31))+4 == 163_837
    assert zero_candidate(bytes([0b10010101]), bytes([0b1011])) == (1, 4)
    assert zero_candidate(bytes([0b10010101]), bytes([0b1111])) == (0, None)
    total = Counter()
    for job in ((19, 6, 1024), (27, 6, 1024), (23, 11, 32768), (23, 5, 96)):
        total += small(*job)
    assert total["alias"] > 0
    print("All small checks", dict(total))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--rebuild", action="store_true", help="Regenerate the full first interval")
    parser.add_argument("--method", choices=POSITION_SHA, default="prefix")
    parser.add_argument("--schedule", type=Path, help="Write target coefficient indices, ascending labels")
    parser.add_argument("--values", type=Path, help="Read one packed parity bit per scheduled label")
    parser.add_argument("--grids", action="store_true", help="Recompute and check all coefficient positions")
    args = parser.parse_args()
    controls()
    archived(args.rebuild)
    live = binary_mask()
    for size in sorted(set(SIZES.values())):
        estimate(size)
    if args.grids or args.schedule or args.values:
        if sys.byteorder != "little":
            raise RuntimeError("Use a little-endian host for the native interface")
        chosen, positions = native_schedule(live, args.method)
        if args.schedule:
            with args.schedule.open("xb") as stream:
                stream.write(positions)
        if args.values:
            print("Zero count and uniform proof candidate", zero_candidate(chosen, args.values.read_bytes()))
