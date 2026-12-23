"""Check the twelve neighbors of every placement, leaving the target untouched."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from time import process_time

from flint import ctx
from gmpy2 import powmod
import numpy as np

from gfn_family_four_even_census import REFERENCE
from gfn_family_four_even_order import load
from gfn_family_four_twist import digits, N
from prime_thirteen_directions import STEP
from structure import primes_through


CUTS = (17, 43, 100, 1_000, 10_000, 100_000, 1_000_000)
ALL = (1 << 13)-1
ROW_BITS = np.arange(13)
POPCOUNT = np.bitwise_count(np.arange(ALL+1, dtype=np.uint16))


def hit_offsets(z, q):
    """Index k = -P / D modulo q. Arrays broadcast over z and primes."""
    residue = z % q
    residue = residue*residue % q
    residue = 4*residue*residue % q
    for _ in range(21):
        residue = residue*residue % q
    inverses = np.array([pow(-STEP, -1, int(p)) for p in np.atleast_1d(q)], dtype=np.uint64)
    return ((residue+1)*inverses) % q


def small_table(q):
    # Both a positive and a negative shift can hit for q = 17, 19 or 23.
    allowed = np.full(q, ALL, dtype=np.uint16)
    for shift in range(1, 13):
        allowed[shift] &= ALL ^ (ALL >> shift)
        allowed[-shift] &= (1 << shift)-1
    return allowed[hit_offsets(np.arange(q, dtype=np.uint64), q)]


def large_batch(z, mask, primes):
    # For q > 24, at most one shift in [-12,12] hits. The closest
    # hits on each side determine every surviving placement of P.
    offsets = hit_offsets(z[:, None], primes)
    assert offsets.min() > 0  # No eligible center divisor in this range.
    right = np.minimum(13, offsets.min(axis=1))
    left = np.minimum(13, (primes-offsets).min(axis=1))
    mask &= (ALL ^ (ALL >> right)).astype(np.uint16)
    mask &= ((1 << left)-1).astype(np.uint16)


def report(cut, z, mask):
    records = np.empty(len(z), dtype=[("z", "<u8"), ("mask", "<u2")])
    records["z"], records["mask"] = z, mask
    assert records.itemsize == 10
    counts = np.bincount(mask, minlength=ALL+1)
    per_row = [int(counts.reshape(-1, 2 << i)[:, 1 << i:].sum()) for i in ROW_BITS]
    assert sum(per_row) == int(POPCOUNT[mask].sum())
    print(cut, "inputs", len(z), "placements", sum(per_row), "by row", per_row,
          "SHA-256", sha256(records).hexdigest(), "CPU", process_time())


def first_strike(z, row, primes):
    base = 4*z**4
    for q in primes:
        p = int(powmod(base, N, q))+1
        for k in range(1-row, 14-row):
            if k and (p+k*STEP) % q == 0:
                assert (p+(k-1)*STEP) % q != 0
                return q, z, row, k
    raise AssertionError("Expected an obstruction")


def run(path):
    assert STEP == 30_030 and N == 1 << 21
    z = load(path, "<u8", REFERENCE[40][2])
    assert len(z) == 4_093_353 and np.all(z[1:] > z[:-1])
    print("Endpoint digits", digits(int(z[0])), digits(int(z[-1])))
    primes = primes_through(CUTS[-1])
    assert all(STEP % p == 0 for p in primes if p < 17)
    assert small_table(17).tolist() == [0b11 << 11] + [0b1111 << 9]*16
    for value in (17, 18):
        r = pow(4*value**4, N, 17)+1
        assert (r+2*r*STEP) % 17 == 0 and (r+(2*r-1)*STEP) % 17 != 0

    mask = np.full(len(z), ALL, dtype=np.uint16)
    start = primes.index(17)
    for cut in CUTS:
        while start < len(primes) and primes[start] <= cut and len(z):
            q = primes[start]
            if q <= 1_000:
                mask &= small_table(q)[z % q]
                start += 1
            else:
                size = max(1, min(512, 262_144//len(z)))
                stop = min(start+size, len(primes))
                while primes[stop-1] > cut:
                    stop -= 1
                large_batch(z, mask, np.array(primes[start:stop], dtype=np.uint64))
                start = stop
            keep = mask != 0
            if not keep.all():
                z, mask = z[keep], mask[keep]
        report(cut, z, mask)
        if cut == 10_000:
            finalists = [(int(x), i+1) for x, bits in zip(z, mask, strict=True)
                         for i in range(13) if bits & (1 << i)]
    assert not len(z) and len(finalists) == 18
    strikes = sorted(first_strike(x, i, primes) for x, i in finalists)
    assert 10_000 < strikes[0][0] <= strikes[-1][0] <= 100_000
    print("First strikes q, z, row, shift", strikes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path)
    with ctx.workprec(192):
        run(parser.parse_args().live)
