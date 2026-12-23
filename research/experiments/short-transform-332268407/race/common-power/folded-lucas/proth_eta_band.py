"""Reuse two archives and verify a two-bit extension on the actual Proth labels."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from math import comb, factorial, isqrt
import os
from pathlib import Path
from random import Random
from struct import Struct
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter

from flint import arb, fmpz, nmod_poly

from proth_eta import (CLEAN, COUNT, EXPONENT, HERE, LIMIT, MASK, mask_check,
                       pentagonal, special_multipliers)
from proth_eta_short import DEMO, draw
from sieve import BASE, prime_stats


BAND = HERE/"proth_eta_band.u32le"
RECORD_DIGEST = "ac553a9e41e7a182ed3a64c3de38350acad470127c62a6681ab4828baf9ab25a"
CLEAN_DIGEST = "002ac81a35b5d5699f95f4c04acdef37f12bbbd18fb3786072f7ef6925b7786b"
UPPER = 1 << 30
REMAINING = 5_438_326
LE = Struct("<II")
NATIVE = Struct("=II")
TAG = 1 << 31


def selected(mask, t):
    return t < COUNT and mask[t//8] & (1 << (t%8))


def transfer(mask):
    """Translate an archived congruence to the new progression without a large power."""
    source = (HERE/"paired_band.u32le").read_bytes()
    expected = json.loads((HERE/"paired_band.json").read_text())["result"]
    assert sha256(source).hexdigest() == expected["certificate_sha256"]
    hits = set()
    by_family = Counter()
    for record, q in LE.iter_unpack(source):
        if q <= LIMIT:
            continue
        if record & TAG:
            j = record ^ TAG
            # The earlier Proth exponent was m-55.
            h = 5**24*(1+6*j)*pow(2, -55, q) % q
        else:
            h = -2*(BASE+6*record) % q
        # Here 0 < 2+3t < q, so the multiplier must match exactly.
        if h % 3 == 2 and selected(mask, h//3):
            hits.add((h//3, q))
            by_family["proth" if record & TAG else "riesel"] += 1
    print("Transferred", by_family, "distinct records", len(hits),
          "distinct labels", len({t for t, q in hits}), flush=True)
    return hits


def extension():
    with TemporaryDirectory() as directory:
        exe = Path(directory)/"extra"
        subprocess.run(["c++", "-std=c++17", "-O3", "-Wall", "-Wextra",
                        str(HERE/"proth_eta.cpp"), "-o", str(exe)], check=True)
        start = perf_counter()
        run = subprocess.run([exe, "--extend"], input=MASK.read_bytes(),
                             capture_output=True, check=True)
        elapsed = perf_counter()-start
    stats = tuple(map(int, run.stderr.split()))
    assert stats == tuple(a-b for a, b in zip(prime_stats(UPPER), prime_stats(LIMIT)))
    print("Sieve primes, sum", stats, "wall seconds", round(elapsed, 3), flush=True)
    return b"".join(LE.pack(t, q) for t, q in NATIVE.iter_unpack(run.stdout))


def exclusion_flags(t, q, seeds):
    """One bit per equation with a nonresidue at q, plus two fixed theta tests."""
    flag = 0
    for i, (p, power) in enumerate(seeds):
        s = fmpz(1+(2+3*t)*power).jacobi(p)
        assert s != 0
        d = -p if s == 1 else -3*p
        if fmpz(d).jacobi(q) == -1:
            flag |= 1 << i
    if q % 4 == 3:
        flag |= 4
    if q % 8 != 1:
        flag |= 8
    return flag


def refined_mask():
    """Recover the clean selection at the 30-bit cutoff from the two verified files."""
    mask = bytearray(MASK.read_bytes())
    data = BAND.read_bytes()
    assert sha256(data).hexdigest() == RECORD_DIGEST
    for t in special_multipliers():
        mask[t//8] &= ~(1 << (t%8))
    for t, _ in LE.iter_unpack(data):
        mask[t//8] &= ~(1 << (t%8))
    assert sha256(mask).hexdigest() == CLEAN_DIGEST
    return mask


def verify(raw, excluded, archived):
    assert sha256(raw).hexdigest() == RECORD_DIGEST
    mask = bytearray(MASK.read_bytes())
    rng = Random(DEMO)
    primes = draw(rng), draw(rng)
    seeds = [(p, pow(2, EXPONENT, p)) for p in primes]
    flags = {}
    previous = LIMIT
    by_bits = Counter()
    by_exclusion = set()
    for t, q in LE.iter_unpack(raw):
        assert previous < q < UPPER and fmpz(q).is_prime()
        assert t < COUNT and (1+pow(2, EXPONENT, q)*(2+3*t)) % q == 0
        assert (1+pow(2, EXPONENT, q*q)*(2+3*t)) % (q*q) != 0
        previous = q
        archived.discard((t, q))
        if selected(mask, t):
            mask[t//8] ^= 1 << (t%8)
            if t in excluded:
                by_exclusion.add(t)
            else:
                by_bits[q.bit_length()] += 1
        else:
            assert t in flags or t in by_exclusion
        if t not in excluded:
            flags[t] = flags.get(t, 0) | exclusion_flags(t, q, seeds)
    assert not archived
    clean_removed = sum(by_bits.values())
    totals = Counter(flags.values())
    assert len(flags) == clean_removed
    zeros = [sum(c for f, c in totals.items() if f & bit) for bit in (1, 2, 3, 4, 8)]
    assert zeros == [197605, 197928, 294013, 197636, 294320]
    assert len(by_exclusion) == 32 and by_exclusion & {502_380, 1_568_424} == {502_380}
    print("Verified records", len(raw)//LE.size, "removed by first factor", by_bits)
    print("Excluded power labels with factors", len(by_exclusion), "odd powers",
          sorted(by_exclusion & {502_380, 1_568_424}))
    print("Zero counts under probe 1, probe 2, either, theta-square, signed theta", zeros)
    for t in excluded:
        mask[t//8] &= ~(1 << (t%8))
    remaining = int.from_bytes(mask, "little").bit_count()
    assert remaining == CLEAN-clean_removed == REMAINING
    assert sha256(mask).hexdigest() == CLEAN_DIGEST
    print("Before and after", CLEAN, remaining, "fraction removed", clean_removed/CLEAN)
    print("SHA-256 of clean mask", sha256(mask).hexdigest())
    return remaining


def coefficient_controls():
    size = 1 << 19
    coefficients = [0]*size
    coefficients[0] = 1
    for j in range(1, isqrt(size-1)+1):
        coefficients[j*j] = 2
    theta = nmod_poly(coefficients, 29)
    squares = theta.mul_low(theta, size)
    cut = size//8
    first = nmod_poly(pentagonal(1, cut), 29)
    signed = first.mul_low(nmod_poly(pentagonal(2, cut), 29), cut)
    primes = ordinary_hits = signed_hits = 0
    for n in range(17, size, 24):
        ordinary = squares[n] == 8
        twisted = int(signed[(n-1)//8]) in (2, 27)
        if fmpz(n).is_prime():
            assert ordinary and twisted
            primes += 1
        elif ordinary or twisted:
            assert any(e > 1 for _, e in fmpz(n).factor())
            ordinary_hits += ordinary
            signed_hits += twisted
    assert (primes, ordinary_hits, signed_hits) == (5434, 351, 800)
    print("Control primes and composite hits", primes, ordinary_hits, signed_hits)


def model(size):
    low, high = arb(160)/10**9, arb(162)/10**9
    assert low < arb.const_euler().exp()*30/(EXPONENT+28)
    assert high > arb.const_euler().exp()*30/EXPONENT
    mean = size*high
    error = mean**13/factorial(13)
    for j in range(2, 13):
        error += mean**j*comb(j, 2)/(factorial(j)*(UPPER-j-1))
    found = 1-(1-low)**size-error
    # Use the previously proved lower bound on the number of 64-bit primes.
    risk = arb(size)*5_272_902/150_740_000_000_000_000
    time = 365*86400-1000-2*2_256_001
    print("Conditional discovery floor before and after alias allowance",
          float(found), float(found-risk))
    print("Seconds available per divisor sum", time/size,
          "setup-inclusive seconds at 4.5 plus both proofs", 4.5*size+1000+2*2_256_001)
    for bits in (28, 30):
        density = arb.const_euler().exp()*bits/(EXPONENT+28)
        tests = int((arb("0.5").log()/(1-density).log()).ceil().unique_fmpz())
        assert (1-density)**tests < arb("0.5") < (1-density)**(tests-1)
        print("Trial depth, direct tests at 50%, projected GPU-years",
              bits, tests, tests*2_256_001/(365*86400))
    # Extra hypotheses for the two deterministic theta screens.
    order = next(k for k in range(1, 29) if pow(2, k, 29) == 1)
    signed = next(k for k in range(1, 29) if pow(2, k, 29) in (1, 28))
    assert (order, signed) == (28, 14)
    square_risk = arb(size)/(7*UPPER)
    for classes, step in ((2, order), (4, signed)):
        rate = (arb(EXPONENT+28)/30).log()/classes
        tail = rate**step/factorial(step)/(1-(rate/(step+1))**step)
        model_floor = found-square_risk-mean*tail
        assert model_floor > arb("0.57709")
        print("Classes, step, squarefree alias estimate, modeled floor",
              classes, step, float(mean*tail), float(model_floor))
    # Even at a hypothetical trillion primes per second the year falls short of 71 bits.
    upper = arb(2)**71
    assert upper/upper.log()-UPPER > 10**12*365*86400


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--rebuild", action="store_true")
    args = parser.parse_args()
    start = perf_counter()
    mask_check()
    exceptions = special_multipliers()
    reused = transfer(MASK.read_bytes())
    data = extension() if args.rebuild else BAND.read_bytes()
    print("Record SHA-256", sha256(data).hexdigest(), flush=True)
    live = verify(data, exceptions, reused)
    coefficient_controls()
    model(live)
    if args.rebuild and not BAND.exists():
        with TemporaryDirectory(dir=HERE) as tmp:
            pending = Path(tmp)/BAND.name
            pending.write_bytes(data)
            os.link(pending, BAND)
    assert data == BAND.read_bytes()
    assert int.from_bytes(refined_mask(), "little").bit_count() == live
    print("Total wall seconds", round(perf_counter()-start, 3))
