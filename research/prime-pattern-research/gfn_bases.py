"""Direct supply census, proof-path controls and cost of the fixed-shift GFN family."""

from argparse import ArgumentParser
from decimal import Decimal as D, localcontext
from hashlib import sha256
import gzip
import json
from math import gcd, log, prod, sqrt
from pathlib import Path
from random import Random
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
from flint import fmpz
from gmpy2 import mpz

from mersenne_guarded_replay import RACE, digest
from structure import progression_primes


ARCHIVE = RACE / "quartets"
NORMAL = ARCHIVE / "normalized"
DEEP = NORMAL / "deep"
SOURCE = Path(__file__).resolve()
L = 1 << 22
SHIFT = 53
SAMPLE = 8192
SEED = 20261220744
LOW = 77_137_919
HIGH = 90_999_997
# Reuse the stored directed rounding, original fixed list and host mirrors.
sys.path[:0] = [str(NORMAL), str(ARCHIVE/"next-carry")]
import screen
import validate as carry
from family import digits, limits


def sieve(binary, bases, primes, bits):
    rows = [f"{LOW} {HIGH} {bits} {len(bases)}"]
    if bits > 32:
        rows.extend(map(str, bases))
    rows.extend(map(str, primes))
    result = subprocess.run([binary], input="\n".join(rows).encode(),
                            stdout=subprocess.PIPE, timeout=45, check=True)
    records = np.frombuffer(result.stdout, dtype=np.uint32)
    assert len(records) == len(bases)
    allowed = set(primes)
    for index in np.flatnonzero(records):
        p = 1 + 2*L*int(records[index])
        assert p in allowed and pow(int(bases[index]) << SHIFT, L, p) == p-1
    print("depth", bits, "checked exclusions", np.count_nonzero(records),
          "first strike digest", sha256(records.tobytes()).hexdigest())
    return records


def check_overlap(bases, records):
    _, rows = screen.fixed()
    raw = gzip.decompress((NORMAL/"fixed.u32le.gz").read_bytes())
    assert sha256(raw).hexdigest() == "46f4924e9e5fee285ea1d3271beeb90daa3f54c77389e94bb90e1b0ddfbc1b70"
    old = np.frombuffer(raw, dtype="<u4")
    values = [row[0] for row in rows]
    indices = np.searchsorted(bases, values)
    assert np.array_equal(bases[indices], values)
    assert np.array_equal(records[indices], np.where(old < 1 << 9, old, 0))
    print("old rows matched", len(indices), "prior survivors through 44", sum(old == 0))


def supply():
    bases = np.arange(LOW, HIGH+1, 2, dtype=np.uint32)
    bases = bases[bases % 3 != 0]
    assert len(bases) == 4_620_694 and int(bases.sum()) == 388_456_929_816_852
    primes = progression_primes(2*L, 1 << 40)
    shallow = [p for p in primes if p < 1 << 32]
    deep = [p for p in primes if p > 1 << 32]
    assert len(shallow) == 44 and len(primes) == 9748
    assert all(fmpz(p).is_prime() for p in primes)
    with TemporaryDirectory() as folder:
        binary = Path(folder)/"census"
        subprocess.run(["clang++", "-std=c++17", "-O3", "-isystem", "/opt/homebrew/include",
                        str(SOURCE.with_suffix(".cpp")), "-o", binary], check=True, timeout=25)
        records = sieve(binary, bases, shallow, 32)
        for bits, number, total in ((30, 4_272_053, 359_146_122_950_455),
                                    (32, 4_025_755, 338_440_975_065_647)):
            live = bases[(records == 0) | (records >= 1 << (bits-23))]
            assert len(live) == number and int(live.sum()) == total
            print("census", bits, len(live), int(live.sum()))
        check_overlap(bases, records)
        sample = live[Random(SEED).sample(range(len(live)), SAMPLE)]
        print("sample", sha256(sample.tobytes()).hexdigest())
        marks = sieve(binary, sample, deep, 40)
    # Check negatives as well as the positive divisibility witnesses.
    for d, mark in zip(sample[:32], marks[:32], strict=True):
        first = next((p >> 23 for p in deep if pow(int(d) << SHIFT, L, p) == p-1), 0)
        assert first == mark
    for bits in (36, 40):
        actual = int(np.sum((marks == 0) | (marks >= 1 << (bits-23))))
        local = prod(1 - L/p for p in deep if p < 1 << bits)
        fraction = actual/SAMPLE
        # Simultaneous 95% two-sided Hoeffding bounds for two sampling depths.
        radius = sqrt(log(80)/(2*SAMPLE))
        print("sample through", bits, "live", actual, "fraction", fraction,
              "local", local, "depth ratio", 32/bits,
              "simultaneous limits", fraction-radius, fraction+radius,
              "passes", fraction >= .9*32/bits)
        assert fraction >= .9*32/bits
    return len(live)


def verify_carries(inputs):
    """Replay the archived regular, folded and lazy carry code on the CPU."""
    for header in ("quartet_radix.h", "quartet_carry.cuh", "quartet_lazy_carry.cuh"):
        assert (carry.HERE/header).read_bytes() == (carry.PROJECT/header).read_bytes()
    for value in inputs:
        check = carry.analyze(value)
        print("D", value, "lazy/reference fractions", check["lazy_fraction"], check["reference_fraction"])
    with patch.object(carry, "INPUTS", inputs):
        source = carry.host_code()
    with TemporaryDirectory() as folder:
        binary = Path(folder)/"controls"
        subprocess.run(["clang++", "-std=c++17", "-O1", "-isystem", "/opt/homebrew/include",
                        "-L/opt/homebrew/lib", "-x", "c++", "-", "-lgmpxx", "-lgmp", "-o", binary],
                       input=source, text=True, check=True, timeout=30)
        lines = subprocess.check_output([binary], text=True, timeout=20).splitlines()
    assert len(lines) == len(inputs)*9
    splits = residues = 0
    for i in range(0, len(lines), 3):
        for scalar, line in zip((1, 3), lines[i+1:i+3], strict=True):
            stats = {k:int(v) for k, v in re.findall(r"(\w+)=(\d+)", line)}
            assert line.startswith("PASS") and stats["multiplier"] == scalar
            assert stats["digits"] == carry.COUNT and stats["splits"] == carry.COUNT+2
            assert stats["residues"] == 6*carry.COUNT
            splits += stats["splits"]
            residues += stats["residues"]
    print("host splits and field residues", splits, residues)


def mixed_stream(d, length):
    """MSB-first odd exponent. Skip the leading one, then append shift*length-1 zero bits."""
    odd = mpz(d)**length
    bits = odd.bit_length()
    return bits, odd.to_bytes((bits+7)//8, "big")


def schedules():
    spec = limits()
    assert spec["D_min"] == LOW-2 and spec["D_max"] == HIGH+2
    assert (LOW-2)%3 == (HIGH+2)%3 == 0
    targets = (LOW, 77_137_957, 82_375_531, HIGH)
    verify_carries(targets)
    for d in targets:
        b = d << SHIFT
        assert gcd(d, 6) == 1 and d < 1 << SHIFT
        row = screen.prefixes.case(dict(rank="extended", B=b, digits=digits(b)))
        bits, data = mixed_stream(d, L)
        assert row["mixed"] == bits-1 and row["plain"] == SHIFT*L-1
        assert row["modulus_bits"] == digits(b, 2) == row["steps"]+2
        padding = 8*len(data)-bits
        high = int.from_bytes(data[:129]) >> (8-padding)
        assert high == int(row["exponent_head_1024"], 16)
        for p in (1_000_000_007, 1_000_000_009, (1 << 61)-1):
            assert mpz.from_bytes(data, "big") % p == pow(d, L, p)
        assert int.from_bytes(data[-16:]) == pow(d, L, 1 << 128)
        print("schedule", d, row["digits"], row["modulus_bits"], row["mixed"], row["plain"],
              row["first_reduction"]["step"], sha256(data).hexdigest())
    return row["modulus_bits"]


def small_certificates():
    tests = positives = 0
    for power in (2, 3, 4):
        length = 1 << power
        for d in range(5, 256, 2):
            if d % 3 == 0:
                continue
            shift = 8
            n = (d << shift)**length + 1
            bits, data = mixed_stream(d, length)
            value = 3
            for j in range(8*len(data)-bits+1, 8*len(data)):
                bit = (data[j//8] >> (7-j%8)) & 1
                value = value*value*(3 if bit else 1) % n
            for _ in range(shift*length-1):
                value = value*value % n
            positive = value == n-1
            assert positive == bool(fmpz(n).is_prime())
            assert value == pow(3, (n-1)//2, n)
            tests += 1
            positives += positive
    print("toy certificates and positives", tests, positives)


def archived_rates():
    assert digest(DEEP/"result.json") == "c8037a46429ba899138d0e4f4e3d63fe1a12b8dd8f5605917a99997e42346464"
    assert digest(DEEP/"summary.json") == "6a40503b7856bcb1d6b6ee6ba0a94f90293a75bd9d2963fd3e711fcbc81b54b4"
    summary = json.loads((DEEP/"summary.json").read_bytes(), parse_float=D)
    result = json.loads((DEEP/"result.json").read_bytes())
    proof = result["report"]["proof"]
    lines = proof["log"].splitlines()
    assert lines[0].startswith("SCHEDULE 77137957 ")
    assert "PASS GMP" in lines
    assert all(f"PASS agreement {s}" in lines for s in (27, 28, 92, 412, 796))
    for name in ("quartet_radix.h", "quartet_lazy_carry.cuh", "quartet_carry.cuh"):
        assert digest(carry.PROJECT/name) == proof["source"][name]
    rates = {}
    for col, name in enumerate(("paired", "compact3", "compact2"), start=2):
        maxima = []
        for mode in ("mixed", "plain"):
            samples = [D(line.split()[col]) for line in lines if line.startswith(mode.upper()+" ")]
            assert len(samples) == 6
            mean = sum(samples)/6
            assert abs(mean-summary["modes"][name][mode+"_ms"]) < D("1e-12")
            maxima.append(max(samples)/1000)
        rates[name] = maxima
    return rates


QUOTA = 1_330_000
FLOOR = D(".500087571661")
DEBIT = D(".0020021")
SURVIVORS32 = 4_025_755
RAW = 4_620_694
YEAR = 31_557_600
BASELINES = (D("189180.39"), D("205406.41"))


def score(height, n, *, mean_factor=D(".90"), variance=100, odds=D(1), credit=D(1)):
    mean = mean_factor*SURVIVORS32*32/61
    if mean <= n:
        raise ValueError("Cantelli threshold must lie below the assumed mean")
    loss = variance*mean/(variance*mean + (mean-n)**2)
    probability = D("1.781072417990198")*61*odds/height
    net = 1 - (1-D(".2366")*credit)*(1-probability)**n - loss - 2*DEBIT
    return net, loss


def pricing(height):
    import prime_norm_window_wheel_quarticportfolio as inventory

    count, squares, rates = inventory.inventory()
    assert count == 727_173 and height == 333_192_839
    span = (inventory.mersenne.NINE+1023)//1024
    gpu = (D("1.01")*squares+count*(span+10+96*1033))*max(rates[:2])+count*4624
    replay = (span+40+7680)*D(".7898870832577813")+11*D("196.405")
    assert replay < 332_192_807*min(rates[:2])
    fixed = gpu+replay+100*YEAR+RAW*60
    reference = D("1.10")*32*86400+4624
    plain = SHIFT*L-1
    mixed = height-2-plain
    speeds = archived_rates()
    m, p = speeds["paired"]
    work = mixed*m+plain*p
    cost = D("1.10")*work+4624
    total = fixed+41*reference+QUOTA*cost
    print("M9 years, last CPU seconds, full GFN seconds", gpu/YEAR, replay, work)
    print("serial CPU years", (total+(count-1)*replay)/YEAR)
    score0, loss = score(height, QUOTA)
    assert score0 >= FLOOR
    print("quota", QUOTA, "shortage", loss, "score", score0, "years", total/YEAR)
    for base in BASELINES:
        ratio = total/(YEAR*base)
        ceiling = (base*YEAR-fixed-41*reference-4624*QUOTA)/(QUOTA*work)-1
        print("baseline", base, "saving %", 100*(1-ratio), "speedup", 1/ratio, "overhead limit", ceiling)
    assert total/YEAR < min(BASELINES)
    for name, (t1, t2) in speeds.items():
        other = mixed*t1+plain*t2
        print("peak rates, years", name, t1, t2, (total+QUOTA*D("1.1")*(other-work))/YEAR)
    for description, difference in (
        ("20% overhead", QUOTA*work/10),
        ("20% slower plus 10% overhead", QUOTA*work*D(".22")),
        ("one hour per raw screen", RAW*(3600-60)),
        ("extra replay every GFN at primary price", QUOTA*cost),
        ("extra replay every GFN at wide price", QUOTA*reference),
    ):
        print(description, (total+difference)/YEAR)
    for stress in (dict(mean_factor=D(".80")), dict(variance=200), dict(odds=D(".99")),
                   dict(odds=D(".99"), credit=D(".99"))):
        print("sensitivity", stress, score(height, QUOTA, **stress)[0])
    for multiplier in (D(1), D(".99"), D(".94"), D(".90")):
        lo, hi = 0, 1_600_000
        def joint(n):
            return score(height, n, odds=multiplier, credit=multiplier)[0]
        assert joint(hi) >= FLOOR
        while hi-lo > 1:
            mid = (lo+hi)//2
            if joint(mid) >= FLOOR:
                hi = mid
            else:
                lo = mid
        assert joint(lo) < FLOOR <= joint(hi)
        print("both rates", multiplier, "enough slots", hi, "years", (total+(hi-QUOTA)*cost)/YEAR)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--census", action="store_true", help="rebuild the 32-bit and sampled 40-bit sieves")
    args = parser.parse_args()
    if args.census:
        assert supply() == SURVIVORS32
    small_certificates()
    with localcontext() as context:
        context.prec = 40
        pricing(schedules())
