"""Exact counts for the paired 73-bit trial-factor schedule and its exceptions.

Run python3 -B counts.py to recalculate. lookup() only reads the checked ledger.
"""
from bisect import bisect_left, bisect_right
from functools import lru_cache
from hashlib import sha256
from itertools import accumulate
import json
from math import gcd, isqrt
from pathlib import Path
import re
import runpy
import sys

HERE = Path(__file__).resolve().parent
LEDGER = HERE/"counts.json"
P, B1, B2 = 1_000_000_007, 11_000_000, 2_800_010_640
WHEEL, WIDTH = 4620, 8192
FIELDS = ("exception_count", "exception_sum", "blocks", "positions", "max_m")
EXPECTED = "f5275159ec2c8f46e769f6c5ad68b5eadebb18b43ddfec4f6ebadc36bfd9e4f0"


def require(test, message):
    if not test:
        raise ValueError(message)


def excessive_powers(primes, last):
    # Below B1^2, no k can be a multiple of excessive powers from two
    # different primes. For each prime only the first power > B1 is needed.
    require(last < B1**2, "overlapping exceptions")
    values = []
    for p in primes(isqrt(last)):
        power = p*p
        while power <= B1:
            power *= p
        if power <= last:
            values.append(power)
    values.sort()
    sums = list(accumulate(values, initial=0))

    @lru_cache(maxsize=None)
    def through(x):
        # Every step s with floor(x/s)=n contributes n terms of sum
        # s*n*(n+1)/2. Group adjacent s with that same quotient.
        i = count = total = 0
        while i < len(values) and values[i] <= x:
            n = x//values[i]
            end = bisect_right(values, x//n, i+1)
            count += n*(end-i)
            total += (sums[end]-sums[i])*n*(n+1)//2
            i = end
        return count, total
    return through


UNITS = [r for r in range(WHEEL) if gcd(r, WHEEL) == 1]


@lru_cache(maxsize=None)
def residues(m):
    # P = 3 mod 4, so 2Pmr+1 = ±1 mod 8 iff mr = 0 or 1 mod 4.
    return [r for r in UNITS if m*r % 4 < 2 and gcd(2*P*m*r+1, WHEEL) == 1]


def paired(lo, hi):
    max_m = hi//(B2+1)
    positions = blocks = 0
    for m in range(1, max_m+1):
        start = max(B2, (lo-1)//m)
        stop = hi//m
        valid = residues(m)
        size = len(valid)
        # The r interval is (start,stop]. Each admissible wheel class
        # occurs t times, with one extra occurrence in the cyclic tail.
        t, tail = divmod(stop-start, WHEEL)
        a = (start+1) % WHEEL
        wraps, b = divmod(a+tail, WHEEL)
        extra = wraps*size + bisect_left(valid,b) - bisect_left(valid,a)
        positions += t*size + extra
        # The extra term requires a new block exactly at multiples of WIDTH.
        blocks += ((t+WIDTH-1)//WIDTH)*size + (extra if t % WIDTH == 0 else 0)
    return blocks, positions, max_m


def calculate():
    control_file = HERE.parents[1]/"b70/controls.py"
    source = Path.home()/"Projects/eff-prime-search/pm1_complement.cpp"
    controls = runpy.run_path(str(control_file))
    require([controls[x] for x in ("P","B1","B2","WHEEL","BLOCK")] == [P,B1,B2,WHEEL,WIDTH],
            "changed schedule")
    interval = controls["interval"]
    get_counts = excessive_powers(controls["primes_through"], interval(1 << 72,1 << 73)[1])

    def calc(lo, hi):
        count, total = get_counts(hi)
        earlier, subtotal = get_counts(lo-1)
        blocks, positions, max_m = paired(lo, hi)
        return dict(first=lo, last=hi, exception_count=count-earlier, exception_sum=total-subtotal,
                    blocks=blocks, positions=positions, max_m=max_m)

    sample_start = interval(1 << 70,1 << 71)[0]
    sample = calc(sample_start, sample_start+5_499_999_999)
    previous = calc(*interval(15 << 68, 16 << 68))
    prior_path = HERE.parent/"cuda/result.json"
    transcript = json.loads(prior_path.read_bytes())["text"]
    timed = re.findall(r"^timed .*?blocks=(\d+) positions=(\d+)", transcript, re.M)
    require(len(timed) == 4 and all((int(b),int(n)) == (sample["blocks"],sample["positions"])
                                   for b,n in timed), "timing sample differs")
    suffix = transcript.split("slice 11\n")[-1]
    for key, value in previous.items():
        if key == "max_m":
            continue
        require(f"{key.removeprefix('exception_')}={value}" in suffix.split(),
                "prior endpoint or count differs: "+key)
    direct = controls["paired"](sample["first"],sample["last"])
    require(all(sample[name] == direct[name] for name in ("blocks","positions","max_m")),
            "direct wheel count differs")

    parts = [calc(*interval(i << 68, (i+1) << 68)) for i in range(16,32)]
    # A resumed run may use the first 5.5 billion indices of any slice.
    samples = [calc(row["first"], row["first"]+5_499_999_999) for row in parts]
    direct = controls["paired"](samples[0]["first"],samples[0]["last"])
    require(all(samples[0][name] == direct[name] for name in ("blocks","positions","max_m")),
            "new timing window differs from direct count")
    for i,row in enumerate(parts,16):
        first, last = row["first"], row["last"]
        require(2*P*(first-1)+1 < i << 68 <= 2*P*first+1 and
                2*P*last+1 < (i+1) << 68 <= 2*P*(last+1)+1, "incorrect k interval")
        require(first == (previous if i == 16 else parts[i-17])["last"]+1, "gap between slices")
    totals = {name:sum(row[name] for row in parts) for name in FIELDS[:-1]}
    # Block padding depends on fragmentation; only positions are additive.
    combined = calc(*interval(1 << 72,1 << 73))
    require(all(combined[name] == totals[name] for name in ("exception_count","exception_sum","positions")),
            "slices do not cover the whole interval")
    return dict(p=P, b1=B1, b2=B2, wheel=WHEEL, width=WIDTH, sample=sample, previous=previous,
                slices=parts, samples=samples, totals=totals, hashes={f.name:sha256(f.read_bytes()).hexdigest()
                                                    for f in (control_file, source, prior_path)})


@lru_cache(maxsize=1)
def _rows():
    raw = LEDGER.read_bytes()
    require(sha256(raw).hexdigest() == EXPECTED, "unverified 73-bit count ledger")
    report = json.loads(raw)
    return {(r["first"],r["last"]):tuple(r[key] for key in FIELDS)
            for r in [report["sample"],report["previous"],*report["slices"],*report["samples"]]}


def lookup(lo, hi):
    """Return (exception_count, exact_sum_k, blocks, positions, max_m), inclusive k."""
    return _rows()[lo,hi]


if __name__ == "__main__":
    require(sys.argv[1:] in ([], ["--record"]), "usage: counts.py [--record]")
    result = calculate()
    if sys.argv[1:]:
        with LEDGER.open("x") as stream:
            json.dump(result, stream, indent=2)
    require(json.loads(LEDGER.read_bytes()) == result, "coverage replay differs")
    print(sha256(LEDGER.read_bytes()).hexdigest())
    print(result["sample"], result["previous"], result["totals"])
    print(result["slices"][0], result["slices"][-1])
    if not sys.argv[1:]:
        require(len(_rows()) == 34, "incomplete count ledger")
