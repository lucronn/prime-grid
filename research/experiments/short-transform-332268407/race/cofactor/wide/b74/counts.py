"""Exact counts for the 74-bit P-1 complement, with three GPU block widths.

Run nice -n 18 python3 -B counts.py for a replay. lookup() only reads the
hash-checked ledger. Its two k endpoints are inclusive.
"""
from bisect import bisect_left, bisect_right
from functools import lru_cache
from hashlib import sha256
from itertools import accumulate
import json
from math import gcd, isqrt
from pathlib import Path
import runpy
import sys


HERE = Path(__file__).resolve().parent
LEDGER = HERE / "counts.json"
EXPECTED = "2d3f175a0a6398c16ba8c77db75fd863b9c2b92c38e23de9f16a92d40c2089b8"
P, B1, B2 = 1_000_000_007, 11_000_000, 2_800_010_640
WHEEL = 4620
WIDTHS = (8192, 32768, 65536)
SAMPLE_SIZE = 5_500_000_000
ADDITIVE = ("exception_count", "exception_sum", "positions")
UNITS = [r for r in range(WHEEL) if gcd(r, WHEEL) == 1]


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def interval(low, high):
    """Inclusive k for low <= 2 P k + 1 < high."""
    return (low - 2) // (2*P) + 1, (high - 2) // (2*P)


def excessive_powers(primes, first, last):
    # Only the first prime power greater than B1 matters. The interval
    # stays below B1 squared, so distinct primes give disjoint sets.
    require(last < B1**2, "overlapping prime-power sets")
    powers = []
    direct_count = direct_sum = 0
    for p in primes(isqrt(last)):
        power = p*p
        while power <= B1:
            power *= p
        if power <= last:
            powers.append(power)
            low = (first+power-1)//power
            high = last//power
            count = high-low+1
            direct_count += count
            direct_sum += power*(low+high)*count//2
    powers.sort()
    prefix = list(accumulate(powers, initial=0))

    @lru_cache(maxsize=None)
    def through(x):
        # Combine consecutive prime powers with the same quotient.
        i = count = total = 0
        while i < len(powers) and powers[i] <= x:
            n = x//powers[i]
            end = bisect_right(powers, x//n, i+1)
            count += (end-i)*n
            total += (prefix[end]-prefix[i])*n*(n+1)//2
            i = end
        return count, total

    def between(lo, hi):
        count, total = through(hi)
        earlier, subtotal = through(lo-1)
        return count-earlier, total-subtotal

    require(between(first, last) == (direct_count, direct_sum), "prime-power totals differ")
    return between


@lru_cache(maxsize=None)
def residues(m):
    # P=3 mod 4. The required q=±1 mod 8 is equivalent to m*r=0 or 1 mod 4.
    if m % 4 == 2:
        return ()
    multiplier = 2*P*m % WHEEL
    return tuple(r for r in UNITS if (m*r) % 4 < 2 and gcd(multiplier*r+1, WHEEL) == 1)


def paired(first, last, stride=1):
    max_m = last//(B2+1)
    positions = seen = 0
    blocks = dict.fromkeys(WIDTHS, 0)
    for m in range(1, max_m+1):
        start = max(B2+1, (first+m-1)//m)
        stop = last//m
        classes = residues(m)
        size = len(classes)
        cycles, tail = divmod(stop-start+1, WHEEL)
        left = start % WHEEL
        wrap, right = divmod(left+tail, WHEEL)
        extra = wrap*size + bisect_left(classes, right) - bisect_left(classes, left)
        if stride > 1:
            # Starting at the first actual r makes the extra positions a
            # prefix of the admissible classes in scheduling order. Count
            # multiples of stride in that prefix and in the whole group.
            available = size if cycles else extra
            offset = seen+stride-1
            extra = (offset+extra)//stride - offset//stride
            size = (offset+available)//stride - offset//stride
            seen += available
        positions += cycles*size + extra
        # Each class receives cycles or cycles+1 positions. The difference
        # changes the block count only when cycles is a multiple of width.
        for width in WIDTHS:
            blocks[width] += ((cycles+width-1)//width)*size
            if cycles % width == 0:
                blocks[width] += extra
    return {str(w): n for w, n in blocks.items()}, positions, max_m


def representative_counts(first, last):
    stride = 64
    blocks, positions, max_m = paired(first, last, stride)
    # Replay the original enumeration in ascending (m,r) order. Rotate
    # the wheel at the lower endpoint so residues wrap in the correct order.
    direct = dict.fromkeys(WIDTHS, 0)
    valid = kept = total = 0
    for m in range(1, max_m+1):
        start = max(B2+1, (first+m-1)//m)
        stop = last//m
        turn, left = divmod(start, WHEEL)
        split = bisect_left(UNITS, left)
        for residue in UNITS[split:]+UNITS[:split]:
            r = (turn+(residue < left))*WHEEL + residue
            if r > stop:
                break
            q = 2*P*m*r+1
            if q % 8 not in (1, 7) or gcd(q, WHEEL) != 1:
                continue
            if valid % stride == 0:
                kept += 1
                count = 1+(stop-r)//WHEEL
                total += count
                for width in WIDTHS:
                    direct[width] += (count+width-1)//width
            valid += 1
    require(kept == (valid+stride-1)//stride and total == positions,
            "representative class count differs")
    require(all(direct[w] == blocks[str(w)] for w in WIDTHS), "representative blocks differ")
    return dict(first=first, last=last, stride=stride, valid_classes=valid, kept_classes=kept,
                blocks=blocks, positions=positions, max_m=max_m)


def verify_sample(row):
    # Independent direct enumeration of the classes and of the number of
    # occupied blocks in each. No cyclic-tail formula or residue cache.
    positions = 0
    blocks = dict.fromkeys(WIDTHS, 0)
    for m in range(1, row["max_m"]+1):
        lo = max(B2, (row["first"]-1)//m)
        hi = row["last"]//m
        for r in UNITS:
            q = 2*P*m*r + 1
            if q % 8 not in (1, 7) or gcd(q, WHEEL) != 1:
                continue
            count = (hi-r)//WHEEL - (lo-r)//WHEEL
            positions += count
            for width in WIDTHS:
                blocks[width] += (count+width-1)//width
    require(positions == row["positions"], "direct sample positions differ")
    require(all(blocks[w] == row["blocks"][str(w)] for w in WIDTHS), "direct sample blocks differ")


def calculate():
    control_file = HERE.parents[1] / "b70/controls.py"
    controls = runpy.run_path(str(control_file))
    require([controls[x] for x in ("P", "B1", "B2", "WHEEL", "BLOCK")] ==
            [P, B1, B2, WHEEL, WIDTHS[0]], "different reference schedule")
    prior_file = HERE.parent / "b73/counts.json"
    prior = json.loads(prior_file.read_bytes())
    first, last = interval(1<<73, 1<<74)
    exceptions = excessive_powers(controls["primes_through"], first, last)

    def count(lo, hi):
        require(lo <= hi, "empty interval")
        n, total = exceptions(lo, hi)
        blocks, positions, max_m = paired(lo, hi)
        return dict(first=lo, last=hi, exception_count=n, exception_sum=total,
                    blocks=blocks, positions=positions, max_m=max_m)

    def sample(lo):
        return count(lo, lo+SAMPLE_SIZE-1)

    old = sample(interval(1<<70, 1<<71)[0])
    previous = count(*interval(31<<68, 32<<68))
    for row, reference in ((old, prior["sample"]), (previous, prior["slices"][-1])):
        require(dict(row, blocks=row["blocks"]["8192"]) == reference, "73-bit control differs")
    require(previous["last"]+1 == first, "previous band not contiguous")
    parts = [count(*interval(i<<69, (i+1)<<69)) for i in range(16, 32)]
    samples = [sample(r["first"]) for r in parts]
    verify_sample(old)
    verify_sample(samples[0])
    endpoint = first
    for i, row in enumerate(parts, 16):
        lo, hi = row["first"], row["last"]
        require(lo == endpoint and 2*P*(lo-1)+1 < i<<69 <= 2*P*lo+1 and
                2*P*hi+1 < (i+1)<<69 <= 2*P*(hi+1)+1, "incorrect slice boundaries")
        endpoint = hi+1
    require(endpoint == last+1, "missing final k")
    combined = count(first, last)
    totals = {key: sum(r[key] for r in parts) for key in ADDITIVE}
    require(all(combined[key] == totals[key] for key in ADDITIVE), "whole band differs")
    require(totals["positions"] == 1_548_441_254_084, "73-bit marginal projection differs")
    # Block padding resets at each slice boundary.
    totals["blocks"] = {str(w): sum(r["blocks"][str(w)] for r in parts) for w in WIDTHS}
    return dict(p=P, b1=B1, b2=B2, wheel=WHEEL, widths=list(WIDTHS), sample=old,
                previous=previous, slices=parts, samples=samples, combined=combined, totals=totals,
                representative=representative_counts(first, parts[0]["last"]),
                hashes={"b70/controls.py": sha256(control_file.read_bytes()).hexdigest(),
                        "b73/counts.json": sha256(prior_file.read_bytes()).hexdigest()})


@lru_cache(maxsize=1)
def _ledger():
    raw = LEDGER.read_bytes()
    require(sha256(raw).hexdigest() == EXPECTED, "unverified 74-bit count ledger")
    return json.loads(raw)


@lru_cache(maxsize=1)
def _rows():
    report = _ledger()
    rows = [report["sample"], report["previous"], report["combined"],
            *report["slices"], *report["samples"]]
    return {(r["first"], r["last"], w):
            (r["exception_count"], r["exception_sum"], r["blocks"][str(w)], r["positions"], r["max_m"])
            for r in rows for w in WIDTHS}


def lookup(first, last, width):
    """Return exception count, exact sum of k, blocks, positions and max m, inclusive k."""
    return _rows()[first, last, width]


def representative(width):
    """Blocks, positions and max m for every 64th admissible class of slice zero."""
    row = _ledger()["representative"]
    return row["blocks"][str(width)], row["positions"], row["max_m"]


if __name__ == "__main__":
    require(sys.argv[1:] in ([], ["--record"]), "usage: counts.py [--record]")
    data = calculate()
    if sys.argv[1:]:
        with LEDGER.open("x") as stream:
            json.dump(data, stream, indent=2)
            stream.write("\n")
    require(json.loads(LEDGER.read_bytes()) == data, "ledger replay differs")
    print(sha256(LEDGER.read_bytes()).hexdigest())
    print(data["sample"], data["samples"][0], data["totals"])
    if not sys.argv[1:]:
        require(len(_rows()) == 35*len(WIDTHS), "incomplete count ledger")
        row = data["representative"]
        for width in WIDTHS:
            require(representative(width) == (row["blocks"][str(width)], row["positions"], row["max_m"]),
                    "incorrect representative lookup")
        print(row)
