"""Price two public near-square sieve classes and a larger direct flag segment."""

from collections import Counter
from decimal import Decimal as D
from math import ceil, isqrt, log
from pathlib import Path
from random import Random
from statistics import median
from subprocess import run
from sys import argv
from tempfile import TemporaryDirectory

from flint import fmpz

from prime_near_compact_queue import direct_sieve, first, pack, unpack
from prime_near_precision import (
    DAY, PRICES, TICKS, YEAR, Stage, exact_scores, grid, times,
)
from prime_near_wide import RADIX, independent_start


BASE = 2**64
SIZE = 512
TICK_US = D("1e-6")
CLASSES = (1, 7)


def multiplier(seed):
    state = seed
    origin = 0
    for word in range(32):
        state = (state*6364136223846793005+1) % RADIX
        origin = origin*RADIX+(state >> 8 if word == 0 else state)
    return 7*2**2045+3+6*origin


def panel(boundary, residue):
    out = []
    p = boundary+residue
    while len(out) < SIZE:
        if fmpz(p).is_prime():
            out.append(p)
        p += 8
    return out


def benchmark(bits, held):
    seed = 20261219+int(held)
    start = multiplier(seed)
    assert held or start == independent_start()
    source = Path(__file__).with_name("prime_near_wide.c").read_text()
    assert source.count("u64 x = 20261219;") == 1
    source = source.replace("u64 x = 20261219;", f"u64 x = {seed};")
    batches, data = [], []
    for j in (range(4, 12) if held else range(4)):
        boundary = ((17+3*j) if bits == 66 else (65+7*j)) << 60
        for r in CLASSES[::(-1)**j]:
            primes = panel(boundary, r)
            assert BASE < primes[0] < primes[-1] < 2**bits
            batches.append((j, r, primes))
            data.append(f"{SIZE} 1")
            data.extend(f"{p//RADIX} {p%RADIX}" for p in primes)
    with TemporaryDirectory() as folder:
        binary = str(Path(folder)/"timing")
        run(["clang", "-O3", "-std=c11", "-Wall", "-Wextra", "-Werror",
             f"-DSIEVE_RADIX_BITS={bits}", "-x", "c", "-", "-o", binary],
            text=True, input=source, check=True)
        result = run([binary], text=True, input="\n".join(data)+"\n",
                     capture_output=True, check=True)
    output = iter(result.stdout.splitlines())
    rates = {}
    for j, r, primes in batches:
        samples = list(map(D, next(output).split()))
        assert len(samples) == 10
        rates[j, r] = median(samples[1::2])
        for p in primes:
            i, k, product_value = (int(x, 16) for x in next(output).split())
            assert i != k and product_value*2**bits % p == 1
            scale = pow(2, 166094356, p)
            for index in (i, k):
                assert 0 <= index < p
                assert pow((start+6*index)*scale+1, 2, p) == 2
    assert next(output, None) is None
    j_values = sorted({j for j, _ in rates})
    pairs = [(rates[j, 1], rates[j, 7]) for j in j_values]
    print("timing", bits, "held" if held else "train",
          [(float(x), float(y)) for x, y in pairs])
    return [x-y for x, y in pairs]


def price_difference():
    train = [median(benchmark(bits, False))/2 for bits in (66, 68)]
    quantum = D(".025")
    delta = max(D(0), min(D(".375"), min(train)//quantum*quantum))
    print("frozen half-difference us", delta, flush=True)
    rng = Random(203)
    for bits in (66, 68):
        differences = benchmark(bits, True)
        medians = sorted(median(rng.choices(differences, k=8)) for _ in range(4096))
        print("held", bits, "median and central 95%", median(differences),
              medians[102], medians[-103])
    return delta


def segmented(low, high, residue, bases, stats, wrong=False):
    """Reduced ring and direct segment. The old small-offset codec still applies."""
    width, bucket, ring = 128, 8, 256
    start, stop = low//8, high//8
    assert start % width == stop % width == 0
    assert isqrt(high-1) <= (ring-1)*bucket
    queues = [[] for _ in range(ring)]
    direct = {}
    result = bytearray()
    cursor = 0

    def schedule(p, index):
        if index >= stop:
            return
        due, offset = divmod(index, bucket)
        assert tick <= due < tick+ring
        stats["wraps"] += due//ring > tick//ring
        queues[due % ring].append(pack(p, offset))

    for left in range(start, stop, width):
        flags = bytearray([1])*width
        if left == 0 and residue == 1:
            flags[0] = 0
        while cursor < len(bases) and bases[cursor] <= width:
            p = bases[cursor]
            if (p*p-1)//8 >= left+width:
                break
            direct[p] = first(p, residue, start)-left
            cursor += 1
        for p, pos in direct.items():
            while pos < width:
                flags[pos] = 0
                pos += p
            direct[p] = pos-width
        for offset in range(0, width, bucket):
            tick = (left+offset)//bucket
            while cursor < len(bases):
                p = bases[cursor]
                if (p*p-1)//8 >= left+offset+bucket:
                    break
                assert p > width
                index = first(p, residue, start)
                stats["delayed"] += index >= left+offset+bucket
                schedule(p, index)
                cursor += 1
            due = queues[tick % ring]
            while due:
                p, local = unpack(due.pop())
                flags[local if wrong else offset+local] = 0
                stats["visits"] += 1
                stats["later slices"] += offset > 0
                schedule(p, left+offset+local+p)
        result.extend(flags)
    assert not any(queues)
    return result


def check_segments():
    borders = (0, 131072, 393216, 786432, 1048576)
    flags = direct_sieve(borders[-1])
    bases = [p for p in range(3, 1024, 2)
             if all(p % d for d in range(3, isqrt(p)+1, 2))]
    stats = Counter()
    for low, high in zip(borders, borders[1:]):
        for r in CLASSES:
            expected = flags[low+r:high:8]
            assert segmented(low, high, r, bases, stats) == expected
            bad = segmented(low, high, r, bases, Counter(), True)
            stats["wrong"] += sum(x != y for x, y in zip(bad, expected))
            stats["outputs"] += sum(expected)
            stats["positions"] += len(expected)
    assert min(stats[k] for k in ("later slices", "wraps", "delayed", "wrong")) > 0
    print("segments", dict(stats))


def generation():
    base_limit = 14446490412
    count = 657140754
    assert ceil(base_limit/2**16) < 2**18 and base_limit+2**16 < 2**34
    assert 8*(base_limit//30)+7 < 2**32
    for bits in (20, 24, 25):
        length = 2**bits
        assert length**2+8*length < BASE and 2**54 % (8*length) == 0
        lo, hi = bits*.69314, bits*.69315
        top = 33.75*.69315
        n = ceil(length/lo*(1+1.5/lo))
        direct = log(1.782*(hi+.5/hi)/2)+n/2**51
        queued = log(1.782*(top+.5/top)/(1.781*(lo-.5/lo)))+count/2**51
        fixed = 3+5*.12+1.5*direct+8*n/length+10000/2**16
        rate = (fixed+40*queued)/2
        peak = 4223927808+length+8*n
        assert peak < 2**32
        if bits == 20:
            assert rate < 15
        print("flags", bits, "direct primes", n, "visits", direct, queued,
              "ns/odd", rate, "bytes", peak, "queue ns at 15", (30-fixed)/queued)


def upper_per_class(stage):
    t = stage.log_b
    radius = D(".00081") if stage.cutoff == BASE else D(".000214")
    center = 1+1/t+2/t**2+6/t**3
    scale = stage.cutoff/(4*t)
    return scale*(center-radius), scale*(center+radius)


def releases(stages, charge, rank, ns):
    """Each pass is one original width on one class. Release after two passes."""
    base = next(i for i, s in enumerate(stages) if s.cutoff == BASE)
    original = stages[base:]
    result = stages[:base+1]
    lower, _ = upper_per_class(original[0])
    counts = [D(0)]+[upper_per_class(s)[1]-lower for s in original[1:]]
    jobs = []
    for j, (a, b) in enumerate(zip(original, original[1:]), 1):
        width = b.cutoff-a.cutoff
        assert width >= 2**54 and width % 2**23 == 0
        midpoint = (a.cutoff+b.cutoff)//2
        price = PRICES[1 if b.cutoff <= 2**66 else 2]
        for sign in (1, -1):
            cost = float(price+sign*rank*TICK_US)/2+ns*5e-10*log(midpoint)
            jobs.append((midpoint*cost, sign, j))
    jobs.sort()
    progress = {1: 0, -1: 0}
    last = BASE
    for pos, (_, sign, j) in enumerate(jobs, 1):
        assert progress[sign]+1 == j
        progress[sign] = j
        if pos % 2:
            continue
        i, k = progress[1], progress[-1]
        a, b = original[i], original[k]
        if not rank:
            assert i == k
        width = (a.cutoff+b.cutoff)//2-last
        last += width
        assert width >= 2**54
        assert (1e-8+.12*float(PRICES[2]+abs(charge)*TICK_US)/4) < 8e-8
        assert 8e-8*width+4005+width/27e12 < (3+width/27e12)*2200000
        ticks = (a.ticks+b.ticks)//2
        adjustment = charge*TICK_US*(counts[i]-counts[k])
        adjustment += (ns-20)*D("5e-10")*(last-BASE)
        ticks += ceil(adjustment)*TICKS
        # Replace the two log depths by a conservative argument to the old scorer.
        s = (a.log_b*b.log_b).sqrt()-D(".00015")*abs(a.log_b-b.log_b)
        if i == k:
            s = a.log_b
        assert ticks > result[-1].ticks
        result.append(Stage(min(a.cutoff, b.cutoff), s, ticks))
    assert result[-1].cutoff == stages[-1].cutoff and len(result) == len(stages)
    return result


def crossing(stages, ms, reference):
    """Bracket with Decimal products. Reuse the factors for every search day."""
    step, reserve = times(ms)
    lower = (stages[-1].ticks+reserve+step+DAY-1)//DAY
    upper = reference+300000
    assert upper > lower
    days = [lower, upper]
    scores = exact_scores(stages, ms, days)
    assert next(scores)[0] < D(".5") <= next(scores)[0]
    while upper-lower > 1:
        day = (upper+lower)//2
        days.append(day)
        if next(scores)[0] < D(".5"):
            lower = day
        else:
            upper = day
    days.extend((lower, upper))
    before, after = next(scores), next(scores)
    assert before[0] < D(".5") <= after[0]
    print("calendar", ms, upper, f"{upper/365.25:.6f}", "cpu years",
          f"{stages[-1].ticks/YEAR:.6f}", "attempts, final", *after[1:],
          "adjacent", f"{before[0]:.15f}", f"{after[0]:.15f}")
    return upper


def compare(delta):
    assert 0 <= delta <= D(".375")
    stages = grid(1024)
    for ms, endpoint, reference in ((0, 1168, 50775841), (1, 1344, 58204067)):
        fixed = [s for s in stages if s.cutoff <= endpoint*2**57]
        assert releases(fixed, delta, D(0), 20) == fixed
        for name, ranking, ns in (("original", 0, 20), ("ordered", delta, 20),
                                  ("reversed", -delta, 20), ("flags", 0, 15),
                                  ("both", delta, 15)):
            print(name, end=" ")
            revised = releases(fixed, delta, ranking, ns)
            day = crossing(revised, ms, reference)
            if name == "original":
                assert day == reference


if __name__ == "__main__":
    if argv[1:] == ["--timing"]:
        price_difference()
    else:
        check_segments()
        generation()
        compare(D(argv[1]))
