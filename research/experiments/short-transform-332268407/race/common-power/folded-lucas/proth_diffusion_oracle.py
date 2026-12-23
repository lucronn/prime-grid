"""Bound even perfectly guided diffusion on the current 26-bit Proth archive."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import ceil
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
from time import process_time

from flint import arb, ctx

from proth_diffusion_cm import EXPONENT, STOP, cm_mask
from proth_diffusion_filter import ELIGIBLE, PROOF, YEAR
from proth_diffusion_floor import BITS, SCALE, histograms

SLOTS = YEAR//PROOF
RATES = (Fraction(3, 20), Fraction(4, 25), Fraction(33, 200), Fraction(1, 5))


def profiles(mask):
    """Reuse the downward-rounded full-cube transform."""
    source = Path(__file__).with_name("proth_diffusion_floor.cpp")
    with TemporaryDirectory() as folder:
        path = Path(folder) / "heat"
        run(["clang++", "-std=c++17", "-O3", str(source), "-o", str(path)], check=True)
        raw = run([str(path), "--profile"], input=mask, stdout=PIPE, check=True).stdout
    tables = {}
    for line in raw.splitlines():
        row = list(map(int, line.split()))
        if len(row) == 4:
            a, b, minimum, witness = row
            counts = {}
            tables[Fraction(a, b)] = minimum, witness, counts
        else:
            heat, neighbors, number = row
            assert minimum <= heat <= SCALE and 0 <= neighbors < SLOTS
            counts[heat, neighbors] = number
    assert tuple(tables) == RATES
    witnesses = sorted({row[1] for row in tables.values()})
    check = dict(zip(witnesses, histograms(mask, witnesses), strict=True))
    for f, (minimum, witness, _) in tables.items():
        exact = SCALE*sum(int(n)*f**i*(1-f)**(BITS-i) for i, n in enumerate(check[witness]))
        assert minimum <= exact < minimum+BITS
    return tables


def as_ball(rational):
    return arb(rational.numerator)/rational.denominator


def expectation(hist, p, chance):
    """A winner first occurs in this mass bin, with smaller bins all empty."""
    total = arb(0)
    previous = arb(1)
    seen = 0
    for level, count in sorted(hist.items()):
        seen += count
        empty = (1-p)**seen
        total += (previous-empty)*chance(level)
        previous = empty
    assert seen == ELIGIBLE
    return total


def estimate(f, minimum, counts, slots):
    ratio = f/(1-f)
    scale = SCALE*(1-f)**BITS
    p = arb.const_euler().exp()*arb(STOP).log()/arb(2).log()/EXPONENT
    original = Counter()
    adjusted = Counter()
    # Remove the excess above distance-two weight for up to twelve neighbors.
    offsets = [ceil(scale*(ratio-ratio**2)*j) for j in range(SLOTS)]
    for (heat, neighbors), number in counts.items():
        original[heat] += number
        adjusted[heat-offsets[neighbors]] += number
    assert min(adjusted)/scale - (slots-1)*ratio**2 > 1
    nonwinner = []
    error = 0
    for j in range(slots):
        remaining = minimum/scale-j*ratio
        if j:
            remaining = min(remaining, min(original)/scale-1-(j-1)*ratio)
        assert remaining > ratio
        # Include centers outside the winner set, even when previously tested.
        cutoff = int(scale*(remaining/ratio+j*ratio**2))
        nonwinner.append((cutoff, as_ball(ratio/remaining)))
        error += 1/(ratio*remaining)
    total_heat = sum((heat+BITS)*number for heat, number in original.items())
    pair_bound = (p*p/2)*as_ball(total_heat/scale-ELIGIBLE)
    scale_ball = as_ball(scale)
    discount = as_ball(ratio**2)

    def attainable(level):
        return 1-(1-scale_ball/(level+BITS))**slots

    def ceiling(level):
        miss = arb(1)
        for j, (cutoff, other) in enumerate(nonwinner):
            chance = 1/(level/scale_ball-j*discount) if level <= cutoff else other
            miss *= 1-chance
        return 1-miss

    lower = expectation(original, p, attainable)
    upper = expectation(adjusted, p, ceiling) + pair_bound*as_ball(error)
    assert lower < upper
    print(slots, lower.str(12), upper.str(12), "pair allowance", float(pair_bound*as_ball(error)))
    return lower, upper


def small_control():
    """Compare to the exact optimal adaptive policy on a three-bit cube."""
    labels = tuple(range(1, 8))
    tested = 0
    for f in RATES:
        ratio = f/(1-f)
        weights = [[ratio**((i ^ t).bit_count()) for t in labels] for i in range(8)]
        all_masses = list(map(sum, weights))
        available = min(all_masses[i] for i in labels)
        # Every eligible label has a neighbor at distance one.
        remainders = [min(all_masses), min(available-1, min(all_masses)-ratio)]
        for count in (1, 2, 3):
            for winners in combinations(range(len(labels)), count):
                @cache
                def policy(remaining, slots):
                    if not slots:
                        return Fraction(0)
                    next_values = {i: 1 if i in winners else policy(remaining-{i}, slots-1)
                                   for i in remaining}
                    return max(sum(row[i]*next_values[i] for i in remaining) /
                               sum(row[i] for i in remaining) for row in weights)
                keep = frozenset(range(len(labels)))
                best = policy(keep, 2)
                masses = {i: sum(weights[labels[i]]) for i in winners}
                lower = 1-(1-1/min(masses.values()))**2
                if count == 1:
                    center = weights[labels[winners[0]]]
                    repeat = sum(w*(1 if i in winners else 1/(sum(center)-w))
                                 for i, w in enumerate(center))/sum(center)
                    assert repeat == best
                overlap = sum(weights[labels[i]][j] for i, j in combinations(winners, 2))
                adjusted = min(masses.values())-ratio+ratio**2
                miss = 1
                error = 0
                for j, remaining in enumerate(remainders):
                    hit = max(1/(adjusted-j*ratio**2), ratio/remaining)
                    assert hit <= 1
                    miss *= 1-hit
                    error += overlap/(ratio*remaining)
                assert lower <= best <= 1-miss+error
                policy.cache_clear()
                tested += 1
    print("Exact small adaptive searches", tested)


def main():
    ctx.threads = 1
    ctx.prec = 100
    assert SLOTS == 13
    started = process_time()
    tables = profiles(cm_mask())
    for f, (minimum, witness, counts) in tables.items():
        print("Rate, minimum, witness, bins", f, minimum, witness, len(counts))
        for slots in (SLOTS-1, SLOTS):
            lower, upper = estimate(f, minimum, counts, slots)
            if f == RATES[0]:
                assert lower > arb("0.52")
            if f == RATES[1] and slots == 12:
                assert upper < arb("0.491")
            if f == RATES[2]:
                assert upper < arb("0.479")
            if f == RATES[3]:
                assert upper < arb("0.251")
    small_control()
    print("Python CPU seconds excluding child processes", round(process_time()-started, 4))


if __name__ == "__main__":
    main()
