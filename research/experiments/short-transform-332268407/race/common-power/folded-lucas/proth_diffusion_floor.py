"""Bound final bit diffusion on the full 26-bit Proth archive, including retries."""

from fractions import Fraction
from math import exp, log2
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
from time import process_time

from proth_diffusion_model import ctx, np
from proth_diffusion_cm import EXPONENT, STOP, cm_mask
from proth_diffusion_filter import ELIGIBLE, PROOF, YEAR


BITS = 26
SCALE = 65535
RATES = [(1, 4), (2, 9), (1, 5)]


def lower_bounds(mask):
    """Compile into a temporary directory and stream the verified support."""
    with TemporaryDirectory() as folder:
        path = Path(folder) / "heat"
        source = Path(__file__).with_suffix(".cpp")
        run(["clang++", "-std=c++17", "-O3", str(source), "-o", str(path)], check=True)
        result = run([str(path)], input=mask, stdout=PIPE, check=True)
    rows = [tuple(map(int, line.split())) for line in result.stdout.splitlines()]
    assert [(a, b) for a, b, _, _ in rows] == RATES
    return rows


def histograms(mask, centers):
    """Independent exact distance counts at the reported centers."""
    packed = np.frombuffer(mask, dtype=np.uint8)
    rows = np.zeros((len(centers), BITS+1), dtype=np.int64)
    step = 1 << 16
    for start in range(0, len(packed), step):
        chunk = np.unpackbits(packed[start:start+step], bitorder="little")
        labels = 8*start + np.flatnonzero(chunk)
        for i, center in enumerate(centers):
            rows[i] += np.bincount(np.bitwise_count(labels ^ center), minlength=BITS+1)
    assert np.all(rows.sum(axis=1) == ELIGIBLE)
    return rows


def hit_bound(mass, ratio, slots):
    miss = Fraction(1)
    for j in range(slots):
        miss *= 1-1/(mass-j*ratio)
    return 1-miss


def tiny_control():
    """Solve an adaptive two-proposal search by maximizing over every center."""
    labels = [x for x in range(32) if x % 7]
    for a, b in RATES:
        ratio = Fraction(a, b-a)
        weights = [[ratio**((x ^ t).bit_count()) for t in labels] for x in range(32)]
        totals = list(map(sum, weights))
        limit = hit_bound(min(totals[x] for x in labels), ratio, 2)
        assert limit < 1
        optimal = []
        for i in range(len(labels)):
            # Conditional second hit, allowing a different center for every miss.
            second = [max(w[i]/(total-w[j]) for w, total in zip(weights, totals))
                      for j in range(len(labels))]
            second[i] = 1
            best = max(sum(v*p for v, p in zip(w, second))/total
                       for w, total in zip(weights, totals))
            assert best <= limit
            optimal.append(best)
        print("Tiny rate, best two tries, ceiling", a, b, float(max(optimal)), float(limit))


def check():
    tiny_control()
    mask = cm_mask()
    assert len(mask)*8 == 1 << BITS
    results = lower_bounds(mask)
    centers = [center for _, _, _, center in results]
    sample = histograms(mask, centers)
    p = exp(0.5772156649015329)*log2(STOP)/EXPONENT
    tests = YEAR//PROOF
    assert tests == 13
    print("Modeled p, annual trials including replay slots", p, tests)
    for (a, b, minimum, center), counts in zip(results, sample, strict=True):
        exact = sum(int(n)*(b-a)**(BITS-d)*a**d for d, n in enumerate(counts))
        heat = Fraction(SCALE*exact, b**BITS)
        assert 0 < minimum <= heat < minimum+BITS
        ratio = Fraction(a, b-a)
        lower_mass = Fraction(minimum*b**BITS, SCALE*(b-a)**BITS)
        assert lower_mass > 1+(tests-1)*ratio
        print("Rate, minimum, witness, exact scaled heat", a, b, minimum, center, float(heat))
        print("First lift ceiling", float(ELIGIBLE/lower_mass))
        for slots in (tests-1, tests):
            ceiling = hit_bound(lower_mass, ratio, slots)
            assert ceiling < Fraction(1, 2)
            print("Attempts, single winner ceiling, modeled upper bound",
                  slots, float(ceiling), float(ceiling)*ELIGIBLE*p)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    check()
    print("Python CPU seconds excluding child processes", process_time()-start)
