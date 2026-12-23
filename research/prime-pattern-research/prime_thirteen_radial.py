"""Find every second line of thirteen through a term of the first at bounded step."""

from collections import Counter
from math import isqrt, log, prod
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np
from flint import ctx, fmpz
from gmpy2 import is_prime

from prime_line_13 import GAP, START
from prime_thirteen_records import trial_table
from structure import primes_through

TERMS = range(13)
ANCHORS = tuple(START+i*GAP for i in TERMS)
LIMIT = 10**10
CUTOFF = 719
HITS = [(12_115_757_431, 7), (14_824_089_497, 7)]


def interior():
    """Explicitly cover a shared prime at any position after the first."""
    # If the step is <= 13, every term exceeds 13 and the step must
    # be a multiple of 30030. Otherwise any exceptional prime <= 13
    # dividing a term must be the first term itself. It repeats unless
    # it is 13, and the latter case is impossible modulo 7.
    assert min(ANCHORS)-12*13 > 13 and GAP == prod(primes_through(13))
    assert all(a % 7 != 13 % 7 for a in ANCHORS)
    checked = 0
    matches = set()
    for a in ANCHORS:
        for position in range(1, 13):
            for k in range(1, (a-2)//(position*GAP)+1):
                first = a-position*k*GAP
                checked += 1
                row = [first+j*k*GAP for j in TERMS]
                passed = all(fmpz(n).is_prime() for n in row)
                assert passed == all(is_prime(n) for n in reversed(row))
                if passed:
                    matches.add((first, k))
    assert matches == {(START, 1)}
    assert [a for a in ANCHORS if all(is_prime(a+j*GAP) for j in TERMS)] == [START]
    print("Interior/last placements, distinct hits", checked, matches)


def heuristic():
    """Truncate the singular series and use Simpson integration on a log scale."""
    cap = 10**6
    constants = (GAP/5760)**12 * prod(
        (1-12/q)/(1-1/q)**12 for q in primes_through(cap) if q > 13)
    # Above cap the generic log correction is bounded by 66/[q(q-12)].
    # Multiply by (a-1)/(a-12) to correct the exceptional prime q=a.
    print("Series through", cap, constants, "bound on missing log adjustment", 66/(cap-12))
    def integrate(panels, end):
        lo, hi = log(12.5), log(end+.5)
        x = np.exp(np.linspace(lo, hi, panels+1))
        weights = np.ones(panels+1)
        weights[1:-1:2] = 4
        weights[2:-1:2] = 2
        total = 0.
        for a in ANCHORS:
            denominator = prod(np.log(a+j*GAP*x) for j in range(1, 13))
            total += np.dot(weights, x/denominator)*(a-1)/(a-12)
        return total * constants * (hi-lo)/(3*panels)

    for k in (10**8, 10**9, LIMIT):
        estimate = integrate(1600, k)
        assert abs(estimate-integrate(800, k)) < 1e-7
        print("Expected through", k, round(estimate, 5))


def build(tmp, name):
    binary = Path(tmp)/name
    source = Path(__file__).with_name(name+".cpp")
    run(["clang++", "-O3", "-Wall", "-Wextra", "-Werror", "-std=c++17",
         source, "-o", binary], check=True, timeout=30)
    return binary


def sieved(binary, index, lower, bound):
    data = run([binary, str(bound), str(index), str(lower)], stdout=PIPE, check=True, timeout=30)
    values = np.sort(np.frombuffer(data.stdout, dtype="<u8"))
    assert np.all((lower <= values) & (values <= bound))
    assert np.all(values[1:] > values[:-1])
    return values


def check_sieves(binaries):
    # The first case must also pass k=1, the entire original line.
    for binary in binaries:
        assert list(sieved(binary, 0, 1, 1)) == [1]
    size = 200_000
    for i, a in enumerate(ANCHORS):
        lower = (i % 5)*LIMIT + 2
        keep = np.ones(size, dtype=bool)
        for q in primes_through(CUTOFF):
            if GAP % q:
                for j in range(1, 13):
                    first = (-a * pow(GAP*j, -1, q) - lower) % q
                    keep[first::q] = False
        for binary in binaries:
            actual = sieved(binary, i, lower, lower+size-1)
            assert np.array_equal(actual, lower+np.flatnonzero(keep))


def near_misses(a, values):
    """Condition on all 12 new sites surviving the 719 screen."""
    density = prod(1-1/q for q in primes_through(CUTOFF))
    law = np.zeros((13, len(values)))
    law[0] = 1
    for j in range(1, 13):
        probability = 1/(density*np.log(a + j*GAP*values))
        assert np.all((0 < probability) & (probability < 1))
        law[1:j+1] = law[1:j+1]*(1-probability) + law[:j]*probability
        law[0] *= 1-probability
    assert np.allclose(law.sum(axis=0), 1)
    counts = Counter(sum(fmpz(a+j*GAP*k).is_prime() for j in range(1, 13))
                     for k in map(int, values))
    return np.array([counts[i] for i in TERMS]), law.sum(axis=1)


def census(binaries, lower, upper):
    times = Counter()
    hits = []
    counts = Counter()
    observed = np.zeros(13, dtype=int)
    expected = np.zeros(13)
    for i, a in enumerate(ANCHORS):
        rows = []
        for binary in binaries:
            start = perf_counter()
            rows.append(sieved(binary, i, lower, upper))
            times[binary.name] += perf_counter()-start
        assert np.array_equal(*rows)
        values = rows[0]
        if lower == 2:
            actual, model = near_misses(a, values[values <= 10**9])
            observed += actual
            expected += model
        for k in ((10**8, 10**9, upper) if lower == 2 else (upper,)):
            counts[k] += int(values.searchsorted(k, side="right"))
        start = perf_counter()
        forward = [k for k in map(int, values)
                   if all(fmpz(a+j*GAP*k).is_prime() for j in range(1, 13))]
        times["forward"] += perf_counter()-start
        start = perf_counter()
        backward = [k for k in map(int, values)
                    if all(is_prime(a+j*GAP*k) for j in range(12, 0, -1))]
        times["backward"] += perf_counter()-start
        assert forward == backward
        hits.extend((k, i) for k in forward)
        print("Row, anchor, through screen, hits", i+1, a, len(values), forward)
    if lower == 2:
        assert observed.sum() == counts[10**9]
        print("New primes through 10^9, observed", observed.tolist())
        print("Expected", expected.round(3).tolist())
    print("Inclusive survivors from", lower, sorted(counts.items()))
    print("Elapsed seconds", dict(times))
    return sorted(hits)


def picture(k):
    return {(x, y) for y in TERMS for x, a in enumerate(ANCHORS)
            if fmpz(a+y*k*GAP).is_prime()}


def verify(hits):
    if not hits:
        return
    # A step increase changes the last term by at least 12*GAP.
    assert hits[0] == min(hits, key=lambda pair: ANCHORS[pair[1]]+12*GAP*pair[0])
    divisors = trial_table(ANCHORS[-1]+13*GAP*hits[-1][0])
    for k, i in hits:
        a = ANCHORS[i]
        d = k*GAP
        terms = [a+j*d for j in TERMS]
        assert a-d < 2 and set(terms).intersection(ANCHORS) == {a}
        for n in terms:
            assert n % 2 and np.all(n % divisors[:divisors.searchsorted(isqrt(n), side="right")])
        after = a+13*d
        factor = next((int(p) for p in divisors if after % int(p) == 0), None)
        assert bool(fmpz(after).is_prime()) == bool(is_prime(after)) == (factor is None)
        grid = picture(k)
        assert grid == {(x,y) for x,b in enumerate(ANCHORS) for y in TERMS if is_prime(b+y*d)}
        assert {(x,0) for x in TERMS} | {(i,y) for y in TERMS} <= grid
        print("Spacing, row, anchor, last, next divisor, grid population, columns",
              d, i+1, a, terms[-1], factor, len(grid),
              [sum((x,y) in grid for y in TERMS) for x in TERMS])
        print("Terms", terms)


def main():
    ctx.threads = 1
    interior()
    heuristic()
    with TemporaryDirectory() as tmp:
        binaries = [build(tmp, name) for name in ("prime_thirteen_radial", "prime_thirteen_radial_check")]
        check_sieves(binaries)
        for batch in range(5):
            hits = census(binaries, max(2, batch*LIMIT+1), (batch+1)*LIMIT)
            if hits:
                break
    assert hits == HITS and batch == 1
    verify(hits)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable census checks")
    main()
