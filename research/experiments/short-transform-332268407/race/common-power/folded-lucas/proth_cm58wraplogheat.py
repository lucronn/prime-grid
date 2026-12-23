"""Recover subset prime counts from seven positive fractional Dirichlet powers."""

from fractions import Fraction
from math import fsum, isqrt, prod
from statistics import median
from time import process_time

from flint import ctx, fmpz

from proth_cm58wrapkernel import proth
from proth_cm58wraplogband import CASES, ELL, SURVIVORS, divisor_band, ranks, survivors, table

TIMES = [Fraction(1, 1 << j) for j in range(1, 8)]
LONG_TIMES = TIMES + [Fraction(1, 1 << j) for j in range(8, 11)]


def interpolate(times):
    return [prod(y/(y-x) for y in times if x != y) for x in times]


WEIGHTS = interpolate(TIMES)
LONG_WEIGHTS = interpolate(LONG_TIMES)


def sensitivity(times, weights, max_weight):
    assert sum(times) < 1
    assert sum(weights) == 1
    for degree in range(1, len(times)+1):
        value = sum(c*t**degree for c, t in zip(weights, times))
        assert abs(value) == (prod(times) if degree == len(times) else 0)
    norm = sum(map(abs, weights))
    error = SURVIVORS*max_weight*prod(times)
    assert error + norm/32 < Fraction(1, 2)
    print("Absolute bias limit, noise gain, with 1/32 reading errors",
          float(error), float(norm), float(error+norm/32))


def diffuse(pairs, times=TIMES, *, exact=False):
    """Compute B_t(n)=D_t(n)/t for n>1 from D_t * D_t = D_(2t)."""
    proper = {n: [(a, b) for a, b in pairs[n] if a != 1 and b != 1]
              for n in sorted(pairs) if n != 1}
    previous = dict.fromkeys(proper, 1)
    states = []
    for t in times:
        scale = t/2 if exact else float(t)/2
        current = {}
        for n, terms in proper.items():
            current[n] = previous[n] - scale*sum(current[a]*current[b] for a, b in terms)
        states.append(current)
        previous = current
    return states


def read(states, group):
    measurements = [fsum(state[n] for n in group) for state in states]
    return round(fsum(float(w)*z for w, z in zip(WEIGHTS, measurements)))


def recover_positions(states, ns):
    """Integer weights on a real reading. Round before reduction to the rank field."""
    sums = []
    for power in range(13):
        weights = [pow(i, power, ELL) for i in range(1, len(ns)+1)]
        readings = [sum(w*state[n] for w, n in zip(weights, ns)) for state in states]
        value = sum(c*y for c, y in zip(LONG_WEIGHTS, readings, strict=True))
        sums.append(round(value) % ELL)
    return ranks(sums)


def check_polynomial(n, states):
    factors = fmpz(n).factor()
    for t, state in zip(TIMES, states):
        value = prod((t+j)/(j+1) for _, e in factors for j in range(e))/t
        assert value == state[n]
    return sum(w*state[n] for w, state in zip(WEIGHTS, states))


def controls():
    # Include a repeated factor and a squarefree endpoint that attains the error bound.
    ns = [257, 833, prod([5, 7, 11, 13, 17, 19, 23, 29])]
    for n, expected in zip(ns, (1, 0, prod(TIMES))):
        divisors = {d for d in range(1, isqrt(n)+1) if n % d == 0}
        divisors |= {n//d for d in divisors}
        states = diffuse(table({0: divisors}), exact=True)
        assert check_polynomial(n, states) == expected
    # Detect the failure caused by dropping the only nontrivial factor pair at 65.
    complete = diffuse(table({0: {1, 5, 13, 65}}))
    partial = diffuse(table({0: {1, 65}}))
    assert read(complete, [65]) == 0 and read(partial, [65]) == 1
    print("Prime, repeated power, degree-seven endpoint and omission controls passed")


def benchmark():
    cases = [(m, width, survivors(m, width)) for m, width in CASES]
    results = []
    for trial in range(5):
        timing = [0., 0., 0.]
        total = hits = checks = missing = 0
        for m, width, live in cases:
            ns = list(live.values())
            begin = process_time()
            groups, _ = divisor_band(m, width, live)
            pairs = table(groups)
            indexed = process_time()
            states = diffuse(pairs)
            count = read(states, ns)
            measured = process_time()
            truth = [proth(n) for n in ns]
            done = process_time()
            timing[0] += indexed-begin
            timing[1] += measured-indexed
            timing[2] += done-measured
            assert count == sum(truth)
            if trial == 0:
                exact = diffuse(pairs, LONG_TIMES, exact=True)
                for j, n in enumerate(ns):
                    assert truth[j] == bool(fmpz(n).is_prime())
                    assert round(check_polynomial(n, exact[:7])) == truth[j] == read(states, [n])
                # Use blocks with at most twelve primes to exercise the rank decoder.
                for start in range(0, len(ns), 12):
                    expected = [j for j, hit in enumerate(truth[start:start+12], 1) if hit]
                    assert recover_positions(exact, ns[start:start+12]) == expected
                for j in range(len(ns)+1):
                    assert read(states, ns[:j]) == sum(truth[:j])
                    checks += 1
                # Test accuracy after dropping balanced pairs, with the full index in hand.
                cutoff = max(ns)
                roots = {n: [(a, b) for a, b in terms if min(a, b)**3 <= cutoff]
                         for n, terms in pairs.items()}
                shortened = diffuse(roots)
                for n, hit in zip(ns, truth):
                    false_positive = not hit and min(p for p, _ in fmpz(n).factor())**3 > cutoff
                    assert read(shortened, [n]) == (hit or false_positive)
                    missing += int(false_positive)
                hits += count
                total += len(ns)
        if trial == 0:
            print("Candidates, primes, prefix counts, cube-root errors", total, hits, checks, missing)
        results.append(timing)
    print("Median CPU ms indexing, seven-step measurement, Proth",
          [round(1000*median(values), 5) for values in zip(*results)])


if __name__ == "__main__":
    ctx.threads = 1
    sensitivity(TIMES, WEIGHTS, 1)
    sensitivity(LONG_TIMES, LONG_WEIGHTS, ELL-1)
    controls()
    benchmark()
