"""Ideal quantum search over both post-sieve lists and classical address leakage."""

from fractions import Fraction
from itertools import combinations
import json
from math import ceil, comb, isqrt
import sys
from time import perf_counter

from flint import arb, ctx

from finite import SCALE, ceiling, distribution
from paired_band import DATA, PARENT, REPORT, digest
from quantum import HERE, M, YEAR, lower_bound, oracle


def controls():
    """Mark both types independently of trial division, then diffuse directly."""
    cases = []
    for exponent, length in ((6, 8), (8, 13), (10, 21), (12, 32)):
        minus = [((5 + 6*i) << exponent)-1 for i in range(length)]
        plus = [((1 + 6*i) << exponent)+1 for i in range(length)]
        labels = minus + plus
        size = len(labels)
        good = [all(n % k for k in range(2, isqrt(n)+1)) for n in labels]
        signs = oracle([1]*length, exponent)
        signs += [-1 if pow(3, (n-1)//2, n) == n-1 else 1 for n in plus]
        assert signs == [1-2*flag for flag in good]
        amplitudes = [Fraction(1)]*size
        theta = (arb(sum(good))/size).sqrt().asin()
        for step in range(5):
            assert sum(v*v for v in amplitudes) == size
            one = sum(v*v for v, flag in zip(amplitudes, good) if flag)/size
            expected = ((2*step+1)*theta).sin()**2
            assert abs(expected-arb(one.numerator)/one.denominator) < arb(2)**-160

            # Expand every ordered pair amplitude after the two-output isometry.
            mean = sum(amplitudes)/size
            values = [arb(v.numerator)/v.denominator for v in amplitudes]
            avg = arb(mean.numerator)/mean.denominator
            total = hit = arb(0)
            root_two = arb(2).sqrt()
            for i, a in enumerate(values):
                for j, b in enumerate(values):
                    weight = ((avg+(a+b-2*avg)/root_two)/size)**2
                    total += weight
                    if good[i] or good[j]:
                        hit += weight
            assert abs(total-1) < arb(2)**-150
            assert abs(hit-two_guesses(theta, step)) < arb(2)**-150
            marked = [v*s for v, s in zip(amplitudes, signs)]
            twice_mean = 2*sum(marked)/size
            amplitudes = [twice_mean-v for v in marked]
        cases.append(dict(exponent=exponent, candidates=size, primes=sum(good)))
    return cases


def two_guesses(theta, queries):
    """Probability of at least one marked index using the symmetric readout."""
    mean = (2*queries*theta).cos()
    bad = ((2*queries+1)*theta).cos()/theta.cos()
    return 1-theta.cos()**4*(mean+arb(2).sqrt()*(bad-mean))**2


def increment(n, h, width):
    """Bound the mean trace distance for one call on a classical subset."""
    numerator = arb(0)
    for x in range(max(1, h+width-n), min(h, width)+1):
        ways = comb(width, x)*comb(n-width, h-x)
        numerator += ways*(arb(x)/width).sqrt()
    return 2*numerator/comb(n, h)


def check_increment():
    checked = 0
    for n in range(2, 10):
        for width in range(1, n+1):
            for h in range(n+1):
                direct = arb(0)
                for group in combinations(range(n), h):
                    occupied = sum(i < width for i in group)
                    direct += 2*(arb(occupied)/width).sqrt()
                direct /= comb(n, h)
                assert abs(direct-increment(n, h, width)) < arb(2)**-180
                checked += 1
    return checked


def upper(n, population, queries, guesses=1, width=None):
    """Erase an initial segment, then give the remaining calls full coherence."""
    terms, tail, _ = population
    total = tail
    cuts = {}
    for h, (mass, theta) in enumerate(terms, 1):
        initial = theta
        if guesses == 2:
            coverage = 1-arb((n-h)*(n-h-1))/(n*(n-1))
            initial = coverage.sqrt().asin()

        def suffix(calls):
            phase = 2*calls*theta+initial
            return phase.sin()**2 if phase < arb.pi()/2 else arb(1)

        best = suffix(queries)
        if width is not None:
            cost = increment(n, h, width)
            for erased in range(1, queries+1):
                candidate = erased*cost + suffix(queries-erased)
                if candidate < best:
                    best = candidate
                    cuts[str(h)] = erased
        total += mass*best
    return total, cuts


def threshold(n, population, slack, queries, guesses):
    terms, tail, exists = population
    assert tail < arb("1e-30")
    previous, _ = upper(n, population, queries-1, guesses)
    success = arb(0)
    for mass, theta in terms:
        if guesses == 1:
            success += mass*((2*queries+1)*theta).sin()**2
        else:
            success += mass*two_guesses(theta, queries)
    assert previous+slack < arb("0.5") < success-slack
    return dict(candidates=n, outputs=guesses, queries=queries,
                any_prime_floor=lower_bound(exists, SCALE),
                one_fewer_ceiling=ceiling(previous+slack),
                success_floor=lower_bound(success-slack, SCALE),
                common_density_success_floor=lower_bound(success, SCALE))


def analyze():
    saved = json.loads(REPORT.read_bytes())
    result = saved["result"]
    assert result["certificate_sha256"] == digest(DATA.read_bytes())
    assert result["upper"] == 1 << 30
    counts = result["families"]
    r = counts["riesel"]["after"]
    n = r+counts["proth"]["after"]
    design = json.loads((PARENT/"pool.json").read_bytes())["design"]
    assert M == 332192808 and design["m"] == M-56
    assert 2**61 < design["first_u"]*design["a"]
    assert design["last_u"]*design["a"] < 2**86
    p = arb.const_euler().exp()*30/(M+31)
    high = arb.const_euler().exp()*30/(M+5)
    # One uniform variate per position couples the independent models.
    slack = n*(high-p)
    assert slack < arb("2.36e-7")
    median = result["model"]["riesel_50_percent_trials"]
    assert (1-high)**(median-1) > arb("0.5") > (1-p)**median
    riesel = threshold(r, distribution(r, p), r*(high-p), 1069, 1)
    population = distribution(n, p)
    single = threshold(n, population, slack, 1026, 1)
    double = threshold(n, population, slack, 1025, 2)
    blocks = []
    for guesses, calls, widths in ((1, 1026, [64, 1024, 2**20, 2**23, 13_900_000]),
                                    (2, 1025, [17_200_000])):
        for width in widths:
            bound, cuts = upper(n, population, calls, guesses, width)
            assert bound+slack < arb("0.5")
            row = dict(outputs=guesses, calls=calls, width=width,
                       common_density_ceiling=ceiling(bound),
                       success_ceiling=ceiling(bound+slack))
            if width >= 13_900_000:
                row["erased_prefix_by_mark_count"] = cuts
            blocks.append(row)
    budget = json.loads((HERE/"shift_budget.json").read_bytes())["result"]
    proof = budget["seconds_per_proof_slot"]
    setup = ceil(saved["seconds"]["total"])
    time = YEAR-2*proof-setup
    queries = single["queries"]
    updates = 2*(M-2)*queries
    comparison = json.loads((PARENT.parent/"broad-screen/cuda/summary.json").read_bytes())
    years = arb(str(comparison["days"]))*queries/365
    cost = dict(setup_seconds=setup, proof_slot_seconds=proof, available_seconds=time,
                single_seconds_per_call_floor=time//queries,
                double_seconds_per_call_floor=(time-proof)//double["queries"],
                candidate_index_qubits=(n-1).bit_length(), dense_riesel_qubits=M+31,
                direct_riesel_updates=updates, ns_per_update_floor=time*10**9//updates,
                single_proxy_years_thousandths_floor=lower_bound(years, 1000))
    return dict(scale=SCALE, independent_density_slack_ceiling=ceiling(slack),
                classical_positions=median, riesel=riesel, combined=single,
                two_outputs=double, block_limits=blocks,
                classical_plus_one_ceiling=ceiling(1-(1-high)**(queries+1)),
                cost=cost, increment_controls=check_increment(), examples=controls())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record only on first run")
    ctx.prec = 224
    start = perf_counter()
    data = analyze()
    elapsed = perf_counter()-start
    path = HERE/"coherent_band.json"
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(dict(result=data, seconds=elapsed), out, indent=2)
            out.write("\n")
    assert json.loads(path.read_bytes())["result"] == data
    print(json.dumps(data, indent=2), round(elapsed, 3), "seconds")
