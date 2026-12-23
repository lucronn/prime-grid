"""Interval bounds for ideal prime search on finite Mersenne candidate lists."""

from csv import DictReader
from gzip import decompress
from hashlib import sha256
import json
import sys

from flint import arb, ctx

from hybrid import HERE, SOURCE, median_trials
from quantum import lower_bound

ARCHIVE = HERE.parents[3] / "prime-candidate-shortcut/20261215"
SCALE = 10**15
HALF = arb("0.5")


def archive():
    """Bind the saved heterogeneous estimates to the distinct archived inputs."""
    ranking = json.loads((ARCHIVE / "effort-ranking.json").read_bytes())
    raw = decompress((ARCHIVE / "opencsv-332192807-335544234-b76-95-a-1-pm0.csv.gz").read_bytes())
    assert sha256(raw).hexdigest() == ranking["report_sha256"]
    exponents = [int(row["Exponent"]) for row in DictReader(raw.decode().splitlines())]
    assert len(set(exponents)) == len(exponents) == ranking["rows"] == 60057
    independent = ranking["chance_at_least_one_independent"]
    union = ranking["expected_primes"]
    assert 0 < independent <= union < 0.5
    return dict(rows=len(exponents), report_sha256=ranking["report_sha256"],
                independent_any_prime=independent, union_bound=union)


def distribution(n, p):
    """Tabulate binomial weights and conditional Grover angles once per list."""
    miss = (1-p)**n
    total = mass = miss
    terms = []
    k = 0
    while not 1-total < arb("1e-30"):
        k += 1
        assert k <= n
        mass *= (n-k+1)*p / (k*(1-p))
        terms.append((mass, (arb(k)/n).sqrt().asin()))
        total += mass
    return terms, 1-total, 1-miss


def probabilities(population, queries):
    """Lower bound for ordinary Grover and upper bound for any one-output search."""
    terms, tail, _ = population
    grover = clipped = arb(0)
    for mass, angle in terms:
        phase = (2*queries+1)*angle
        contribution = mass * phase.sin()**2
        grover += contribution
        clipped += contribution if phase < arb.pi()/2 else mass
    return grover, clipped + tail


def first_possible(low, high, upper):
    """Bracket the first crossing of a monotone upper bound."""
    while high-low > 1:
        middle = (high+low)//2
        if upper(middle) < HALF:
            low = middle
        else:
            high = middle
    assert upper(low) < HALF < upper(high)
    return high


def ceiling(probability):
    return -lower_bound(-probability, SCALE)


def finite_row(n, p, calls):
    population = distribution(n, p)
    grover, upper = probabilities(population, calls)
    required = first_possible(calls-1, 2*calls, lambda t: probabilities(population, t)[1])
    best, _ = probabilities(population, required)
    before = probabilities(population, required-1)[1]
    return dict(candidates=n, any_prime_ceiling=ceiling(population[2]),
                grover_at_reference_floor=lower_bound(grover, SCALE),
                search_at_reference_ceiling=ceiling(upper), queries_lower=required,
                search_one_fewer_ceiling=ceiling(before),
                grover_at_lower_floor=lower_bound(best, SCALE))


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, use --record for the first run")
    ctx.prec = 224
    lead = json.loads((SOURCE / "ranking.json").read_bytes(), parse_float=str)["leaders"][0]
    hybrid = json.loads((HERE / "hybrid.json").read_bytes())
    assert lead["p"] == hybrid["benchmark_p"] == 337223773
    p = 1 / arb(lead["odds_denominator"])
    trials = median_trials(p)
    calls = hybrid["unfiltered_coherent_calls_for_half_lower"]
    theta = p.sqrt().asin()
    assert trials == 1546929 and calls == 587
    assert (2*calls-1)*theta < arb.pi()/4 < (2*calls+1)*theta
    threshold = first_possible(trials, 2*10**8,
                               lambda n: probabilities(distribution(n, p), calls)[1])
    sizes = (trials, 2*10**6, 10**7, 10**8, threshold-1, threshold)
    rows = [finite_row(n, p, calls) for n in sizes]
    assert rows[-2]["search_at_reference_ceiling"] < SCALE//2
    assert rows[-1]["grover_at_reference_floor"] > SCALE//2
    rounds = hybrid["full_tests_per_year"]
    lanes = ((arb.pi()/4-theta)/(2*rounds)).sin()**2 / p
    survivors = p / (arb.pi()/(4*(2*rounds+1))).sin()**2
    result = dict(exponent=lead["p"], odds_denominator=lead["odds_denominator"],
                  archive=archive(), reference_queries=calls, probability_scale=SCALE,
                  independent_lists=rows, first_population_for_reference=threshold,
                  rounds=rounds, parallel_oracles_lower=int(lanes.ceil().unique_fmpz()),
                  free_screen_survivor_fraction_ceiling=ceiling(survivors))
    path = HERE / "finite.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert result == json.loads(path.read_bytes())
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
