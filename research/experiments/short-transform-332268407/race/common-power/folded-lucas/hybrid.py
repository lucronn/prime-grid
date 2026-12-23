"""Small exact factor-search simulations and bounds for a quantum prefilter."""

from fractions import Fraction
import json
from math import isqrt
from pathlib import Path
import sys

from flint import arb, ctx

from quantum import YEAR, lower_bound, walsh

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / "broad-screen"
SCALE = 10**12


def simulate(p, size=64, steps=6):
    """Phase-mark divisors, uncompute each residue and diffuse the index."""
    assert size.bit_count() == 1 and p >= 5
    assert all(p % d for d in range(2, isqrt(p) + 1))
    # q = 2kp+1 must be 1 or -1 mod 8.
    ks = [k for k in range(1, 2*size + 1) if k % 4 in (0, -p % 4)]
    qs = [2*p*k + 1 for k in ks]
    assert len(qs) == size and qs[-1] < (1 << p) - 1
    state = [Fraction(1)] * size
    saved = [state.copy()]
    for _ in range(steps):
        for j, q in enumerate(qs):
            scratch = pow(2, p, q)
            if scratch == 1:
                state[j] *= -1
            scratch ^= pow(2, p, q)
            assert scratch == 0
        walsh(state)
        state[0] *= -1
        walsh(state)
        state = [-a / size for a in state]
        assert sum(a*a for a in state) == size
        saved.append(state.copy())

    # Direct divisibility with no progression filter, including composite divisors.
    n = (1 << p) - 1
    divisors = [q for q in range(2, qs[-1]+1) if n % q == 0]
    hits = [j for j, q in enumerate(qs) if pow(2, p, q) == 1]
    assert [qs[j] for j in hits] == divisors
    angle = (arb(len(hits)) / size).sqrt().asin()
    probabilities = []
    for i, amplitudes in enumerate(saved):
        observed = sum((amplitudes[j]**2 for j in hits), Fraction()) / size
        predicted = ((2*i+1) * angle).sin()**2
        assert (predicted*observed.denominator).contains(observed.numerator)
        probabilities.append(str(observed))
    return dict(exponent=p, positions=size, factors=divisors, success=probabilities)


def positions(p, bits):
    k = ((1 << bits) - 2) // (2*p)
    return k//4 + (k + p % 4)//4


def median_trials(prob):
    return int((arb("0.5").log() / (-prob).log1p()).ceil().unique_fmpz())


def band_cost(lead, days, bits):
    p = lead["p"]
    start = lead["bits"]
    size = positions(p, bits) - positions(p, start)
    density = arb(bits-1) / (start-1) / arb(str(lead["odds_denominator"]))
    tests = median_trials(density)
    calls = arb.pi() * arb(size).sqrt() / 4
    return dict(bits=bits, addresses=size, address_qubits=(size-1).bit_length(),
                one_hit_scale_floor=lower_bound(calls, 1), tests_if_free=tests,
                t4_years_if_free_floor=lower_bound(tests*days/365, 1))


def budget_bound(lead, tests, rate, coherent):
    """Minimize an upper bound over a grid of free screening depths."""
    trials = rate * YEAR
    reference = arb(str(lead["odds_denominator"])) * (lead["bits"]-1)
    angles = {}
    required = {}
    for bits in range(lead["bits"], 321):
        prime = (bits-1) / reference
        factor = arb(2)**(40-bits)
        spent = 2*trials*factor.sqrt().asin()
        if coherent:
            angles[bits] = (2*tests+1)*prime.sqrt().asin() + spent
        else:
            angles[bits] = ((tests+1)*prime).sqrt().asin() + spent
        remaining = arb.pi()/4 - spent
        if remaining > 0:
            if coherent:
                need = (remaining / prime.sqrt().asin() - 1) / 2
            else:
                need = remaining.sin()**2 / prime - 1
            required[bits] = int(need.ceil().unique_fmpz())

    best = min(angles, key=angles.get)
    angle = angles[best]
    assert angle < arb.pi()/2 and all(angle < a for b, a in angles.items() if b != best)
    strongest = max(required, key=required.get)
    return dict(coherent=coherent, divisor_calls_per_second=rate, free_bits=best,
                probability_trillionths_ceiling=-lower_bound(-angle.sin()**2, SCALE),
                calls_for_half_lower=required[strongest], half_bound_free_bits=strongest)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, use --record for the first run")
    ctx.prec = 192
    lead = json.loads((SOURCE / "ranking.json").read_bytes())["leaders"][0]
    timing = json.loads((SOURCE / "cuda/summary.json").read_bytes())
    assert lead["p"] == timing["trials"][0]["exponent"] == 337223773
    days = arb(str(timing["days"]))
    tests = int((365 / days).floor().unique_fmpz())
    prime = 1 / arb(str(lead["odds_denominator"]))
    assert median_trials(prime) == timing["equal_odds_tests_for_half"] == 1546929
    assert tests == 13 and lead["bits"] == 84
    angle = prime.sqrt().asin()
    calls = int(((arb.pi()/(4*angle) - 1)/2).ceil().unique_fmpz())
    assert (2*calls-1)*angle < arb.pi()/4 < (2*calls+1)*angle
    controls = [simulate(p) for p in (17, 19, 23, 29, 31, 37, 41, 43, 47, 53)]
    assert {0, 1, 2} <= {len(r["factors"]) for r in controls}
    for row in controls:
        p = row["exponent"]
        for b in range(5, 15):
            assert positions(p, b) == sum(q % 8 in (1, 7)
                                         for q in range(2*p+1, 1 << b, 2*p))
    result = dict(benchmark_p=lead["p"], full_tests_per_year=tests,
                  unfiltered_coherent_calls_for_half_lower=calls,
                  seconds_per_call_ceiling=(YEAR+calls-1)//calls,
                  bands=[band_cost(lead, days, b) for b in (96, 128, 167)],
                  hybrid=[budget_bound(lead, tests, rate, coherent)
                          for rate in (10**6, 10**9, 10**12)
                          for coherent in (False, True)],
                  simulations=controls)
    path = HERE / "hybrid.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert result == json.loads(path.read_bytes())
    print(calls, result["bands"], result["hybrid"][2:4])
    print(controls[2], [row["factors"] for row in controls])


if __name__ == "__main__":
    main()
