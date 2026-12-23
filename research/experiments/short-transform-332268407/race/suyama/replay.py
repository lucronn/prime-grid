"""Replay known orders on the archived scaled P−1 plans. Run python3 replay.py."""
import csv
import json
from math import comb, gcd, isqrt
from pathlib import Path


RACE = Path(__file__).resolve().parents[1]
B1, B2 = 2_000_000, 30_000_000
DEGREES = (2, 4, 6, 12)


def prime(n):
    return n > 1 and all(n % t for t in range(2, isqrt(n) + 1))


def roots(r, degree):
    """Find a generator of the degree-th roots of unity in the prime field."""
    count = gcd(degree, r - 1)
    for base in range(2, r):
        generator = pow(base, (r - 1) // count, r)
        values = {pow(generator, i, r) for i in range(count)}
        if len(values) == count:
            assert all(pow(v, degree, r) == 1 for v in values)
            return values
    raise AssertionError("missing root generator")


def setup_cost(first, last, D, g, babies, degree):
    """Binary powers for every baby and each initial giant forward difference."""
    def cost(n):
        return n.bit_length() + n.bit_count() - 2
    values = [(D * k) ** degree for k in range(first, first + degree + 1)]
    differences = []
    while values:
        differences.append(values[0])
        values = [b - a for a, b in zip(values, values[1:])]
    assert sum(comb(last-first, i) * v for i, v in enumerate(differences)) == (last*D)**degree
    return sum(map(cost, differences)) + sum(cost((g * n) ** degree) for n in babies)


def plan_cost(plan, degree):
    _, _, capacity, D, g, limit, total, pairs, first, last, setup, _ = plan
    babies = [n for n in range(1, limit) if gcd(n, D) == 1]
    assert len(babies) == capacity
    init = setup if degree == 2 else setup_cost(first, last, D, g, babies, degree)
    return total - pairs + degree * (last - first) + init


def replay(plan, controls, primes, best):
    lo, hi, capacity, D, g, limit, total, pairs, first, last, setup, baseline = plan
    assert (lo, hi) == (B1, B2)
    babies = [n for n in range(1, limit) if gcd(n, D) == 1]
    assert len(babies) == capacity
    # The possible hits are sparse: kD = omega*g*n mod r, with k < r.
    possible = {}
    for row in controls:
        r = row["r"]
        if r == 1:
            continue
        assert last < r and g * limit < r
        for degree in DEGREES:
            for omega in roots(r, degree):
                coefficient = omega * g * pow(D, -1, r) % r
                for n in babies:
                    k = coefficient * n % r
                    if first <= k <= last:
                        possible.setdefault((k, n), []).append((degree, row))

    # Rebuild the exact greedy schedule in stage2_scaled.cpp. Avoid storing all pairs.
    hits = {degree: {} for degree in DEGREES}
    available = primes.copy()
    offsets = [-q * pow(g, -1, D) % D for q in range(D)]
    count, paired, start, end = 0, 0, B2, 0
    q = available.find(1, B1 + 1)
    while q != -1:
        n = offsets[q % D]
        b = n if n < D // 2 else n - D
        for delta in range(n, limit, D):
            other = q + 2 * g * delta
            if other <= B2 and available[other]:
                b = delta
                available[other] = 0
                paired += 1
                break
        k = (q + g * b) // D
        count += 1
        start, end = min(start, k), max(end, k)
        for degree, row in possible.get((k, abs(b)), ()):
            # Independently check every hit as a direct modular power at the known divisor.
            x, factor = int(row["x"]), int(row["q"])
            assert pow(x, (k * D)**degree, factor) == pow(x, (g * b)**degree, factor)
            hits[degree][row["p"]] = dict(p=row["p"], order=row["r"], k=k, n=abs(b))
        q = available.find(1, q + 1)
    assert (count + paired, paired, start, end) == (total, pairs, first, last)
    assert baseline == count + 2 * (end - start) + setup
    assert set(hits[2]) == {row["p"] for row in controls if 1 < row["r"] <= B2}
    stage1 = sum(row["r"] == 1 for row in controls)
    results = []
    for degree, matched in hits.items():
        assert hits[2].keys() <= matched.keys()
        operations = plan_cost(plan, degree)
        init = operations - count - degree * (last - first)
        extras = [v for p, v in matched.items() if p not in hits[2]]
        results.append(dict(degree=degree, total_hits=stage1 + len(matched), extra=extras,
                            setup=init, stage2_ops=operations, extra_ops=operations-best[2][-1],
                            lowest_cost_for_degree=(plan == best[degree])))
    return dict(capacity=capacity, wheel=D, scale=g, products=count, giant_advances=last-first,
                stage1_hits=stage1, baseline_stage2_hits=len(hits[2]), costs=results)


def main():
    archive = json.loads((RACE / "stage2-orders.json").read_bytes())
    controls = archive["bounds"][str(B1)]["controls"]
    assert len({row["p"] for row in controls}) == len(controls) == 31
    for row in controls:
        p, q, x, r = row["p"], int(row["q"]), int(row["x"]), row["r"]
        assert pow(2, p, q) == 1 and pow(x, r, q) == 1
        assert (r == 1 and x == 1) or (prime(r) and gcd(x - 1, q) == 1)
    primes = bytearray([1]) * (B2 + 1)
    for i in range(2, isqrt(B2) + 1):
        if primes[i]:
            primes[i*i::i] = bytes(len(range(i*i, B2 + 1, i)))
    plans = []
    with (RACE / "stage2-scaled.csv").open() as stream:
        for kind, *fields in csv.reader(stream):
            if kind != "trial":
                continue
            plan = tuple(map(int, fields))
            if plan[:2] == (B1, B2) and plan[2] in (24, 96):
                plans.append(plan)
    runs = []
    for capacity in (24, 96):
        choices = [plan for plan in plans if plan[2] == capacity]
        # Pick schedules by operation count alone before looking at possible hits.
        best = {d: min(choices, key=lambda p: plan_cost(p, d)) for d in DEGREES}
        for plan in sorted(set(best.values())):
            runs.append(replay(plan, controls, primes, best))
    report = dict(b1=B1, b2=B2, plans_considered=len(plans), controls=len(controls), runs=runs,
                  cost_model="One product per pair/single plus degree products per giant advance. "
                             "Degree 2 uses archived initialization. Others use binary powering for "
                             "babies and initial forward differences. Excludes memory, GCD, stage 1 and I/O.")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
