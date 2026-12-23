"""Audit the archived T4 extrapolation and count Mersenne search opportunities.

Run with Python 3.11+ and NumPy. The probability laws are conjectural.
Optional --archive is the previous search's broad-screen directory.
"""

import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import re

import numpy as np


GAMMA = 0.5772156649015329
FIRST = math.ceil(99_999_999 / math.log10(2))
LIMIT = 369_177_120
LEADER = 337_223_773
TF_BITS = 84
B1, B2 = 2_500_000, 1_201_276_440
SECONDS = (13.548828768, 13.853093363)
RATE = sum(SECONDS) / 4096
YEAR = 365 * 86400
INPUTS = {
    "pm1.csv.gz": "8c74a3f1a009c07ad1481db924e8a1e70be73944edd57b1f7e6c984f3693a4da",
    "deep.csv.gz": "af47e7a75070dd12b8e01740a16b4f95d9d1cc76f430995f9099cf8482a2e3da",
    "cuda/report.json": "704a628fc4e7126aa4b2005cd04d66823ebf893a6bc0e4332ec0ded8ba2ef2ad",
}


def dickman_table():
    """Solve u rho'(u) = -rho(u-1) independently of Prime95's rho table."""
    steps = 1000
    values = [1.0] * (steps + 1)
    # Integrate a quadratic interpolant over each half of a two-cell panel.
    for i in range(steps, 8 * steps, 2):
        a, b, c = (values[j - steps] / j for j in range(i, i + 3))
        values.extend((values[i] - (5*a + 8*b - c) / 12,
                       values[i] - (a + 4*b + c) / 3))
    assert abs(values[2 * steps] - (1 - math.log(2))) < 1e-12
    return values[::steps // 20]


RHO = dickman_table()


def rho(u):
    if u <= 1:
        return 1.0
    if u < 2:
        return 1 - math.log(u)
    location = 20 * u
    i = int(location)
    if i >= 141:  # Prime95's last sampled point is 7.05
        return 0.0
    return RHO[i] + (location - i) * (RHO[i + 1] - RHO[i])


def pm1_hazard(p, bits, b1, b2):
    """Expected new hits in quarter-bit slices, with one stage-two prime."""
    if b1 == 0:
        return 0.0
    width = math.log2(b1)
    beta = math.log2(b2) / width
    offset = math.log2((1 + 2**0.25) / 2) - math.log2(2 * p)
    total = 0.0
    for i in range(2000):
        alpha = (bits + i/4 + offset) / width
        # Midpoint integral of rho(alpha-t)/t over admissible log-primes.
        dt = max(0, min(alpha, beta) - 1) / 20
        smooth = rho(alpha)
        if dt:
            for j in range(20):
                t = 1 + (j + 0.5) * dt
                smooth += dt * rho(alpha - t) / t
        term = smooth / (4 * bits + i + 0.5)
        total += term
        if term < 1e-7:
            return total
    raise ArithmeticError("tail failed to converge")


def screened_probability(p, bits, hazard=0.0):
    return (bits - 1) * math.exp(hazard) / (p * GAMMA)


def chance(probabilities):
    return -math.expm1(math.fsum(math.log1p(-q) for q in probabilities))


def leader_model():
    hazard = pm1_hazard(LEADER, TF_BITS, B1, B2)
    prob = screened_probability(LEADER, TF_BITS, hazard)
    trials = math.ceil(math.log(0.5) / math.log1p(-prob))
    assert (trials - 1) * math.log1p(-prob) > math.log(0.5) >= trials * math.log1p(-prob)
    test = LEADER * RATE
    proof = (LEADER - 2) * RATE
    result = dict(exponent=LEADER, digits=int(LEADER * math.log10(2)) + 1,
                  tf_only_odds=1 / screened_probability(LEADER, TF_BITS),
                  pm1_removal=-math.expm1(-hazard), odds=1/prob,
                  seconds_per_step=RATE, test_days=test/86400, half_tests=trials,
                  half_years=test*trials/YEAR, ll_and_replay_days=2*proof/86400,
                  half_years_with_proof=(test*trials + 2*proof)/YEAR)
    for waste in (0, 0.1):
        budget = YEAR * (1 - waste) - 2 * proof
        n = math.floor(budget / test)
        result[f"year_lost_{waste:.0%}"] = dict(
            tests=n, chance=chance([prob] * n),
            enrichment_required=-math.expm1(math.log(0.5)/n)/prob,
            max_screen_seconds_leaving_one_test=(budget-test)/trials,
        )
    result["enrichment_trials"] = {
        gain: math.ceil(math.log(0.5) / math.log1p(-gain * prob))
        for gain in (10, 100, 1000, 10000, 111000)
    }
    return result


def small_primes(limit):
    flags = bytearray([1]) * (limit + 1)
    flags[0:2] = b"\0\0"
    for q in range(2, math.isqrt(limit) + 1):
        if flags[q]:
            flags[q*q::q] = bytes(len(range(q*q, limit + 1, q)))
    return [q for q, flag in enumerate(flags) if flag]


def exponent_blocks(low, high):
    """Yield each prime exponent once in the inclusive range, using odd slots."""
    primes = small_primes(math.isqrt(high))[1:]
    for start in range(low | 1, high + 1, 1 << 20):
        size = min(1 << 19, (high - start) // 2 + 1)
        flags = bytearray([1]) * size
        for q in primes:
            first = max(q*q, start + (-start) % q)
            if not first % 2:
                first += q
            index = (first - start) // 2
            flags[index::q] = bytes(len(range(index, size, q)))
        yield start + 2 * np.flatnonzero(np.frombuffer(flags, dtype=np.uint8))


def prime_count(limit):
    """Independent count by sieving the counts at distinct floor quotients."""
    small = range(1, math.isqrt(limit) + 1)
    keys = sorted(set(small).union(limit // i for i in small), reverse=True)
    counts = {x: x - 1 for x in keys}
    for p in range(2, math.isqrt(limit) + 1):
        before = counts[p - 1]
        if counts[p] == before:
            continue
        for x in keys:
            if x < p*p:
                break
            counts[x] -= counts[x // p] - before
    return counts[limit]


def supply():
    """Count raw opportunities, then model perfect, free TF84 screening."""
    total = 0
    expected = log_loss = survivors = work = 0.0
    before = prime_count(FIRST - 1)
    result = {}
    for low, high in ((FIRST, LIMIT), (LIMIT+1, 460_000_000)):
        for p in exponent_blocks(low, high):
            a = np.where(p % 4 == 1, 6, 2)
            raw = math.exp(GAMMA) * np.log2(a * p) / p
            loss = -np.log1p(-raw)
            if log_loss + loss.sum() >= math.log(2):
                stop = int(np.searchsorted(np.cumsum(loss), math.log(2) - log_loss)) + 1
                p, raw, loss = p[:stop], raw[:stop], loss[:stop]
                high = int(p[-1])
            # Consistent conditional model: prime => passes TF, so the
            # survival fraction must be Pr(prime)/Pr(prime | passes TF).
            kept = raw / screened_probability(p, TF_BITS)
            relative_size = p / LEADER
            seconds = RATE * p * relative_size * (np.log(p) / math.log(LEADER))
            total += len(p)
            expected += float(raw.sum())
            log_loss += float(loss.sum())
            survivors += float(kept.sum())
            work += float((kept * seconds).sum())
            if log_loss >= math.log(2):
                assert log_loss - loss[-1] < math.log(2)
                break
        assert total == prime_count(high) - before
        proof_seconds = (high - 2) * RATE * (high / LEADER) * math.log(high) / math.log(LEADER)
        result[high] = dict(raw_exponents=total, expected_primes=expected,
                            independent_chance=-math.expm1(-log_loss),
                            expected_tf84_survivors=survivors,
                            search_years_free_tf84=work/YEAR,
                            reserve_ll_and_replay_days=2*proof_seconds/86400)
    if log_loss < math.log(2):
        raise ArithmeticError("extend modeled exponent range")
    return result


def historical_pool(root):
    rows = {}
    for name, digest in INPUTS.items():
        data = (root / name).read_bytes()
        if name.endswith(".gz"):
            data = gzip.decompress(data)
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"wrong snapshot for {name}")
        if name.endswith(".json"):
            log = json.loads(data)["trials"][0]["log"]
            assert f"PLAN {LEADER} " in log and f" {LIMIT}\n" in log and "Tesla T4" in log
            segments = re.findall(r"^SECONDS (\d+) ([.\d]+)$", log, re.M)
            assert [int(i) for i, _ in segments] == [LEADER % 64 + j for j in (2048, 4096)]
            assert tuple(float(t) for _, t in segments) == SECONDS
            continue
        for row in csv.DictReader(data.decode().splitlines()):
            p = int(row["Exponent"])
            assert not row["LL status"] and not row["PRP status"]
            b1 = int(row["P-1 B1"] or 0)
            params = int(row["TF"]), b1, int(row["P-1 B2"] or b1)
            if rows.setdefault(p, params) != params:
                raise ValueError(f"conflicting records for exponent {p}")
    assert rows[LEADER] == (TF_BITS, B1, B2)
    divisors = small_primes(math.isqrt(max(rows)))
    for p in rows:
        assert FIRST <= p and all(p % d for d in divisors if d*d <= p)
    # Separate the finite archive from models of unsearched exponents.
    primes = np.array(list(rows))
    bits, first, second = np.array(list(rows.values())).T
    hazard = np.zeros(len(rows))
    width = np.log2(np.maximum(first, 2))
    beta = np.log2(np.maximum(second, 2)) / width
    offset = math.log2((1 + 2**0.25) / 2) - np.log2(2 * primes)
    active = np.flatnonzero(first > 0)
    grid = np.arange(142) / 20

    def interpolated(u):
        values = np.interp(u, grid, RHO[:142], right=0)
        below = u < 2
        values[below] = 1 - np.log(np.maximum(1, u[below]))
        return values

    for i in range(2000):
        if not active.size:
            break
        alpha = (bits[active] + i/4 + offset[active]) / width[active]
        dt = np.maximum(0, np.minimum(alpha, beta[active]) - 1) / 20
        smooth = interpolated(alpha)
        for j in range(20):
            t = 1 + (j + 0.5) * dt
            smooth += dt * interpolated(alpha - t) / t
        term = smooth / (4 * bits[active] + i + 0.5)
        hazard[active] += term
        active = active[term >= 1e-7]
    assert not active.size
    probs = (bits - 1) * np.exp(hazard) / (primes * GAMMA)
    lead = np.argmax(probs / primes)
    assert primes[lead] == LEADER
    assert math.isclose(hazard[lead], pm1_hazard(LEADER, *rows[LEADER]), abs_tol=1e-12)
    fits = primes <= LIMIT
    return dict(rows=len(rows), fits_plan=int(fits.sum()), expected_primes=float(probs.sum()),
                independent_chance=chance(probs), plan_chance=chance(probs[fits]),
                at_least_leader_odds=int((probs >= probs[lead]).sum()),
                at_least_leader_per_step=int((probs/primes >= probs[lead]/LEADER).sum()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    args = parser.parse_args()
    result = {"leader": leader_model(), "modeled_supply": supply()}
    if args.archive:
        result["archive"] = historical_pool(args.archive)
    print(json.dumps(result, indent=2))
