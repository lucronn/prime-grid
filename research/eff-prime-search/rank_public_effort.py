"""Rank one PrimeNet factoring-effort CSV against the checked Mac search."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import io
import json
from math import exp, exp2, expm1, floor, fsum, isqrt, log, log1p, log2, log10
from pathlib import Path
import re

MINIMUM = 332_192_807
MAXIMUM = 335_544_234
CURRENT = 332_268_407
GAMMA = 0.5772156649015329
WORDS = 1 << 24
MODULUS = (1 << 64) - (1 << 32) + 1


def exponent_sieve():
    """An independent segmented sieve for the interval in the report."""
    values = bytearray([1]) * (MAXIMUM - MINIMUM + 1)
    primes = bytearray([1]) * (isqrt(MAXIMUM) + 1)
    for q in range(2, len(primes)):
        if not primes[q]:
            continue
        primes[q*q::q] = bytes(len(range(q*q, len(primes), q)))
        first = (-MINIMUM) % q
        values[first::q] = bytes(len(range(first, len(values), q)))
    return values


def dickman_rho(source):
    # Interpolate the same Dickman values and integrate in quarter-bit
    # slices as Prime95's pm1prob.c. Read the table as data only.
    text = source.read_text().split("double rhotab[] = {")[1].split("};")[0]
    table = [float(x) for x in re.sub(r"//.*", "", text).split(",") if x.strip()]
    if len(table) != 102 or abs(table[0] - (1 - log(2))) > 1e-12:
        raise ValueError("unexpected Dickman table")

    def rho(x):
        if x <= 1:
            return 1.0
        if x < 2:
            return 1.0 - log(x)
        index = (x - 2) * 20
        lo = floor(index)
        if lo + 1 >= len(table):
            return 0.0
        return table[lo] + (index - lo) * (table[lo + 1] - table[lo])

    return rho


def pm1_model(source):
    rho = dickman_rho(source)

    def survival(p, bits, b1, b2):
        if not b1:
            return 1.0
        # q = 2kp + 1. Only k needs the smoothness test.
        size = log2(b1)
        beta = log2(b2) / size
        alpha = (bits + log2((1 + exp2(0.25)) / 2) - log2(2 * p)) / size
        rate = 0.0
        for i in range(2000):
            smooth = rho(alpha)
            # The single larger prime must fit in k. Integrating beyond
            # k would count impossible factors when B2 exceeds the slice.
            width = max(0.0, min(beta, alpha) - 1) / 20
            for j in range(20):
                v = 1 + (j + 0.5) * width
                smooth += width * rho(alpha - v) / v
            increment = smooth / (4 * bits + i + 0.5)
            rate += increment
            if increment < 1e-7:
                return exp(-rate)
            alpha += 0.25 / size
        raise ArithmeticError("P-1 estimate failed to converge")

    return survival


def rank(report, model_path):
    survival = pm1_model(model_path)
    primes = exponent_sieve()
    raw = gzip.decompress(report.read_bytes())
    rows = csv.DictReader(io.StringIO(raw.decode("ascii")))
    candidates = {}
    depths = Counter()
    for row in rows:
        p = int(row["Exponent"])
        if not MINIMUM <= p <= MAXIMUM or not primes[p - MINIMUM] or p in candidates:
            raise ValueError(f"invalid or repeated exponent {p}")
        if row["LL status"] or row["PRP status"]:
            raise ValueError(f"test status present for {p}")
        bits = int(row["TF"])
        b1 = int(row["P-1 B1"] or 0)
        b2 = int(row["P-1 B2"] or b1)
        if not 76 <= bits <= 95 or b1 < 0 or b1 == 1 or b2 < b1 or (not b1 and b2):
            raise ValueError(f"unexpected screening data for {p}")
        width, wide = divmod(p, WORDS)
        # Two times the sum of squared digit bounds must fit the signed field.
        maximum = 2 * ((WORDS - wide) * (2**(width-1) + 1)**2 + wide * (2**width + 1)**2)
        if 2 * maximum >= MODULUS:
            raise ValueError(f"coefficient bound exceeds available range for {p}")
        survived = survival(p, bits, b1, b2)
        denominator = p * GAMMA * survived / (bits - 1)
        candidates[p] = dict(exponent=p, digits=floor(p * log10(2)) + 1, tf_bits=bits,
                             b1=b1, b2=b2, pm1_rejection=1 - survived,
                             odds_denominator=denominator, coefficient_bound=maximum)
        depths[bits] += 1

    # Equal arithmetic time per step assumed. Prior TF/P-1 work costs
    # nothing locally. Treat both exponents as starting from the seed.
    def cost(p):
        return p * candidates[p]["odds_denominator"]

    order = sorted(candidates, key=cost)
    for p in order:
        candidates[p]["relative_chance_per_day"] = cost(CURRENT) / cost(p)
    best_tf = min(order, key=lambda p: p*p / (candidates[p]["tf_bits"] - 1))
    # The screened pool is finite and the individual odds differ.
    # The sum also bounds the chance of a hit without assuming independence.
    odds = [1 / candidates[p]["odds_denominator"] for p in order]
    return dict(report_sha256=hashlib.sha256(raw).hexdigest(),
                pm1_source_sha256=hashlib.sha256(model_path.read_bytes()).hexdigest(),
                prime_exponents_in_interval=primes.count(1), rows=len(order), depths=depths,
                steps_from_seed=sum(order), expected_primes=fsum(odds),
                chance_at_least_one_independent=-expm1(fsum(log1p(-prob) for prob in odds)),
                with_pm1=sum(bool(row["b1"]) for row in candidates.values()),
                same_deep_screen=sum((row["b1"], row["b2"]) == (3_000_000, 3_001_777_350)
                                     for row in candidates.values()),
                current_rank=order.index(CURRENT) + 1, current=candidates[CURRENT],
                best_tf_only=candidates[best_tf], top=[candidates[p] for p in order[:5]])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path, help="gzipped CSV from PrimeNet")
    args = parser.parse_args()
    print(json.dumps(rank(args.report, args.report.with_name("pm1prob.c")), indent=2))
