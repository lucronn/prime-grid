"""Bound the yield of an order-restricted generalized Fermat sieve."""

import json
import math
import platform
import resource
import sys
from fractions import Fraction
from time import perf_counter, process_time


def primes_through(limit):
    flags = bytearray([1]) * (limit + 1)
    flags[:2] = bytes(2)
    for p in range(2, math.isqrt(limit) + 1):
        if flags[p]:
            flags[p * p::p] = bytes((limit - p * p) // p + 1)
    return [p for p, flag in enumerate(flags) if flag]


def progression_primes(step, bound):
    """Sieve q = 1 + step*k, k >= 1. Here every q exceeds sqrt(bound)."""
    assert step > math.isqrt(bound) and step & (step - 1) == 0
    last = (bound - 1) // step
    flags = bytearray([1]) * (last + 1)
    flags[0] = 0
    for p in primes_through(math.isqrt(bound))[1:]:
        first = (-pow(step, -1, p)) % p
        if first <= last:
            flags[first::p] = bytes((last - first) // p + 1)
    return [step * k + 1 for k, flag in enumerate(flags) if flag]


def strong_prime_check(q):
    """Independent deterministic check for the odd q in the target progression."""
    assert 13 < q < 3_474_749_660_383
    odd = q - 1
    while odd % 2 == 0:
        odd //= 2
    for base in (2, 3, 5, 7, 11, 13):
        x = pow(base, odd, q)
        if x == 1:
            continue
        power = odd
        while x != q - 1:
            power *= 2
            if power >= q - 1:
                return False
            x = x * x % q
    return True


def witness(n, small_primes):
    """Since n = 1 mod 4, reciprocity gives (a/n) = (n/a) for odd prime a."""
    for a in small_primes:
        if a == 2:
            continue
        if n % a == 0:
            return a, False
        if pow(n, (a - 1) // 2, a) == a - 1:
            return a, pow(a, (n - 1) // 2, n) == n - 1
    raise ValueError("unlabelled candidate, extend the witness list")


def toy(m, s=10, bound=4096):
    d = 1 << m
    started = perf_counter()
    cases = [(r, (r << s) ** d + 1) for r in range(3 << (s - 2), 1 << s)]
    generated = perf_counter()
    small = primes_through(bound)
    divisors = [q for q in small if (q - 1) % (2 * d) == 0]
    prepared = perf_counter()
    direct = [all(n % q for q in small) for _, n in cases]
    divided = perf_counter()
    screened = [all(pow(r << s, d, q) != q - 1 for q in divisors) for r, _ in cases]
    sieved = perf_counter()
    assert screened == direct
    labels = [witness(n, small) for _, n in cases]
    labelled = perf_counter()
    for (r, n), (a, prime), passes in zip(cases, labels, screened):
        if prime:
            assert passes
            # Check the same certificate by splitting the exponent explicitly.
            x = pow(a, r ** d, n)
            for _ in range(s * d - 1):
                x = x * x % n
            assert x == n - 1
    replayed = perf_counter()
    hits = sum(prime for _, prime in labels)
    return {
        "m": m, "s": s, "B": bound, "candidates": len(cases),
        "bits": [cases[0][1].bit_length(), cases[-1][1].bit_length()],
        "trial_primes": len(small), "order_primes": len(divisors),
        "both_survivors": sum(screened), "primes": hits,
        "survivor_recall": 1 if hits else None,
        "gain_vs_raw": len(cases) / sum(screened) if hits else None,
        "gain_vs_direct": 1 if hits else None,
        "seconds": {
            "generate": generated - started, "prepare_primes": prepared - generated,
            "direct_sieve": divided - prepared, "order_sieve": sieved - divided,
            "label_all": labelled - sieved, "replay_primes": replayed - labelled,
        },
    }


def target():
    m, s = 22, 40
    d = 1 << m
    step = 2 * d
    lower, stop = 3 << (s - 2), 1 << s
    length = stop - lower
    log_sizes = [d * math.log(r << s) for r in (lower, stop - 1)]
    depths = (32, 35, 38)
    largest = 1 << max(depths)
    started = perf_counter()
    eligible = progression_primes(step, largest)
    sieved = perf_counter()
    check = [q for q in range(step + 1, largest + 1, step) if strong_prime_check(q)]
    assert eligible == check
    checked = perf_counter()
    rows = []
    for bits in depths:
        bound = 1 << bits
        primes = [q for q in eligible if q <= bound]
        excluded_upper = 0
        for q in primes:
            cycles, rest = divmod(length, q)
            excluded_upper += cycles * d + min(rest, d)
        minimum = length - excluded_upper
        assert minimum > 0
        conditional = [math.exp(0.5772156649015329) * math.log(bound) / size
                       for size in log_sizes]
        trials = [math.ceil(math.log(0.5) / math.log1p(-p)) for p in conditional]
        raw = math.ceil(max(trials) * (length + 1) / (minimum + 1))
        rows.append({
            "B_bits": bits, "admissible_primes": len(primes),
            "survivors_at_least": minimum, "sieve_gain_at_most": length / minimum,
            "heuristic_one_in": [1 / p for p in conditional], "heuristic_p50_tests": trials,
            "expected_raw_upper_for_larger_test_count": raw,
            "expected_sieve_squarings_upper": raw * m * len(primes),
            "years_if_26.11_days_including_one_replay": [
                (count + 1) * 26.11 / 365 for count in trials
            ],
        })
    return {
        "m": m, "s": s, "r_range_inclusive": [lower, stop - 1], "candidates": length,
        "digits": [math.floor(size / math.log(10)) + 1 for size in log_sizes],
        "bits": [math.floor(size / math.log(2)) + 1 for size in log_sizes],
        "progression_sieve_seconds": sieved - started,
        "independent_check_seconds": checked - sieved, "depths": rows,
    }


def deep_sieve():
    """Bound deeper sieves using a wide base interval; see structure.md."""
    m, s = 11, 81120
    d = 1 << m
    step = 2 * d
    prefix = progression_primes(step, 1 << 23)
    assert prefix == [q for q in range(step + 1, (1 << 23) + 1, step)
                      if strong_prime_check(q)]
    product = math.prod(Fraction(q - d, q) for q in prefix)
    assert product > Fraction(1, 2)
    # All independent sieve products and actual survival rates agree
    # within this absolute tolerance (Bonferroni, 62 and 63 terms).
    tolerance = Fraction(1, 10**20)
    discrepancy = Fraction(63, 1 << (s - 2 - 63 * 1023))
    assert discrepancy + Fraction(11**63, math.factorial(63)) < tolerance

    def inverse_product_cap(x, y):
        # Partial summation of Brun–Titchmarsh, followed by exp(u) <= 1/(1-u).
        u = Fraction(200, 69 * (y - 12)) + Fraction(11, (1 << (x - m)) - 1)
        assert 0 < u < 1
        return Fraction((y - 12) ** 2, (x - 12) ** 2) / (1 - u)

    floor = Fraction(1, 18000)
    assert product / inverse_product_cap(23, 1024) - tolerance > floor
    log_sizes = [d * (2 * s * math.log(2) + offset) for offset in (math.log(0.75), 0)]
    rows = []
    for start, stop in ((23, 40), (40, 84), (84, 1024)):
        incremental = inverse_product_cap(start, stop)
        ratio = incremental + (1 + incremental) * tolerance / floor
        raw_ratio = 1 / (product / inverse_product_cap(23, stop) - tolerance)
        density = math.exp(0.5772156649015329) * math.log(2) * stop
        trials = [math.ceil(math.log(0.5) / math.log1p(-density / size))
                  for size in log_sizes]
        rows.append({
            "from_bits": start, "to_bits": stop,
            "gain_upper_rounded_up": math.ceil(ratio * 1000) / 1000,
            "gain_vs_raw_upper_rounded_up": math.ceil(raw_ratio * 1000) / 1000,
            "heuristic_p50_tests": trials,
            "years_if_26.11_days_including_one_replay": [
                (count + 1) * 26.11 / 365 for count in trials
            ],
        })
    return {
        "m": m, "s": s, "log2_supply": s - 2,
        "digits": [math.floor(size / math.log(10)) + 1 for size in log_sizes],
        "primes_through_2_to_23": len(prefix), "prefix_product": float(product),
        "depths": rows,
    }


def main():
    start, cpu = perf_counter(), process_time()
    results = {"target": target(), "toy": [toy(m) for m in (2, 3, 4)],
               "deep_sieve": deep_sieve()}
    results["machine"] = {
        "platform": sys.platform, "architecture": platform.machine(),
        "python": platform.python_version(), "wall_s": perf_counter() - start,
        "cpu_s": process_time() - cpu,
        "max_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss *
                         (1 if sys.platform == "darwin" else 1024),
    }
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
