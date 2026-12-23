"""Replay the oriented character test and exact odd-power exclusions."""

from collections import Counter
import json
from math import prod
import platform
import resource
import sys
from time import perf_counter, process_time

from structure import primes_through, progression_primes, strong_prime_check


def factors(x, k):
    n = x ** (1 << k) + 1
    rest = n
    step = 2 << k
    q = step + 1
    result = Counter()
    # Every prime factor has this form. Composite divisors have already
    # lost their smaller prime factors when this scan reaches them.
    while q * q <= rest:
        while rest % q == 0:
            result[q] += 1
            rest //= q
        q += step
    if rest > 1:
        result[rest] += 1
    assert prod(q ** e for q, e in result.items()) == n
    return result


def jacobi(a, n):
    sign = 1
    a %= n
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                sign = -sign
        if a % 4 == n % 4 == 3:
            sign = -sign
        a, n = n % a, a
    return sign if n == 1 else 0


def inspect_characters():
    counts = Counter()
    composite_example = None
    outside_example = None
    extra_prime_support = {}
    for k in range(1, 4):
        order = 2 << k
        for x in range(2, 65, 2):
            n = x ** (1 << k) + 1
            parts = factors(x, k)
            label = "prime" if parts.total() == 1 else "composite"
            counts[label] += 1
            if x % 4 == 0:
                counts[label + "_eligible"] += 1
            if x % 8 == 0:
                symbol = jacobi(x + 3, n)
                extra_prime_support.setdefault(f"{label}_{symbol}", [k, x, n])
            # g(x), valuation at 1-zeta. Omit g(zeta)=0.
            values = {"T": (x, 0), "2": (2, 1 << k), "T-1": (x - 1, 1),
                      "T+1": (x + 1, 1), "1+T+T^2": (1 + x + x*x, 0)}
            if k > 1:
                values["1+T^2"] = (1 + x*x, 2)
            for h in range(1, k + 2):
                m = 1 << h
                # The same cyclotomic root must orient every local sign.
                logs = {q: {pow(x, j * (order // m), q): j for j in range(m)}
                        for q in parts}
                for name, (value, valuation) in values.items():
                    residues = {q: logs[q][pow(value, (q-1)//m, q)] for q in parts}
                    code = sum(parts[q] * j for q, j in residues.items()) % m
                    if m == 2:
                        assert (-1)**code == jacobi(value, n)
                        counts["jacobi_checks"] += 1
                    if x % (2 * m):
                        if code not in (0, m // 2) and outside_example is None:
                            outside_example = dict(k=k, x=x, n=n, m=m, g=name, code=code)
                        continue
                    counts[label + "_symbols"] += 1
                    expected = (m // 2) * valuation * (x // (2 * m)) % m
                    assert code == expected
                    if code:
                        counts["minus_signs"] += 1
                    if not code and any(residues.values()):
                        counts["cancellations"] += 1
                        if composite_example is None and m >= 4 and len(parts) > 1:
                            composite_example = dict(k=k, x=x, n=n, m=m, g=name,
                                                     factors=parts, local_codes=residues)
    return dict(counts=counts, composite_example=composite_example,
                outside_2m=outside_example, T_plus_3_by_label_and_sign=extra_prime_support)


def first_root_at_least(lower, exponent, multiple):
    """Return the least y divisible by multiple with y**exponent >= lower."""
    left = 0
    right = 1 << ((lower.bit_length() + exponent - 1) // exponent)
    while left < right:
        mid = (left + right) // 2
        if (multiple * mid)**exponent < lower:
            left = mid + 1
        else:
            right = mid
    return left * multiple


def power_screen():
    start = perf_counter()
    low, high = 3 << 78, 1 << 80
    bases = {}
    for d in primes_through(79)[1:]:
        step = 1 << ((40 + d - 1) // d)
        lo = first_root_at_least(low, d, step)
        hi = first_root_at_least(high, d, step)
        for y in range(lo, hi, step):
            x = y**d
            assert low <= x < high and x % (1 << 40) == 0
            bases.setdefault(x, (d, y))
    formed = perf_counter()
    order = 1 << 23
    primes = progression_primes(order, 1 << 38)
    population = 1 << 38
    minimum = population - sum((order // 2) * ((population + q - 1) // q) for q in primes)
    sieved = perf_counter()
    assert minimum > len(bases)
    survivors = []
    trials = 0
    for x in sorted(bases):
        for q in primes:
            trials += 1
            if pow(x, order // 2, q) == q - 1:
                break
        else:
            survivors.append(x)
    end = perf_counter()
    x = survivors[0]
    d, y = bases[x]
    report = dict(unique_bases=len(bases), by_least_odd_prime_exponent=Counter(
                    d for d, _ in bases.values()), trial_primes=len(primes),
                trials=trials, extra_composites=len(survivors), survivors_at_least=minimum,
                max_fraction_removed=len(survivors) / minimum,
                example=dict(r=x >> 40, x=x, y=y, d=d),
                enumerate_s=formed-start, progression_s=sieved-formed, trial_s=end-sieved)
    return report, survivors


def crosscheck(screen, expected):
    # Include composite odd exponents, without binary searches.
    bases = {}
    for d in range(3, 80, 2):
        step = 1 << ((40 + d - 1) // d)
        y = step
        while y**d < 1 << 80:
            if y**d >= 3 << 78:
                bases.setdefault(y**d, (y, d))
            y += step
    assert len(bases) == screen["unique_bases"]
    # Check the example and independently generate the trial prime list.
    example = screen["example"]
    y = example["y"]
    assert y**3 == example["x"] == example["r"] << 40
    assert y**3 in bases
    primes = []
    for q in range((1 << 23) + 1, 1 << 38, 1 << 23):
        if strong_prime_check(q):
            primes.append(q)
    assert len(primes) == screen["trial_primes"]
    # A divisor forces -y^(2^22) to have order 1 or the odd prime d.
    survivors = []
    for x, (root, d) in bases.items():
        assert d in (3, 5, 7)
        for q in primes:
            residue = (-pow(root, 1 << 22, q)) % q
            if residue == 1 or ((q - 1) % d == 0 and pow(residue, d, q) == 1):
                break
        else:
            survivors.append(x)
    assert sorted(survivors) == expected
    return len(survivors)


if __name__ == "__main__":
    wall, cpu = perf_counter(), process_time()
    characters = inspect_characters()
    seconds = perf_counter() - wall
    screen, survivors = power_screen()
    check_start = perf_counter()
    screen["independent_survivors"] = crosscheck(screen, survivors)
    screen["crosscheck_s"] = perf_counter() - check_start
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print(json.dumps(dict(characters=characters, character_s=seconds, screen=screen,
                          python=platform.python_version(), platform=platform.platform(),
                          elapsed_s=perf_counter()-wall, cpu_s=process_time()-cpu,
                          peak_rss_bytes=rss if sys.platform == "darwin" else rss * 1024),
                     indent=2))
