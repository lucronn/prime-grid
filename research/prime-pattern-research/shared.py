"""Reproduce shared.md with standard-library Python 3.10+."""

from math import ceil, exp, isqrt, lcm, log, log1p, log2, log10, pi, sqrt
import json
import platform
import resource
import sys
import time


M = 332_192_804
SIZE = 2**27
YEAR_BITS = 320_000_000_000 * 8 * 365.25 * 86400


def multiplier(j):
    return 3 * (30 * j + 3)**2


def primes(limit):
    for p in range(2, limit + 1):
        if all(p % d for d in range(2, isqrt(p) + 1)):
            yield p


def survivor_count(m, size):
    """Inclusion-exclusion on forbidden index classes, with finite endpoints."""
    # Each term is sign * count of j congruent to r modulo modulus.
    terms = [(1, 0, 1)]
    for p in primes(97):
        power = pow(2, m, p)
        roots = [j for j in range(p) if (1 + multiplier(j) * power) % p == 0]
        expected = 2 if p > 5 and p % 3 == 1 else 0
        if len(roots) != expected:
            raise ArithmeticError("Incorrect number of local roots")
        if not roots:
            continue
        new = []
        for sign, r, modulus in terms:
            inverse = pow(modulus, -1, p)
            for root in roots:
                first = r + modulus * ((root - r) * inverse % p)
                if first < size:
                    new.append((-sign, first, modulus * p))
        terms.extend(new)
    return sum(sign * (1 + (size - 1 - r) // modulus) for sign, r, modulus in terms)


def replay_sieve():
    """An independent block bitmap, using the target polynomial in j directly."""
    span = 2**19
    classes = []
    for p in range(2, 98):
        if any(p % d == 0 for d in range(2, p)):
            continue
        width = ((span + p - 1) // p) * p
        mask = ((1 << width) - 1) // ((1 << p) - 1)
        for j in range(p):
            if (1 + 27 * pow(4, 166096402, p) * (10*j + 1)**2) % p == 0:
                classes.append((p, j, mask))
    full = (1 << span) - 1
    count = 0
    for start in range(0, SIZE, span):
        excluded = 0
        for p, j, mask in classes:
            excluded |= mask << ((j - start) % p)
        count += span - (excluded & full).bit_count()
    return count


def probable_prime(n):
    """Deterministic in the control range (< 2^64) using the first 12 bases."""
    d = n - 1
    while d % 2 == 0:
        d //= 2
    for base in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        residue = pow(base, d, n)
        if residue == 1:
            continue
        power = d
        while power < n - 1 and residue != n - 1:
            residue = residue**2 % n
            power *= 2
        if power == n - 1:
            return False
    return True


def controls(h):
    m = 2*h
    values = [1 + (multiplier(j) << m) for j in range(256)]
    if max(values) >= 2**64:
        raise ArithmeticError("Control size outside the strong-test guarantee")
    trial = list(primes(97))
    survivors = sum(all(n % p for p in trial) for n in values)
    if survivors != survivor_count(m, len(values)):
        raise ArithmeticError("Finite sieve disagreement")
    tested = hits = prime_count = 0
    for j, n in enumerate(values):
        prime = probable_prime(n)
        prime_count += prime
        if h == 2 and prime != all(n % d for d in range(2, isqrt(n) + 1)):
            raise ArithmeticError("Independent trial division disagrees")
        y = (30*j + 3) << h
        omega = ((3*y - 1) * pow(2, -1, n)) % n
        units = {sign * a % n for a in (1, omega, omega**2) for sign in (-1, 1)}
        residue = 5
        for t in range(m):
            if residue == 0 or residue in units:
                raise ArithmeticError(f"Torsion at h={h}, j={j}, t={t}")
            if t < m - 1:
                residue = residue**2 % n
        k = multiplier(j)
        if k < 2**m:
            tested += 1
            passed = pow(residue, k, n) == n - 1
            if passed != prime or passed != (pow(5, n // 2, n) == n - 1):
                raise ArithmeticError("Proth equivalence failed")
            hits += passed
    loss = sum(log2(n) for n in values) - log2(lcm(*values))
    if loss > overlap_bound(len(values)):
        raise ArithmeticError("Overlap estimate failed")
    return {"h": h, "primes": prime_count, "states": m * len(values),
            "eligible": tested, "eligible_primes": hits, "survivors97": survivors,
            "lcm_loss_bits": loss}


def overlap_bound(size):
    # Bound log2(product/lcm) by counting prime powers in dyadic bins.
    bins = (10*size).bit_length()
    return sum(2 * (size + 2**b) * (b + 1) for b in range(1, bins))


def bh_bounds(limit=10_000):
    factor = 15/4 * (3*sqrt(3)/pi) / ((1 + 1/2) * (1 + 1/5))
    for p in primes(limit):
        if p > 5:
            factor *= 1 - 1/(p-1)**2 if p % 3 == 1 else 1 + 1/(p*p - 1)
    error = 2 / (limit - 1)
    return [factor * exp(-error), factor * exp(error)]


def bandwidth(count, fanout, eisenstein):
    # A window uses w+1 states. Charge at most once for each candidate.
    scale = 2 if eisenstein else 1
    available = (M - scale)*count - overlap_bound(SIZE)
    if available <= 0:
        raise ArithmeticError("Use a larger pool for this coarse bound")
    best = 0
    for w in range(1, 101):
        denominator = 3*fanout*2**w + M*count
        bits = (available * 2**w + denominator - 1) // denominator
        writes = (M // (w + 1)) * ((bits + scale - 1) // scale)
        if writes > best:
            best, window = writes, w
    return {"steps": window, "write_years_lower": best / YEAR_BITS}


def main():
    start, cpu = time.perf_counter(), time.process_time()
    small = [controls(h) for h in (2, 6, 10, 14)]
    survivors = survivor_count(M, SIZE)
    replay = replay_sieve()
    if replay != survivors:
        raise ArithmeticError("Target bitmap disagrees with inclusion-exclusion")
    lo, hi = bh_bounds()
    max_log = M * log(2) + log(multiplier(SIZE - 1) + 1)
    probabilities = [lo * SIZE / (survivors * max_log),
                     hi * SIZE / (survivors * M * log(2))]
    count = ceil(log(0.5) / log1p(-probabilities[1]))
    degree_numerator = M*count - overlap_bound(SIZE) - 2 - 3*130
    degree_denominator = 3*(M+2)
    model = {
        "raw": SIZE, "survivors97": survivors, "bitmap_replay": replay,
        "digits": [1 + int(M * log10(2) + log10(multiplier(j))) for j in (0, SIZE-1)],
        "bh_constant_bracket": [lo, hi], "modeled_probability_per_survivor": probabilities,
        "modeled_median_optimistic": count,
        "t4_years_if_26_11_days_including_one_replay": (count + 1) * 26.11 / 365.25,
        "modeled_full_pool_chance": [1 - exp(survivors*log1p(-p)) for p in probabilities],
        "overlap_loss_upper_bits": overlap_bound(SIZE),
        "one_group_degree_lower_64_bit_coefficients":
            -(-degree_numerator // degree_denominator),
        "bandwidth": {
            r: {"rational": bandwidth(count, r, False),
                "eisenstein": bandwidth(count, r, True)}
            for r in (1, 2, 16, 32, 64, 128, 256)}
    }
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print(json.dumps({"controls": small, "target": model, "python": platform.python_version(),
                      "wall_s": time.perf_counter() - start, "cpu_s": time.process_time() - cpu,
                      "rss_mib": peak / (1024**2 if sys.platform == "darwin" else 1024)}, indent=2))


if __name__ == "__main__":
    main()
