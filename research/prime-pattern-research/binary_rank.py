"""Reproduce binary_protocol.md with Python 3.10+ and the standard library.

Each pool hashes lines 'N witness' in generation order. A positive witness
is a failed strong test base. A negative witness encodes -a in the proofs below.

For any prime divisor r of N = k*2^n + 1, a^((N-1)/2) = -1 implies that
2^n divides the order of a modulo r, hence r >= 2^n + 1.

For N = k*2^n - 1 take a root x of X^2-aX+1 over F_(r^2). A zero Lucas
trace at m = (N+1)/4 gives x^m + x^-m = 0. Then x^(2m) = -1, x^(4m) = 1,
so 2^n divides its order. Frobenius permutes the roots x and x^-1, hence
the order divides r-1 or r+1, and r >= 2^n - 1. In both families r is odd,
and we explicitly check that the bound exceeds sqrt(N), proving primality.
"""

from collections import Counter
from contextlib import contextmanager
from hashlib import sha256
import json
import math
import platform
import random
import resource
import sys
import time


SEED = 20261216
BLOCK = 4096
PRIMES = [p for p in range(3, 998, 2)
          if all(p % d for d in range(3, math.isqrt(p) + 1, 2))]
BASE = [p for p in PRIMES if p <= 97]
EXTRA = [p for p in PRIMES if p > 97]


@contextmanager
def timed(cost, phase):
    start = time.perf_counter()
    yield
    cost[phase] += time.perf_counter() - start


def features(k, n):
    reflected = int(f"{k:019b}"[::-1], 2)
    mask = (1 << 19) - 1
    rot3 = ((k << 3) & mask) | (k >> 16)
    rot5 = ((k << 5) & mask) | (k >> 14)
    return (k.bit_count(), (k ^ (k >> 1)).bit_count() - 1,
            (k ^ reflected).bit_count(), (k ^ rot3).bit_count(),
            (k ^ rot5).bit_count(), (k & n).bit_count())


def fit(training):
    covariance = [0.0] * 6
    variance = [0.0] * 6
    for rows, labels in training:
        fraction = sum(labels) / len(labels)
        for j, values in enumerate(zip(*rows)):
            mean = sum(values) / len(values)
            covariance[j] += sum((x - mean) * (y - fraction)
                                 for x, y in zip(values, labels))
            variance[j] += sum((x - mean) ** 2 for x in values)
    return [a / b for a, b in zip(covariance, variance)]


def composite_witness(value):
    """A failed strong test is a proof. Passing leaves the label open."""
    odd = value - 1
    twos = (odd & -odd).bit_length() - 1
    odd >>= twos
    for a in (2, 3, 5, 7, 11, 13, 17):
        residue = pow(a, odd, value)
        if residue in (1, value - 1):
            continue
        for _ in range(twos - 1):
            residue = (residue * residue) % value
            if residue == value - 1:
                break
        else:
            return a
    return None


def lucas_trace(parameter, index, modulus):
    """V_i = x^i + x^-i for x + x^-1 = parameter. Track V_i and V_(i+1)."""
    left, right = 2, parameter
    for bit in bin(index)[2:]:
        product = (left * right - parameter) % modulus
        if bit == "0":
            left, right = (left * left - 2) % modulus, product
        else:
            left, right = product, (right * right - 2) % modulus
    return left


def prime_certificate(value, sign):
    for a in range(2, 130):
        if sign == 1:
            if pow(a, (value - 1) // 2, value) == value - 1:
                return a
        elif lucas_trace(a, (value + 1) // 4, value) == 0:
            return a
    raise ArithmeticError(f"Unresolved candidate {value}")


def check_prime(value, sign, a, n):
    """Check order bounds independently via repeated squaring or a matrix."""
    k = (value - sign) >> n
    if (k << n) + sign != value or (2**n + sign)**2 <= value:
        raise ArithmeticError("Invalid size or exponent for certificate")
    if sign == 1:
        residue = pow(a, k, value)
        for _ in range(n - 1):
            residue = (residue * residue) % value
        return residue == value - 1

    # The companion matrix [[a,-1],[1,0]] has trace V_1 and determinant 1.
    u, v, w, z = 1, 0, 0, 1
    for bit in bin((value + 1) // 4)[2:]:
        u, v, w, z = ((u*u + v*w) % value, v*(u + z) % value,
                      w*(u + z) % value, (w*v + z*z) % value)
        if bit == "1":
            u, v, w, z = (a*u + v) % value, -u % value, (a*w + z) % value, -w % value
    return (u + z) % value == 0


def label(values, sign, n, cost):
    with timed(cost, "strong_tests"):
        witnesses = [composite_witness(value) for value in values]
        positives = [i for i, base in enumerate(witnesses) if base is None]
    with timed(cost, "prime_proofs"):
        for i in positives:
            witnesses[i] = -prime_certificate(values[i], sign)
    with timed(cost, "proof_rechecks"):
        for i in positives:
            if not check_prime(values[i], sign, -witnesses[i], n):
                raise ArithmeticError(f"Invalid proof for {values[i]}")
    return witnesses


def central_95(samples):
    ordered = sorted(samples)
    tail = (len(ordered) + 1) // 40
    return [ordered[tail - 1], ordered[-tail]]


def intervals(blocks, name):
    # Each tuple holds (survivors, primes, quota, model hits).
    rng = random.Random(f"{SEED}-{name}-bootstrap")
    ratios = []
    for _ in range(4999):
        draw = rng.choices(blocks, k=len(blocks))
        ratios.append(sum(h for _, _, _, h in draw) /
                      sum(q * p / m for m, p, q, _ in draw))
    rng = random.Random(f"{SEED}-{name}-permutations")
    draws = [0] * 1999
    for m, p, q, _ in blocks:
        labels = [1] * p + [0] * (m - p)
        for i in range(len(draws)):
            draws[i] += sum(rng.sample(labels, q))
    observed = sum(h for _, _, _, h in blocks)
    return {"bootstrap_95": central_95(ratios),
            "permuted_hits_95": central_95(draws),
            "permutation_p": (1 + sum(h >= observed for h in draws)) / 2000}


def run_pool(name, exponents, sign, multipliers, setup, model=None):
    training = []
    blocks = []
    evidence = sha256()
    prep, audit, rank, extension = Counter(), Counter(), Counter(), Counter()
    replay = {method: Counter() for method in ("binary", "random", "sieve997")}
    for n in exponents:
        with timed(prep, "generation"):
            ks = multipliers[(n - 19) * BLOCK : (n - 18) * BLOCK]
            raw = [(k << n) + sign for k in ks]
        with timed(prep, "sieve97"):
            survivors = [v for v in raw if all(v % p for p in BASE)]
        with timed(rank, "features"):
            rows = [features((v - sign) >> n, n) for v in survivors]
        block = {"n": n, "raw": len(raw), "survivors": len(survivors)}
        if model is not None:
            q = len(survivors) // 10
            with timed(rank, "inference_sort"):
                scores = [sum(x*b for x, b in zip(row, model["slopes"])) for row in rows]
                top = sorted(range(len(scores)), key=scores.__getitem__, reverse=True)[:q]
            with timed(extension, "sieve997"):
                deeper = [i for i, v in enumerate(survivors) if all(v % p for p in EXTRA)]
                if len(deeper) < q:
                    raise ArithmeticError("Insufficient extended sieve survivors")
            choices = {"binary": top, "random": range(q), "sieve997": deeper[:q]}
            block.update(quota=q, survivors997=len(deeper))

        witnesses = label(survivors, sign, n, audit)
        labels = [int(w < 0) for w in witnesses]
        block["primes"] = sum(labels)
        for v, w in zip(survivors, witnesses):
            evidence.update(f"{v} {w}\n".encode("ascii"))
        if model is None:
            training.append((rows, labels))
        else:
            for method, indices in choices.items():
                with timed(replay[method], "selection"):
                    selected = [survivors[i] for i in indices]
                checked = label(selected, sign, n, replay[method])
                if checked != [witnesses[i] for i in indices]:
                    raise ArithmeticError("Replay mismatch")
                block[method] = sum(w < 0 for w in checked)
        blocks.append(block)

    result = {"blocks": blocks, "sha256": evidence.hexdigest(),
              "preparation_s": prep, "all_labels_s": audit, "model_s": rank}
    if model is None:
        with timed(rank, "fit"):
            result["slopes"] = fit(training)
        result["training_s"] = sum(prep.values()) + sum(audit.values()) + sum(rank.values())
        return result

    sample = [(b["survivors"], b["primes"], b["quota"], b["binary"]) for b in blocks]
    primes = sum(p for _, p, _, _ in sample)
    expected = sum(q*p/m for m, p, q, _ in sample)
    result.update(expected_random_hits=expected, total_primes=primes,
                  total_tests=sum(q for _, _, q, _ in sample),
                  total_survivors=sum(m for m, _, _, _ in sample),
                  extension_s=extension, methods={}, **intervals(sample, name))
    for method, phases in replay.items():
        hits = sum(b[method] for b in blocks)
        seconds = setup + sum(prep.values()) + sum(phases.values())
        if method == "binary":
            seconds += model["training_s"] + sum(rank.values())
        if method == "sieve997":
            seconds += sum(extension.values())
        result["methods"][method] = {
            "hits": hits, "enrichment": hits / expected, "recall": hits / primes,
            "missed": primes - hits, "tests_s": phases, "end_to_end_s": seconds,
            "hits_per_s": hits / seconds}
    return result


def main():
    start = time.perf_counter()
    cpu = time.process_time()
    multipliers = list(range(2**18 + 1, 2**19, 2))
    random.Random(SEED).shuffle(multipliers)
    setup = time.perf_counter() - start
    train = run_pool("training", range(19, 27), 1, multipliers, setup)
    test = run_pool("primary", range(27, 36), 1, multipliers, setup, train)
    transfer = run_pool("transfer", range(36, 45), -1, multipliers, setup, train)
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print(json.dumps({
        "python": platform.python_version(), "platform": platform.platform(),
        "shuffle_s": setup, "training": train, "primary": test, "transfer": transfer,
        "wall_s": time.perf_counter() - start, "cpu_s": time.process_time() - cpu,
        "peak_rss_mib": peak / (1024**2 if sys.platform == "darwin" else 1024),
    }, indent=2))


if __name__ == "__main__":
    main()
