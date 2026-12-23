"""Exact primitive ternary prefixes and a one-sided binary search on the grid."""

from collections import Counter
from hashlib import sha256
from math import isqrt
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_record_ternary_witness import noncube
from grid_sphere_hurwitz import LETTERS
from grid_sphere_hurwitzcut import multiply, words
from grid_sphere_hurwitzproof import COUNT, NORMS, B, J, K, S, split, witness
from grid_strip_holdout import small_primes
from proth_diffusion_filter import PROOF, SETUP, YEAR


def survivors(k, b, limit):
    radius = isqrt(3 ** (2 * b + 1))
    live = np.ones(2 * radius + 1, dtype=np.bool_)
    scale = 3**b
    triggers = 0
    for p in small_primes(limit):
        if p % 12 not in (1, 11):
            continue
        root = int(fmpz(3).sqrtmod(p))
        shift = pow(2 * pow(3, k - b, p), -1, p)
        assert (root * root - 3) % p == 0 and root % p != 0
        for sign in (-1, 1):
            position = (sign * scale * root - shift) % p
            assert (
                12 * pow(9, k, p) - (1 + 2 * pow(3, k - b, p) * position) ** 2
            ) % p == 0
            live[(radius + position) % p :: p] = False
        triggers += 1
    return live, triggers


def left_size(count):
    """Reserve the largest strictly smaller power of two on the right."""
    return count - (1 << ((count - 1).bit_length() - 1))


def locate(labels, read):
    """Choose a candidate, given the parity of all primes through a signed j."""
    if not len(labels):
        return None
    left, right = 0, len(labels)
    while right - left > 1:
        middle = left + left_size(right - left)
        if read(int(labels[middle - 1])):
            right = middle
        else:
            left = middle
    return int(labels[left])


def opening_sizes(count):
    """Block lengths cut out along the all-even branch, including its last leaf."""
    groups = []
    while count > 1:
        groups.append(left_size(count))
        count -= groups[-1]
    return groups + [count]


def searches():
    tests = 0
    for count in range(1, 14):
        sizes = opening_sizes(count)
        for flags in range(1 << count):
            calls = []

            def read(upper, log=calls, mask=flags):
                log.append(upper)
                return (mask & ((1 << (upper + 1)) - 1)).bit_count() % 2

            j = locate(range(count), read)
            assert len(calls) <= (count - 1).bit_length()
            start = 0
            for size in sizes:
                if ((flags >> start) & ((1 << size) - 1)).bit_count() % 2:
                    assert start <= j < start + size and flags & (1 << j)
                    break
                start += size
            else:
                assert j == count - 1 and not flags & (1 << j)
            tests += 1
    print("Exhaustive search patterns", tests)


def palindromes(k):
    """Return traces and gcds for all reflection-fixed words at this level."""
    left = words(k)
    reflected = left.copy()
    normal = np.array([1, -2, 1])
    distance = left[:, 1:] @ normal
    assert np.all(distance % 3 == 0)
    reflected[:, 1:] -= (distance // 3)[:, None] * normal
    middle = np.array(LETTERS[0])
    product = multiply(multiply(left, middle), reflected)
    result = multiply(product, np.array([1, 1, 1, 1]))
    assert np.all((result * result).sum(axis=1) == 12 * 9**k)
    return abs(result[:, 0]), np.gcd.reduce(abs(result[:, 1:]), axis=1)


def checks():
    total = primes = false_marks = grids = successes = proofs = 0
    example = None
    for k in range(3, 11):
        traces, divisors = palindromes(k)
        all_hits = Counter(traces.tolist())
        primitive = Counter(traces[divisors == 1].tolist())
        for b in range(1, min(k, 5)):
            radius = isqrt(3 ** (2 * b + 1))
            live, _ = survivors(k, b, 97)
            labels = np.flatnonzero(live) - radius
            prefix = []
            parity = 0
            for j in range(-radius, radius + 1):
                t = abs(1 + 2 * 3 ** (k - b) * j)
                n = 12 * 9**k - t * t
                assert n > 97 and not fmpz(n).is_perfect_power()
                assert live[j + radius] == all(n % p for p in small_primes(97))
                prime = bool(fmpz(n).is_prime())
                assert primitive[t] % 2 == prime
                false_marks += int(all_hits[t] % 2 and not prime)
                parity ^= primitive[t] % 2
                prefix.append(parity)
                total += 1
                primes += prime
            queries = []

            def read(j, log=queries, bits=prefix, shift=radius):
                log.append((j, bits[j + shift]))
                return log[-1][1]

            choice = locate(labels, read)
            assert choice is not None
            n = 12 * 9**k - (1 + 2 * 3 ** (k - b) * choice) ** 2
            grids += 1
            if fmpz(n).is_prime():
                successes += 1
                if k >= 3 * b + 3 and k % 3 == 0:
                    p = next(p for p in NORMS if noncube(n, p))
                    assert split(k, b, choice, n, p) and witness(n, p, 2 * k // 3 + 1)
                    proofs += 1
                    example = (k, b, queries, choice, n, p)
    print("Reduced labels, primes, extra ordinary marks", total, primes, false_marks)
    print("Reduced grids, primes located, Lucas replays", grids, successes, proofs)
    print("Example k, b, replies, j, prime, norm", example)


def supply_checks():
    """Measure the decoder on sparse cases with exact, independently supplied bits."""
    from math import exp, log, prod

    from gmpy2 import gcd, is_probab_prime, mpz, primorial

    wheel = primorial(65536)
    summaries = []
    misses = []
    for b, start, stop, step in ((2, 48, 97, 3), (3, 144, 265, 3), (4, 456, 733, 12)):
        radius = isqrt(3 ** (2 * b + 1))
        total = survive = primes = nonempty = located = 0
        model = 0.0
        for k in range(start, stop, step):
            assert k % 3 == 0 and k >= 3 * b + 3
            scale = mpz(3) ** (k - b)
            top = 12 * mpz(9) ** k
            labels = []
            prefix = {}
            found = set()
            for j in range(-radius, radius + 1):
                n = top - (1 + 2 * j * scale) ** 2
                assert n > 65536
                total += 1
                if gcd(wheel, n) > 1:
                    continue
                labels.append(j)
                if is_probab_prime(n):
                    ell = next(
                        p
                        for p in range(7, 2000, 6)
                        if fmpz(p).is_prime() and noncube(int(n), p)
                    )
                    assert split(k, b, j, n, ell)
                    found.add(j)
                prefix[j] = len(found) % 2
            m = len(labels)
            assert m
            survive += m
            primes += len(found)
            nonempty += bool(found)
            if locate(labels, prefix.__getitem__) in found:
                located += 1
            elif found:
                start_index = 0
                occupied = []
                for size in opening_sizes(m):
                    stop_index = start_index + size
                    hits = len(found.intersection(labels[start_index:stop_index]))
                    assert hits % 2 == 0
                    if hits:
                        occupied.append((size, hits))
                    start_index = stop_index
                misses.append((k, b, sorted(found), occupied))
            mu = 4.1502728362 * (2 * radius + 1) / log(int(top))
            model += 1 - prod(
                (1 + exp(-2 * mu * size / m)) / 2 for size in opening_sizes(m)
            )
        summaries.append(
            (
                b,
                len(range(start, stop, step)),
                total,
                survive,
                primes,
                nonempty,
                located,
                round(model, 3),
            )
        )
    print(
        "Supplied b, grids, positions, survivors, primes, nonempty, located, expected",
        summaries,
    )
    print("Misses by k, b, prime indices and occupied blocks", misses)


def actual():
    ctx.prec = 128
    assert 3**17 < 332192880 < 3**18 and S == K - 15
    assert 3 * (S - 18) > 2 * K + 3
    start = process_time()
    live, events = survivors(K, B, 1 << 21)
    digest = sha256(np.packbits(live, bitorder="little")).hexdigest()
    assert digest == "70f2e7924e7a2cc632c7b3bb34a561260d325bed6117cd4cbc78e649f4489db7"
    labels = np.flatnonzero(live)
    labels -= J
    del live
    elapsed = process_time() - start
    n = len(labels)
    groups = opening_sizes(n)
    bits = (n - 1).bit_length()
    assert bits == 23 and len(groups) == bits + 1
    print("Primes with roots, excluded, remaining, CPU", events, COUNT - n, n, elapsed)
    print("First group lengths and final group", groups[:4], groups[-1])
    print("First cutoff and extremes", labels[groups[0] - 1], labels[0], labels[-1])
    # Validate full-size navigation without presuming any label is prime.
    rng = np.random.default_rng(1627)
    indices = np.concatenate(
        ([0, n - 1], np.cumsum(groups) - 1, rng.integers(n, size=4096))
    )
    for i in indices:
        calls = []

        def probe(bound, log=calls, target=labels[i]):
            log.append(bound)
            return bound >= target

        assert locate(labels, probe) == labels[i] and len(calls) <= bits
    print("Full-size singleton patterns", len(indices))
    # Uniform intensity per survivor, conditional on the local-density model.
    low = arb("0.8958675")
    failure = arb(1)
    for size in groups:
        failure *= (1 + (-2 * low * size / n).exp()) / 2
    print("Model lower selection", 1 - failure)
    print(
        "Per-query time budgets",
        [(YEAR - SETUP - 2 * scale * PROOF) // bits for scale in (3, 4)],
    )


if __name__ == "__main__":
    begin = process_time()
    searches()
    checks()
    supply_checks()
    actual()
    print("CPU seconds", process_time() - begin)
