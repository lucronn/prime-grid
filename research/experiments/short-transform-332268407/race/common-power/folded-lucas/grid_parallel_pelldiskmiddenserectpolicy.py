"""Compare adaptive prime sweeps and individual reports under independent shifts."""

from functools import cache
from itertools import combinations, product
from math import comb, prod
from pathlib import Path

from flint import arb, ctx, fmpz
from gmpy2 import gcd, mpz

from grid_parallel_pelldiskmiddenserectbalance import NEW, read_mask
from grid_parallel_pelldiskmiddenserectclass import digest
from grid_parallel_pelldiskmiddenserectcondition import branches


def policies(labels, primes, sweeps, reports):
    """Each live leaf counts successes among equally likely shift tuples."""
    targets = tuple(
        tuple(1 << (-pow(label, -1, p) % p) for p in primes) for label in labels
    )
    initial = tuple((1 << p) - 1 for p in primes)

    @cache
    def visit(available, state, budget, probes):
        best = max(
            prod(
                (allowed & ~bad).bit_count()
                for allowed, bad in zip(state, targets[idx])
            )
            for idx in available
        )
        if budget:
            for j, allowed in enumerate(state):
                if allowed.bit_count() < 2:
                    continue
                # Scanning p_j reveals its shift, including the no-strike cases.
                score = sum(
                    visit(
                        available,
                        state[:j] + (1 << v,) + state[j + 1 :],
                        budget - 1,
                        probes,
                    )
                    for v in range(primes[j])
                    if (allowed >> v) & 1
                )
                best = max(score, best)
        if probes and len(available) > 1:
            for idx in available:
                other = tuple(i for i in available if i != idx)
                score = sum(
                    visit(other, child, budget, probes - 1)
                    for child in branches(state, targets[idx])
                )
                best = max(score, best)
        return best

    all_labels = tuple(range(len(labels)))
    optimum = visit(all_labels, initial, sweeps, reports)
    states = visit.cache_info().currsize
    visit.cache_clear()
    successes = 0
    fixed = 0
    # Direct enumeration for both "any survivor" and "smallest primes first".
    for assignment in product(*(range(p) for p in primes)):
        viable = [
            k
            for k, u in enumerate(labels)
            if all((1 + u * t) % p for p, t in zip(primes[:sweeps], assignment))
        ]
        if viable:
            successes += 1
            u = labels[viable[0]]
            fixed += all(
                (1 + u * t) % p for p, t in zip(primes[sweeps:], assignment[sweeps:])
            )
    assert fixed * prod(primes[sweeps:]) == successes * prod(
        p - 1 for p in primes[sweeps:]
    )
    assert fixed <= optimum <= prod(primes)
    return fixed, optimum, states


def small():
    for primes in [(5, 7, 11), (7, 11, 13), (17, 19, 23)]:
        labels = [16**i * 81**j for i in range(3) for j in range(2)]
        for b, h in [(1, 0), (1, 1), (2, 1)]:
            print(primes, b, h, policies(labels, primes, b, h), prod(primes))


def geometry():
    # Every nonzero determinant <= limit divides a multiple in its upper half.
    n = 69 * 53
    largest = 1
    for d in range(n // 2 + 1, n + 1):
        common = gcd((mpz(1) << (4 * d)) - 1, mpz(81) ** d - 1)
        factors = fmpz(int(common)).factor()
        assert prod(int(q) ** int(e) for q, e in factors) == common
        for p, _ in factors:
            assert fmpz(p).is_prime()
            largest = max(largest, int(p))
    print("Largest possible determinant prime", largest)
    assert largest < 1 << 27
    short = 1
    for x in range(10):
        for y in range(-6, 7):
            if not x and y <= 0:
                continue
            delta = abs(16**x * 81 ** max(y, 0) - 81 ** max(-y, 0))
            factors = fmpz(delta).factor()
            assert prod(int(p) ** int(e) for p, e in factors) == delta
            for p, _ in factors:
                assert fmpz(p).is_prime()
                short = max(short, int(p))
    assert short < 1 << 27
    print("Largest possible short-gap prime", short)
    assert 16**69 * 81**53 < 2 ** (27 * 23)
    assert max(69 // 10, 53 // 7) + 1 == 8
    rows = read_mask(
        Path(__file__).with_name("grid_parallel_pelldiskmiddenserectbalance.bits")
    )
    assert digest(rows) == NEW
    labels = [16**i * 81**j for j in range(54) for i in range(70) if rows[j] >> i & 1]
    assert len(labels) == 307
    pair_limit = 0
    for x, y in combinations(labels, 2):
        reduced = abs(x - y) // int(gcd(x, y))
        pair_limit += (reduced.bit_length() - 1) // 27
    assert pair_limit == 278_582
    print("Positions and sum of collision bounds", len(labels), pair_limit)
    return pair_limit


def large(pair_limit):
    ctx.prec = 140
    z = 1 << 27
    capacity = 8 * 320 * 10**9 * 31_557_600
    log2 = arb(2).log()
    high = 72 * log2
    low = 27 * log2
    assert (1 << 72) / high - z > capacity
    ratio = (high + arb("0.2") / high) / (low - arb("0.2") / low)
    fail = arb("0.626")
    assert 1 - 1 / ratio < fail
    print("Mertens ratio and one-label failure upper bounds", ratio, 1 - 1 / ratio)
    for h in [0, 14, 769]:
        cap = h * 4 * 8191 * arb(6).log() / low
        assert cap < 2**22
        premium = arb("1.51012") * h / ((z - h - 1) * low)
        for b in [10**12, capacity]:
            gain = (premium + cap / (z + 2 * b)).exp()
            assert ratio * gain < arb("2.669")
            print("Reports and sweeps, upper over smallest-prime factor", h, b, gain)
    for r in [1, 14]:
        m = 307 - r + 1
        upper = comb(307, m) * fail**m * (pair_limit * (fail**-8 - 1) / z).exp()
        assert upper < arb("6e-38")
        print("Targets and failure ceiling", r, upper)
    print(
        "modeled upper for 14 and 769 with 2.669 fold",
        14 * arb("1.447443e-7") * arb("2.669"),
        769 * arb("1.447443e-7") * arb("2.669"),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this replay")
    small()
    large(geometry())
