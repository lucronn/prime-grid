"""How much can be learned about a hidden cell from the other strikes?"""

import argparse
import resource
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from math import gcd, log, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import is_prime, powmod

from grid_parallel_pelldiskmiddenserectsign import MASK, ROWS, A, D, M

COLUMNS = [s for s in range(18, 36) if s % 5]
PROBES = COLUMNS[::2]
TARGETS = COLUMNS[1::2]
Q = [q for q in range(36, 72) if fmpz(q).is_prime()]
CUT = 71
HIGH = 2048


def grid_probabilities(candidates, shift):
    score = np.ones((len(candidates), len(Q), len(TARGETS)))
    predicted_exclusions = 0
    for k in range(1, (HIGH - 1) // 12 + 1):
        p = 12 * k + 1
        if p <= CUT or not fmpz(p).is_prime():
            continue
        roots = [r for r in range(p) if (r * r - r + 1) % p == 0]
        a2 = np.array([pow(c << shift, 2, p) for c in candidates])
        hclass = np.array([pow(int(a), k, p) for a in a2])
        for t in {pow(r, k, p) for r in roots}:
            active = hclass == t
            compatible = [r for r in roots if pow(r, k, p) == t]
            shifts = np.array([u for u in range(1, p) if pow(u, k, p) == t])
            assert len(shifts) == k
            # Enumerate every legal shift and classify it by the probe table alone.
            X = (
                shifts[:, None]
                * np.array([pow(s, 12, p) for s in PROBES + TARGETS])
                % p
            )
            hits = (X * X - X + 1) % p == 0
            masks = hits[:, : len(PROBES)] @ (1 << np.arange(len(PROBES)))
            reads = np.bincount(masks)
            count = np.zeros((len(reads), len(TARGETS)), dtype=np.int64)
            np.add.at(count, masks, hits[:, len(PROBES) :])
            nonempty = reads > 0
            lookup = np.zeros((len(reads), len(TARGETS)))
            lookup[nonempty] = count[nonempty] / reads[nonempty, None]
            # The actual probe signatures come solely from the seven probe columns.
            observed = (
                a2[active, None, None]
                * np.array([[pow(q * s, 12, p) for s in PROBES] for q in Q])
                % p
            )
            signature = ((observed * observed - observed + 1) % p == 0) @ (
                1 << np.arange(len(PROBES))
            )
            assert np.all(reads[signature] > 0)
            conditional = lookup[signature]
            score[active] *= (1 - conditional) / (1 - len(compatible) / k)
            for col, s in enumerate(PROBES + TARGETS):
                assert {int(u) for u in shifts[hits[:, col]]} == {
                    r * pow(s, -12, p) % p for r in compatible
                }
            predicted_exclusions += int((conditional == 1).sum())
    print("predicted local exclusions", predicted_exclusions)
    return score


def reduced(choice):
    lower, shift = (8192, 164) if choice == "initial" else (16384, 168)
    # Fresh coefficient range disjoint from the character experiment.
    candidates = [
        c
        for c in range(lower, 2 * lower)
        if fmpz(c).is_prime()
        and pow(c << shift, 2, 5) == 4
        and ((c << shift) ** 4 - (c << shift) ** 2 + 1) % 13
    ]
    print(len(candidates), len(TARGETS), len(Q))
    assert 2 * (2 * lower * (max(Q) * max(TARGETS)) ** 6) ** 2 < 2**shift
    score = grid_probabilities(candidates, shift)
    strip = prod(p for p in range(13, HIGH + 1, 12) if fmpz(p).is_prime() and p > CUT)
    base = prod(p for p in range(13, CUT + 1, 12) if fmpz(p).is_prime())
    probeset = prod(p / (p - 1) for p in range(2, CUT + 1) if fmpz(p).is_prime())
    data = []
    for (i, j, u), weight in np.ndenumerate(score):
        v = Q[j] * TARGETS[u]
        x = ((candidates[i] << shift) * v**6) ** 2
        n = x * x - x + 1
        if gcd(n, base) > 1:
            continue
        truth = gcd(n, strip) == 1
        if not weight:
            assert not truth
        probability = probeset / log(n)
        hit = bool(truth and powmod(5, (n - 1) // 2, n) == n - 1)
        if hit:
            alternate = next(w for w in range(7, 500) if fmpz(w).jacobi(n) == -1)
            assert pow(alternate, (n - 1) // 2, n) == n - 1
        data.append((float(weight), candidates[i], v, truth, probability, hit))
    data.sort(key=lambda row: (-row[0], row[1], row[2]))
    print("score", data[0][0], data[-1][0])
    keep = [row for row in data if row[0]]
    live = [row for row in data if row[3]]
    total = sum(r[-1] for r in data)
    check = (
        len(candidates),
        len(data),
        len(keep),
        len(live),
        total,
        sum(r[-1] for r in keep[: len(keep) // 10]),
        sum(r[-1] for r in live[: len(live) // 10]),
    )
    if choice == "initial":
        assert check == (299, 16002, 13305, 9383, 206, 30, 29)
    else:
        assert check == (543, 28837, 23748, 16835, 353, 26, 26)
    print("Expected after equal coverage", total * (len(live) // 10) / len(live))
    for group in (data, keep, keep[: len(keep) // 10]):
        print(
            len(group),
            "open",
            sum(row[3] for row in group),
            "hits",
            sum(row[5] for row in group),
            "baseline",
            sum(r[4] for r in group),
            "predicted",
            sum(r[0] * r[4] for r in group),
        )
    print(
        "Equal coverage and its leading tenth",
        len(live),
        total,
        len(live) // 10,
        check[-1],
    )


def test_primes():
    found = 0
    for k in range((2**43 - 1) // M + 1, 2**44 // M):
        p = M * k + 1
        if k % 3 == 0 or not fmpz(p).is_prime():
            continue
        z = pow(A, D * k, p)
        if pow(z, 3, p) != (-1) ** k % p or pow(z, 2, p) == 1:
            continue
        root = {1: z, 2: -(z * z), 4: -z, 5: z**5}[k % 6] % p
        assert (root * root - root + 1) % p == 0 and pow(root, k, p) == z
        yield p, root
        found += 1
        if found == 64:
            return
    raise RuntimeError("short prime interval")


def actual_contacts():
    data = MASK.read_bytes()
    assert (
        sha256(data).hexdigest()
        == "b91904402307ce3e250b42dfc2973064056744caf1ce4cc540fa3f0274f7339f"
    )
    live = np.unpackbits(np.frombuffer(data, np.uint8), bitorder="little").reshape(
        len(ROWS), 6000
    )
    assert live.sum() == 4734622
    cols = [i for i in range(6000, 12000) if i % 257]
    first = [0] * 12000
    for i in range(2, 110):
        if first[i]:
            continue
        for v in range(i * i, 12000, i):
            first[v] = i
    result = []
    live_contacts = 0
    probed = transferred = nonempty = 0
    for p, r in test_primes():
        powers = [1] * 12000
        for i in range(2, 12000):
            f = first[i]
            powers[i] = powers[f] * powers[i // f] % p if f else pow(i, M, p)
        lookup = defaultdict(list)
        for s in cols[::2]:
            lookup[powers[s]].append(s)
        inverse_rows = [pow(q, -M, p) for q in ROWS]
        target = r * pow(A, -D, p) % p
        probes = [
            (i, s)
            for i, t in enumerate(inverse_rows)
            for s in lookup.get(target * t % p, ())
        ]
        observed = []
        for i, s in probes:
            y = pow(A * (s * ROWS[i]) ** 6, D, p)
            assert (y * y - y + 1) % p == 0
            if live[i, s - 6000]:
                observed.append((s, ROWS[i]))
        probed += len(probes)
        if probes:
            nonempty += 1
            row, probe = probes[0]
            local = powers[probe] * pow(ROWS[row], M, p) % p
            lookup.clear()
            for s in cols[1::2]:
                lookup[powers[s]].append(s)
            assert target == local
            found = [
                (i, s)
                for i, t in enumerate(inverse_rows)
                for s in lookup.get(local * t % p, ())
            ]
            transferred += len(found)
            for i, s in found:
                y = pow(A * (s * ROWS[i]) ** 6, D, p)
                assert (y * y - y + 1) % p == 0
                if live[i, s - 6000]:
                    observed.append((s, ROWS[i]))
                    live_contacts += 1
        if observed:
            result.append((p, observed))
    print(
        "tested through",
        p,
        "probes",
        probed,
        "nonempty",
        nonempty,
        "transfers",
        transferred,
    )
    print("total", sum(len(batch) for p, batch in result))
    print("live transfers", live_contacts)
    assert (p, probed, nonempty, transferred) == (8800989645313, 37, 28, 19)
    assert live_contacts == 16 and len(result) == 25
    assert (
        sum(len(batch) for p, batch in result)
        == 43
        == len({pair for _, batch in result for pair in batch})
    )
    # Recheck the live cells independently by the cubic relation in GMP.
    for p, batch in result:
        assert is_prime(p)
        for s, q in batch:
            x = powmod((2**403) * 61487 * 21523 * (s * q) ** 6, 6**7, p)
            assert x != p - 1 and powmod(x, 3, p) == p - 1
    return result


def probability_bound():
    K = (2**40 - 1) // M
    period = 3 * 5 * 7 * 11 * 13
    weight = sum(
        (4 if k % 3 == 0 else 1)
        for k in range(1, period + 1)
        if gcd(1 + M * k, period) == 1
    )
    assert (K, period, weight) == (654620, 15015, 17280)
    bound = Fraction(2, K - 1)
    mean = (
        (2 * 5976 + 3 * 40)
        * weight
        * Fraction(K + 1, K - 1)
        * (Fraction(1, (K + 1) ** 2) + Fraction(1, period * (K + 1)))
    )
    mu = arb(mean.numerator) / mean.denominator
    step = arb(bound.numerator) / bound.denominator
    x = arb("1.024").log() - mu
    assert x > 0
    chance = 4734622 * (-x * x / (2 * step * (mu + x / 3))).exp()
    assert chance < arb("7.72e-7")
    print("Mean, probability above 1.024", mu.str(12), chance.str(12))
    assert Fraction(1, 10**6) + 2271071 * Fraction(215, 10**9) * Fraction(
        1024, 1000
    ) < Fraction(1, 2)


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (8, 9))
    ctx.prec = 160
    parser = argparse.ArgumentParser()
    parser.add_argument("--panel", choices=("initial", "replication"))
    choice = parser.parse_args().panel
    started = process_time()
    if choice:
        reduced(choice)
    else:
        probability_bound()
        actual_contacts()
    print("CPU", process_time() - started)
