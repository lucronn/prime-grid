"""Test all 13-grid paths with short initial and repeating words at the prize exponent."""
from math import isqrt
from time import process_time

import numpy as np
from flint import fmpz, nmod_mat

from grid_thirteen_certificate import E
from grid_twist_thirteen import GRAM, MOVES, S, SEED

STEPS = np.array(MOVES)
SEEDS = {1: SEED, 2: S @ SEED}
DIGITS = 16
MOD = 3**DIGITS


def prefixes(limit):
    """Small exact vectors grouped by their final direction, with one sign per seed."""
    layers = [(np.empty((0, 3), dtype=np.int64), SEED[None, :], (S @ SEED)[None, :])]
    for _ in range(limit):
        layers.append(tuple(
            np.vstack([rows for i, rows in enumerate(layers[-1]) if i != d]) @ op.T
            for d, op in enumerate(STEPS)
        ))
    return layers


def cycles(length):
    """Cyclically legal words, with the final step fixed to B."""
    words = np.ones((1, 1), dtype=np.int8)
    for _ in range(length - 1):
        words = np.vstack([np.column_stack(((words[:, 0] + i) % 3, words)) for i in (1, 2)])
    words = words[words[:, 0] != 1]
    assert len(words) == (2**length + 2 * (-1)**length) // 3
    primitive = words
    for d in range(1, length // 2 + 1):
        if length % d == 0:
            primitive = primitive[np.any(primitive[:, d:] != primitive[:, :-d], axis=1)]
    return words, primitive


def power_rows(words, exponent):
    """Compute the first row of every complete cycle power modulo MOD."""
    products = np.broadcast_to(np.eye(3, dtype=np.int64), (len(words), 3, 3))
    for letters in words.T:
        products = (STEPS[letters] @ products) % MOD
    rows = np.zeros((len(words), 1, 3), dtype=np.int64)
    rows[:, :, 0] = 1
    while exponent:
        if exponent % 2:
            rows = (rows @ products) % MOD
        exponent //= 2
        if exponent:
            products = (products @ products) % MOD
    return rows


def scan(e, limit):
    k = (e - 5) // 2
    assert e % 2 == 1 and k >= 2 * limit
    layers = prefixes(limit - 2)
    counts = np.zeros(DIGITS + 1, dtype=np.int64)
    raw = 0
    deep = []
    base = pow(2, e, MOD) - 1
    for length in range(2, limit + 1):
        words, primitive = cycles(length)
        cached_power = None
        for s in range(limit - length + 1):
            power, extra = divmod(k - s, length)
            if power != cached_power:
                full = power_rows(primitive, power)
                cached_power = power
            rows = full
            for j in range(1, extra + 1):
                rows = (rows @ STEPS[primitive[:, -j]]) % MOD
            for d, vectors in enumerate(layers[s]):
                raw += len(vectors) * np.count_nonzero(words[:, -extra] != d)
                if not len(vectors):
                    continue
                keep = primitive[:, -extra] != d
                if s:
                    keep &= primitive[:, -extra-1] != d
                x = (rows[keep, 0, :] @ vectors.T) % MOD
                residues = (base - 13 * x**2) % MOD
                for i, j in np.argwhere(residues % 3**14 == 0):
                    deep.append((s, vectors[j], primitive[keep][i], int(x[i, j])))
                for r in range(DIGITS + 1):
                    counts[r] += residues.size
                    if not residues.size:
                        break
                    residues = residues[residues % 3 == 0] // 3
    return raw, counts, deep


def small_grid():
    """Generate every full path independently, then check all finite periodic descriptions."""
    e, limit = 29, 6
    paths = [(d, (), v) for d, v in SEEDS.items()]
    for _ in range((e - 5) // 2):
        paths = [(d, word + (d,), op @ v) for prev, word, v in paths
                 for d, op in enumerate(STEPS) if prev != d]
    total = 0
    expected = np.zeros(DIGITS + 1, dtype=np.int64)
    for d, word, v in paths:
        if d != 1:
            continue
        matches = sum(word[s+l:] == word[s:-l] for s in range(limit - 1)
                      for l in range(2, limit - s + 1))
        total += matches
        if matches:
            n = 2**e - 13 * int(v[0])**2
            expected += [n % 3**r == 1 % 3**r for r in range(DIGITS + 1)]
    raw, counts, _ = scan(e, limit)
    assert total == raw and np.array_equal(expected, counts)
    print("literal path check, encodings, unique", e, raw, counts[0])


def recover_prefix(v, length):
    directions = {(0, 0, 1): 0, (1, 0, 0): 1, (1, 1, 0): 2}
    reverse = []
    for _ in range(length):
        d = directions[tuple(v % 2)]
        reverse.append(d)
        v = STEPS[d] @ v
        assert np.all(v % 4 == 0)
        v = v // 4
    assert np.array_equal(v, SEED)
    return reverse[::-1]


def check_endpoints(deep):
    """Replay the two paths using FLINT matrices and find a small divisor independently."""
    assert len(deep) == 2
    primes = [p for p in range(3, 5000, 2) if fmpz(p).is_prime()]
    for s, vector, cycle, x in deep:
        prefix = recover_prefix(vector, s)
        power, extra = divmod((E - 5) // 2 - s, len(cycle))
        tail = list(cycle[len(cycle)-extra:])
        leading = prefix + tail

        def endpoint(modulus):
            ops = [nmod_mat(op.tolist(), modulus) for op in STEPS]
            v = nmod_mat(SEED[:, None].tolist(), modulus)
            for letter in leading:
                v = ops[letter] * v
            block = nmod_mat(np.eye(3, dtype=int).tolist(), modulus)
            for letter in cycle:
                block = ops[letter] * block
            a = int((block**power * v)[0, 0])
            return a, (pow(2, E, modulus) - 13 * a**2) % modulus

        assert endpoint(MOD)[0] == x
        p = next(p for p in primes if endpoint(p)[1] == 0)
        u, n = endpoint(p**2)
        assert 0 < n < p**2 and n % p == 0
        print("prefix, tail, cycle, power", *("".join("ABC"[i] for i in w)
                                               for w in (prefix, tail, cycle)), power)
        print("x and n mod 3^16", endpoint(MOD), "q, x and n mod q²", p, u, n)


def trapped_path():
    """Verify the invariant plane z = -3y and the two-coordinate recurrence."""
    a, b, c = STEPS
    q = b @ c @ a
    assert np.array_equal(q.T @ GRAM @ q, 64 * GRAM)
    # The plane 2a+b+6c=0 corresponds to z+3y=0 in the original coordinates.
    normal = np.array([2, 1, 6])
    assert np.array_equal(normal @ q, 8 * normal)
    assert normal @ SEED == 0
    assert np.all((q @ q + 3 * q + 64 * np.eye(3, dtype=int)) @ SEED == 0)
    v = SEED
    for expected in (1, 5, -79, -83, 5305):
        x, b, c = v
        y, z = x + 4 * c, x + 2 * b
        assert y == expected and z == -3 * y
        v = q @ v


def nearest_labels():
    """Check the largest legal x and the first represented and coprime x below it."""
    totals = np.zeros(3, dtype=int)
    for e in range(33, 128, 2):
        top = isqrt(2**e // 13)
        top -= 1 - top % 2
        found = False
        for x in range(top, top - 64, -2):
            n = fmpz(2**e - 13 * x**2)
            inert = [power for p, power in n.factor() if p % 8 in (5, 7)]
            if x == top:
                totals[0] += n.is_prime()
            if not found and all(power % 2 == 0 for power in inert):
                found = True
                totals[1] += n.is_prime()
            if not inert:
                totals[2] += n.is_prime()
                break
        else:
            raise AssertionError("No coprime representation in the inspected range")
    print("nearest, first represented, first coprime prime counts", totals.tolist())


if __name__ == "__main__":
    started = process_time()
    trapped_path()
    nearest_labels()
    small_grid()
    encodings, totals, records = scan(E, 18)
    print("encodings", encodings, "unique path counts", totals.tolist())
    assert totals[14] == 2 and totals[15] == 0
    check_endpoints(records)
    print("CPU seconds", round(process_time() - started, 4))
