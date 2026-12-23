"""Share one grid remainder across all 33 surviving neighborhood positions."""
from hashlib import sha256
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory
from time import process_time
from zlib import compress, decompress

import numpy as np
from flint import fmpz

from grid_proth_diagonal import FRESH, PAIR_SHA
from grid_proth_rising import remaining_mask
from grid_strip_holdout import small_primes
from mersenne_grid_selection import DIGEST, GRID, LAST, WIDTH, pixels
from principal_factorial_screen import remainder_tree
from proth_binary_interval import COUNT, LIMIT, offset
from proth_cm58wraplogarchive import prime_index
from proth_interval_archive import projector
from proth_interval_nodes import interval

SHIFTS = [1]+[sign*3**a for a in range(1, 17) for sign in (1, -1)]
TOP = ((LAST-LIMIT)//WIDTH//128)*128
END = LAST-TOP*WIDTH
BITS = Path(__file__).with_suffix(".bits.z")
MASK_SHA = "0b6e30a46bf4692af876fe1eacc305bdd6ae40bcfa7299c99ee08956e9774d6a"


def excluded_companions():
    """One word per original index. Bit k marks the exclusion at SHIFTS[k+1]."""
    data = decompress(BITS.read_bytes())
    if len(data) != 4*COUNT or sha256(data).hexdigest() != MASK_SHA:
        raise ValueError("Companion bitset verification failed")
    return np.frombuffer(data, dtype="<u4")


def read_grid():
    assert sha256(GRID.read_bytes()).hexdigest() == DIGEST
    assert END-128*WIDTH < LIMIT < END
    for y, rows in pixels():
        if y == TOP:
            q = END-np.flatnonzero(rows)[::-1]
            q = q[q > LIMIT]
            divisors = list(small_primes(8000))[1:]
            assert np.array_equal(q, prime_index(LIMIT+1, END+1, divisors))
            return q
    raise RuntimeError("Missing pixel strip")


def known():
    # Each recorded center divisor q gives Y mod q without evaluating Y.
    pairs = np.loadtxt(FRESH, delimiter="\t", dtype="<u4", skiprows=1, ndmin=2)
    assert sha256(pairs).hexdigest() == PAIR_SHA
    labels, q = pairs.astype(np.int64).T
    assert len(np.unique(q)) == len(q)
    return q, q-offset(labels)


def layers(q, y):
    """Return rows of [index, index into q] for each signed power."""
    r = q-y
    result = {}
    for a in range(17):
        if a:
            r = (r+((-r*(q % 3)) % 3)*q)//3
        for sign in ((1,) if a == 0 else (1, -1)):
            s = r if sign == 1 else q-r
            keep = np.flatnonzero((s <= LIMIT) & (s % 6 == 5))
            result[sign*3**a] = np.column_stack((s[keep]//6, keep)).astype("<u4")
    return result


def direct(q, y):
    """Check each offset independently by lifting the inverse of q."""
    pairs = {}
    for u in SHIFTS:
        # Compute 3^a inverse separately, solving s*u = -Y modulo q.
        # The inverse of q modulo |u| can also be used to recover s.
        mag = abs(u)
        lifted = y if u < 0 else q-y
        if mag > 1:
            # Newton lifting: each iteration doubles the known trits.
            v = q % 3
            modulus = 3
            while modulus < mag:
                modulus = min(mag, modulus*modulus)
                v = (v*(2-(q*v) % modulus)) % modulus
            lifted = (lifted+((-lifted*v) % mag)*q)//mag
        mask = (lifted % 6 == 5) & (lifted < LIMIT+1)
        pairs[u] = np.column_stack(((lifted[mask]-5)//6, np.flatnonzero(mask))).astype("<u4")
    return pairs


def summarize(label, q, residues, y, center):
    start = process_time()
    result = layers(q, residues)
    elapsed = process_time()-start
    independently = remainder_tree(q, y)
    assert np.array_equal(residues, independently)
    checks = direct(q, independently)
    counts = np.zeros(COUNT, np.uint8)
    multiplicity = np.zeros(len(q), np.uint8)
    digest = sha256()
    signed_totals = [0, 0, 0]
    print(label, "grid primes, min, max, layer CPU s", len(q), q.min(), q.max(), elapsed)
    for u, pairs in result.items():
        assert np.array_equal(checks[u], pairs)
        j, locations = pairs.astype(np.int64).T
        assert ((residues[locations]+u*offset(j)) % q[locations] == 0).all()
        assert (j < COUNT).all()
        assert len(locations) < 2 or (np.diff(locations) > 0).all()
        if u == 1:
            assert not center[j].any()
        # Include both columns so the digest specifies the actual divisors.
        digest.update(np.column_stack((j, q[locations])).astype("<u4").tobytes())
        unique = np.unique(j)
        counts[unique] += 1
        multiplicity[locations] += 1
        signed_totals[0 if u == 1 else 1 if u > 0 else 2] += len(unique)
    print(label, "matches, distinct center/positive/negative, total, pair SHA",
          int(multiplicity.sum()), signed_totals, int(counts.sum()), digest.hexdigest())
    print(label, "divisors by number of offsets", np.bincount(multiplicity).tolist())
    print(label, "centers by number of eliminated positions", np.bincount(counts).tolist())
    print(label, "companion eliminations at surviving centers", int(counts[center].sum()))
    i = int(np.argmax(multiplicity))
    example = [(u, int(rows[rows[:, 1] == i, 0][0])) for u, rows in result.items()
               if (rows[:, 1] == i).any()]
    assert len(set(j for u, j in example)) == len(example)
    assert all((y//offset(j) + u) % int(q[i]) == 0 for u, j in example)
    print(label, "most reused divisor", q[i], example)
    return result


def benchmark(project, primes):
    # Measure the same pass on the same primes, once for the center and once
    # for the entire neighborhood. Time only the screening stage.
    costs = [[], []]
    for test in (0, 1, 1, 0, 0, 1):
        start = process_time()
        residues = project(primes).astype(np.int64)
        if test:
            all_pairs = layers(primes, residues)
        else:
            s = primes-residues
            keep = np.flatnonzero((s <= LIMIT) & (s % 6 == 5))
            one = np.column_stack((s[keep]//6, keep)).astype("<u4")
        costs[test].append(process_time()-start)
    assert np.array_equal(all_pairs[1], one)
    single, many = map(median, costs)
    print("Central, all 33 median CPU s, relative throughput", single, many, 33*single/many)
    return residues


def save_companions(first, second):
    flags = np.zeros(COUNT, dtype="<u4")
    for bit, u in enumerate(SHIFTS[1:]):
        labels = np.union1d(first[u][:, 0], second[u][:, 0])
        flags[labels] |= np.uint32(1 << bit)
    assert int(np.bitwise_count(flags).sum()) == 1_205_585
    if sha256(flags).hexdigest() != MASK_SHA:
        raise ValueError("Unexpected companion exclusions")
    print("Excluded neighbors by center, SHA", MASK_SHA)
    with TemporaryDirectory(dir=BITS.parent) as folder:
        temp = Path(folder)/BITS.name
        temp.write_bytes(compress(flags, level=3))
        assert decompress(temp.read_bytes()) == flags.tobytes()
        temp.replace(BITS)
    assert np.array_equal(excluded_companions(), flags)


def replay():
    start = process_time()
    q = read_grid()
    center = remaining_mask()
    print("Rows, pixels above cutoff, actual remaining", TOP, END-LIMIT, int(center.sum()))
    with TemporaryDirectory() as folder:
        project = projector(folder)
        residues = benchmark(project, q)
    y = interval()[1]
    first = summarize("Pixel strip", q, residues, y, center)
    q2, r2 = known()
    second = summarize("Reused", q2, r2, y, center)
    combined = [len(np.union1d(first[u][:, 0], second[u][:, 0])) for u in SHIFTS]
    print("Distinct companion exclusions in both samples", sum(combined[1:]))
    save_companions(first, second)
    print("CPU s", process_time()-start)


if __name__ == "__main__":
    replay()
