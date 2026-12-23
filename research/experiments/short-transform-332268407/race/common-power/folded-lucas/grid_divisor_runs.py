"""Find every common prime divisor on consecutive Proth layers of the grid."""
from hashlib import sha256
from math import isqrt
from pathlib import Path
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np

from grid_companion_powers import viewer_sieve
from grid_proth_windows import exclusions, updated_mask
from grid_strip_holdout import small_primes
from mersenne_grid_selection import LAST, WIDTH
from principal_factorial_screen import remainder_tree
from proth_binary_interval import COUNT, LIMIT, offset
from proth_cm58wraplogarchive import prime_index
from proth_interval_archive import projector
from proth_interval_nodes import interval

CAP = (4*LIMIT-5)//3
DATA = Path(__file__).with_suffix(".u32le")
DIGEST = "6f13db875188e34d8a24a371af1603cdb08690efdc525c6498937738b65cd45c"


def primes():
    return prime_index(LIMIT+1, CAP+1, list(small_primes(isqrt(CAP)))[1:])


def grid_primes():
    # Odd positions in the exact region of the upper half of the viewer.
    count = (CAP-LIMIT)//2
    assert LIMIT < CAP < LAST and LIMIT+2 == CAP-2*(count-1)
    data = viewer_sieve(LAST, f"""
    process.stdout.write(primeProgression({CAP}, {count}, 2).reverse());
    """)
    assert len(data) == count
    q = LIMIT + 2 + 2*np.flatnonzero(np.frombuffer(data, np.uint8))
    assert np.array_equal(q, primes())
    print("Rows, strip limits (lower excluded), primes",
          (LAST-CAP)//WIDTH, (LAST-LIMIT-1)//WIDTH, LIMIT, CAP, len(q))
    return q


def read_table():
    data = DATA.read_bytes()
    if sha256(data).hexdigest() != DIGEST:
        raise ValueError("Unexpected divisor run table")
    q = primes()
    u = np.frombuffer(data, dtype="<u4").astype(np.int64)
    assert q.shape == u.shape and (u > 0).all() and (u < q).all()
    return q, u


def layer(q, u, t):
    # Reduce twice to keep even the largest power times its residue in 64 bits.
    scale = 1 << t
    a = q - (u * scale % q) * scale % q
    indices = np.flatnonzero((a <= LIMIT) & (a % 6 == 5))
    return indices, a[indices] // 6


def surviving(t):
    """Boolean label mask after this pass and all earlier layer-specific screens."""
    if not 0 <= t < 32:
        raise ValueError("Layer outside the 32-layer grid")
    if t == 0:
        return updated_mask()
    q, u = read_table()
    keep = np.ones(COUNT, dtype=bool)
    keep[layer(q, u, t)[1]] = False
    keys = exclusions()[:, 0]
    keep[keys[keys//COUNT == t] % COUNT] = False
    return keep


def summarize(q, u):
    prior = exclusions()[:, 0]
    original = updated_mask()
    counts = np.zeros(33, dtype=np.int64)
    streak = np.zeros(q.size, dtype=np.int32)
    pair_factors = np.zeros(q.size, dtype=bool)
    previous = np.zeros_like(q)
    matches = unique = fresh = following = 0
    most = 0
    longest = []
    layer_sizes = []
    for t in range(32):
        i, j = layer(q, u, t)
        matches += len(i)
        distinct = np.unique(j)
        unique += len(distinct)
        if t == 0:
            assert not original[distinct].any()
            print("Previously excluded layer zero", len(distinct))
            layer_sizes.append(int(original.sum()))
        else:
            earlier = np.unique(prior[prior//COUNT == t] % COUNT)
            overlap = len(np.intersect1d(distinct, earlier, assume_unique=True))
            fresh += len(distinct) - overlap
            layer_sizes.append(COUNT-len(distinct)-len(earlier)+overlap)
        labels = np.zeros_like(q)
        labels[i] = offset(j)
        present = labels != 0
        adjacent = (previous != 0) & present
        pair_factors |= adjacent
        predicted = (previous > 0) & (4*previous - 3*q >= 5)
        assert np.array_equal(predicted, adjacent)
        assert np.array_equal(labels[adjacent], (4*previous - 3*q)[adjacent])
        if t:
            repeats = np.unique(labels[adjacent]//6)
            following += len(np.setdiff1d(repeats, earlier, assume_unique=True))
        previous = labels
        counts += np.bincount(streak[~present], minlength=33)
        streak = (streak + 1)*present
        if streak.max() > most:
            most = int(streak.max())
            longest.clear()
        for r in np.flatnonzero(streak == most):
            longest.append((int(q[r]), t+1-most, int(q[r]-labels[r]) // 4**(most-1)))
    counts += np.bincount(streak, minlength=33)
    counts[0] = 0
    assert sum(k*int(c) for k, c in enumerate(counts)) == matches
    pairs = matches-int(counts.sum())
    print("Matches, unique, new exclusions, higher layers still open", matches,
          unique, fresh, sum(layer_sizes[1:]))
    print("Adjacent pairs, shared divisors, runs by length", pairs,
          int(pair_factors.sum()), counts[1:most+1].tolist())
    print("Distinct fresh positions reached from the preceding layer", following)
    print("Min and max survivors per higher layer", min(layer_sizes[1:]), max(layer_sizes[1:]))
    print("Longest, (q, initial t, initial q-a)", most, longest)
    return most, longest, layer_sizes


def replay():
    q = grid_primes()
    with TemporaryDirectory() as folder:
        project = projector(folder)
        start = process_time()
        u = project(q).astype(np.int64)
        print("Common projection CPU s", process_time()-start)
    y = interval()[1]
    assert np.array_equal(remainder_tree(q, y), u)
    assert ((u > 0) & (u < q)).all()
    most, longest, sizes = summarize(q, u)
    assert most == 6 and len(longest) == 4
    assert sizes[0] == 7149747 and sum(sizes[1:]) == 255797744
    p, first, distance = longest[0]
    for i in range(most):
        a = p - distance * 4**i
        t = first+i
        n = 1 + ((y // a) << (2*t))
        assert 5 <= a <= LIMIT and a % 6 == 5 and y % a == 0
        assert n % p == 0 and n % 24 == 17
        print("Full division, prime, layer, label, bits", p, t, a//6, n.bit_length())
    payload = u.astype("<u4").tobytes()
    print("Table digest", sha256(payload).hexdigest())
    if sha256(payload).hexdigest() != DIGEST:
        raise ValueError("Unexpected divisor run table")
    with TemporaryDirectory(dir=DATA.parent) as folder:
        temp = Path(folder)/DATA.name
        temp.write_bytes(payload)
        temp.replace(DATA)
    for t in (0, 1, first, first+most-1, 31):
        assert int(surviving(t).sum()) == sizes[t]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    start = process_time()
    replay()
    print("CPU s", process_time()-start)
