"""Independent Eratosthenes replay of the two Proth populations through 200M."""

from hashlib import sha256
from math import gcd, isqrt, prod
from resource import RLIMIT_CPU, getrlimit, setrlimit
from time import process_time

import numpy as np
from flint import ctx
from gmpy2 import invert

from prime_thirteen_magic_scan_check import blocks, leaves, levels, multiply, reduce_tree


START, MIDDLE, END = 100_000_000, 150_000_000, 200_000_000
EXPONENT = 187_940_951
COUNT = 5_000_000
BASE = 100_000_000_014_933_623
DX, DA, DB = 30_030, 363_836_195_652_930, 445_167_407_594_910
GRID = np.array([scale*(BASE + DX*x + DA*a + DB*b)
                 for scale in (1, 4) for a in range(14)
                 for b in range(13) for x in range(13)], dtype=np.int64)
# For q coprime to DX, (q*table[q % DX]+1)//DX is the inverse of DX modulo q.
TABLE = np.array([(-pow(i, -1, DX)) % DX if gcd(i, DX) == 1 else 0
                  for i in range(DX)], dtype=np.int64)


def interval(start, end):
    """All primes in (start, end] by an odd-only segmented sieve."""
    assert 13 <= start < end <= END
    small = [p for block in blocks(3, isqrt(end)) for p in block]
    for left in range((start+1) | 1, end+1, 1 << 20):
        right = min(left+(1 << 20), end+1)
        keep = np.ones((right-left+1)//2, dtype=bool)
        for p in small:
            if p*p >= right:
                break
            first = max(p*p, left + (-left) % p)
            if first % 2 == 0:
                first += p
            keep[(first-left)//2::p] = False
        yield (left + 2*np.flatnonzero(keep)).tolist()


def reduce_blocks(start, end, exponent):
    """Reconstruct the wheel from odd prime blocks, then reduce F as a whole."""
    wheel = multiply(multiply(leaves(row)) for row in blocks(5, start))
    if start == START:
        assert wheel.bit_length() == 144_251_800 and wheel % 6 == 1
    tree = list(levels(multiply(leaves(row)) for row in interval(start, end)))
    residue = (wheel << exponent) % tree[-1][0]
    return reduce_tree(residue, tree)


def residues(primes, part):
    tree = list(levels(leaves(primes)))
    assert 0 <= part < tree[-1][0]
    pieces = reduce_tree(part, tree)
    return np.fromiter((int(pieces[j//64] % q) for j, q in enumerate(primes)),
                       dtype=np.int64, count=len(primes))


def replay(primes, f, count):
    """Solve for j and for all 364 horizontal coordinates, checking every strike."""
    assert count < primes[0] and 2*END**2 < 2**63 and 2*END < 2**31
    q = np.asarray(primes, dtype=np.int64)
    target = np.fromiter((int(invert(-v, p)) for v, p in zip(f.tolist(), primes, strict=True)),
                         dtype=np.int64, count=len(q))
    assert np.all((1 + f*target) % q == 0)
    inv_dx = (q*TABLE[q % DX] + 1)//DX
    assert np.all(DX*inv_dx % q == 1)
    # The two unscaled targets are -1/F and -1/(4F). For odd q, q is
    # its own inverse modulo 4, so adding the indicated multiple clears 4.
    fourth = (target + ((-target*q) % 4)*q)//4
    assert np.all((4*fourth - target) % q == 0)
    origin = BASE % q
    roots = [(v-origin)*inv_dx % q for v in (target, fourth)]
    j = roots[0]*(DX//6) % q
    assert np.all((1 + f*((origin + 6*j) % q)) % q == 0)
    selected = j < count
    line = np.column_stack((q[selected], j[selected]))

    assert DA % DX == DB % DX == DX % 6 == 0
    # Each coordinate satisfies x = root - a*(DA/DX) - b*(DB/DX) mod q.
    # Subtract two residues in signed 32 bits, adding q once on underflow.
    small_q = q.astype(np.int32)
    shifts = [(b*(DB//DX) % q).astype(np.int32) for b in range(13)]
    grid = []
    for board, root in enumerate(roots):
        for a in range(14):
            left = ((root - a*(DA//DX)) % q).astype(np.int32)
            for b, shift in enumerate(shifts):
                x = left - shift
                x += (x < 0)*small_q
                where = np.flatnonzero(x < 13)
                if len(where):
                    idx = 2366*board + 13*(13*a+b) + x[where]
                    p = q[where]
                    assert np.all((1 + f[where]*(GRID[idx] % p)) % p == 0)
                    grid.append(np.column_stack((p, idx)))
    return grid, line


def ordered(parts):
    if not parts:
        return np.empty((0, 2), dtype="<u4")
    hits = np.concatenate(parts).astype("<u4")
    hits = hits[np.lexsort((hits[:, 1], hits[:, 0]))]
    assert not np.any(np.all(hits[1:] == hits[:-1], axis=1))
    return hits


def report(label, parts, population):
    hits = ordered(parts)
    indices, positions = np.unique(hits[:, 1], return_index=True)
    first = hits[positions]
    assert np.array_equal(first[:, 1], indices)
    assert np.all(indices < population)
    early = int(np.count_nonzero(first[:, 0] <= MIDDLE))
    print(label, "events", len(hits), sha256(hits.tobytes()).hexdigest())
    print(label, "least", len(first), sha256(first.tobytes()).hexdigest())
    print(label, "distinct through 150M, new after, survivors",
          early, len(first)-early, population-len(first))


def small_control():
    """Compare roots with direct trial division of every reduced candidate."""
    start, end, exponent, count = 97, 389, 255, 83
    wheel = prod(i for i in range(5, start+1) if all(i % p for p in range(2, isqrt(i)+1)))
    factor = wheel << exponent
    primes, = interval(start, end)
    assert primes == [i for i in range(start+1, end+1)
                      if all(i % p for p in range(2, isqrt(i)+1))]
    part, = reduce_blocks(start, end, exponent)
    grid, line = replay(primes, residues(primes, part), count)
    for sites, found in ((GRID.tolist(), ordered(grid)),
                         (range(BASE, BASE+6*count, 6), ordered([line]))):
        direct = [(q, i) for q in primes for i, u in enumerate(sites) if (1+u*factor) % q == 0]
        assert np.array_equal(found, np.asarray(direct, dtype="<u4"))
        print("Control candidates, events", len(sites), len(direct))


def main():
    setrlimit(RLIMIT_CPU, (60, getrlimit(RLIMIT_CPU)[1]))
    ctx.threads = 1
    start = process_time()
    small_control()
    reduced = reduce_blocks(START, END, EXPONENT)
    print("Reconstruction CPU", process_time()-start, flush=True)
    prime_hash = sha256()
    seen = 0
    grid, line = [], []
    for primes, part in zip(interval(START, END), reduced, strict=True):
        prime_hash.update(np.asarray(primes, dtype="<u4").tobytes())
        seen += len(primes)
        rows, series = replay(primes, residues(primes, part), COUNT)
        grid.extend(rows)
        line.append(series)
    print("Prime count, SHA-256", seen, prime_hash.hexdigest())
    report("Grid", grid, len(GRID))
    report("List", line, COUNT)
    print("Total CPU", process_time()-start)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the checks")
    main()
