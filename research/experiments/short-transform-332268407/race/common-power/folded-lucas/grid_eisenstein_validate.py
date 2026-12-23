"""Independently certify reported divisors on the 75-million Eisenstein grid."""
from argparse import ArgumentParser
from hashlib import sha256
from math import comb, isqrt, prod
from pathlib import Path
from resource import RUSAGE_CHILDREN, getrusage
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx, fmpz
from gmpy2 import mpz

from grid_eisenstein_angles import parameters
from grid_eisenstein_monomial import B
from grid_eisenstein_wheel import CUTOFF, M, product

SOURCE = Path(__file__).with_name("grid_eisenstein_150m.bin")
CUTOFFS = (76_000_000, 100_000_000, 125_000_000, 150_000_000)
FIRST_DIGEST = "39db3214aee6e6f3a5b8dd80e34e5f5c4610ad7c4538849a5cfb9a8a4ce2638b"
WITNESS_DIGEST = "10959fe52dd8736ac87b2df1ff4516dfa2495c74b6e47c6d311da390205403c5"
FINAL_DIGEST = "4b11f30ff916f35affd8ea6a03895692fc7303ee927839c2367f4d1e1ea86434"
K_DIGEST = "3ee40cacb32e701727f984220db9af7d5d496d4e85fe6bd557beaa1ee0c19161"


def read_records(path):
    """Records are little-endian uint32 triples a,b,q ordered by q, then a, b."""
    assert path.stat().st_size > 0 and path.stat().st_size % 12 == 0
    records = np.memmap(path, dtype="<u4", mode="r").reshape(-1, 3)
    assert sha256(records).hexdigest() == WITNESS_DIGEST
    a, b, q = records.T
    assert ((a & b & 1) == 1).all() and max(a.max(), b.max()) < 2*B
    assert CUTOFF < q[0] <= q[-1] <= CUTOFFS[-1]
    assert (q[1:] >= q[:-1]).all() and (q % 3 == 1).all()
    coordinates = (a.astype(np.uint64) << 32) | b
    assert ((q[1:] > q[:-1]) | (coordinates[1:] > coordinates[:-1])).all()
    starts = np.r_[0, np.flatnonzero(q[1:] != q[:-1])+1]
    primes = q[starts]
    assert all(fmpz(int(p)).is_prime() for p in primes)
    print("Witnesses, different primes, triple SHA-256", len(q), len(primes), WITNESS_DIGEST)
    return records, coordinates, starts, primes


def check_coordinates(records, split):
    """Recover d from each coordinate, then prove it is a permitted split-prime pair."""
    assert len(split) == 3259
    norms = np.empty(comb(len(split), 2), dtype=np.uint32)
    offset = 0
    for j, r in enumerate(split[:-1]):
        pairs = r*split[j+1:]
        norms[offset:offset+len(pairs)] = pairs
        offset += len(pairs)
    assert offset == len(norms)
    norms.sort()
    assert (norms[:-1] < norms[1:]).all()
    a, b = records[:, :2].astype(np.uint64).T
    d = (a*a+3*b*b)//4
    assert d.max() <= norms[-1]
    index = norms.searchsorted(d.astype(np.uint32))
    assert (norms[index] == d).all()
    return d, norms


def split_primes():
    """Sieve 6i+1 directly, starting each strike at p squared."""
    high = CUTOFFS[-1]
    keep = np.ones((high-1)//6+1, dtype=bool)
    keep[0] = False
    for p in range(5, isqrt(high)+1, 2):
        if fmpz(p).is_prime():
            keep[(p*p-1)//6::p] = False
    return np.flatnonzero(keep).astype(np.uint32)*6+1


def full_z(a_lcm, split):
    """Construct the entire prize-size Z from a second sieve."""
    f = product(split[(split > 2*B) & (split <= CUTOFF)].tolist())
    k = f*mpz(a_lcm)**2
    assert sha256(k.to_bytes((k.bit_length()+7)//8, "little")).hexdigest() == K_DIGEST
    return mpz(3)**M*k


def residues(primes, z):
    """Split Z modulo the trial primes with 64 divisors per leaf."""
    print("Z bits", z.bit_length())
    width = 64
    leaves = [mpz(prod(primes[i:i+width].tolist())) for i in range(0, len(primes), width)]
    levels = [leaves]
    while len(levels[-1]) > 1:
        layer = levels[-1]
        levels.append([prod(layer[i:i+2]) for i in range(0, len(layer), 2)])
    values = [z % levels.pop()[0]]
    del z
    while levels:
        children = levels.pop()
        values = [values[i//2] % child for i, child in enumerate(children)]
    result = np.empty(len(primes), dtype=np.uint32)
    for i, value in enumerate(values):
        start = i*width
        block = primes[start:start+width].tolist()
        result[start:start+width] = [int(value % p) for p in block]
    return result


def check_divisibility(records, d, starts, values):
    # dN = d + (Za)(Za+a). The right side stays below 2^55 after reducing Za.
    z = np.repeat(values, np.diff(np.r_[starts, len(records)]))
    a = records[:, 0].astype(np.uint64)
    q = records[:, 2]
    u = z*a % q
    assert ((d+u*(u+a)) % q == 0).all()


def check_coverage(records, norms, primes, values):
    """Enumerate signed b in a rectangle, including lines with no recorded hits."""
    minus_three = fmpz(-3)
    roots = np.fromiter((int(minus_three.sqrtmod(int(p))) for p in primes),
                        dtype=np.uint64, count=len(primes))
    q = primes.astype(np.uint64)
    assert ((roots*roots+3) % q == 0).all()
    slope = roots*(2*values.astype(np.uint64)+1) % q
    slope = slope*((2*q+1)//3) % q
    lines = np.column_stack((primes, slope.astype(np.uint32)))
    header = np.array([len(norms)], dtype=np.uint32).tobytes()
    source = Path(__file__).with_suffix(".cpp")
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"validate"
        run(["clang++", "-O3", "-std=c++17", "-Wall", "-Wextra", str(source),
             "-o", binary], check=True)
        result = run([binary], input=header+norms.tobytes()+lines.tobytes(),
                     stdout=PIPE, check=True)
    hits = np.frombuffer(result.stdout, dtype=np.uint32).reshape(-1, 3)
    a, b, q = hits.T
    assert np.array_equal(hits[np.lexsort((b, a, q))], records)
    print("Independent rectangle scan, lines and matching records", len(primes), len(hits))


def digest(coords):
    return sha256(coords.astype("<u8", copy=False)).hexdigest()


def summarize(records, coordinates, primes):
    previous, row, group = CUTOFF, 0, 0
    cumulative = np.empty(0, dtype=np.uint64)
    q = records[:, 2]
    original = np.unique(coordinates[q <= CUTOFFS[0]])
    assert len(original) == 15_436 and digest(original) == FIRST_DIGEST
    assert np.count_nonzero(q <= CUTOFFS[0]) == 15_441
    for high in CUTOFFS:
        end = q.searchsorted(high, side="right")
        groups = primes.searchsorted(high, side="right")
        selected = np.unique(coordinates[row:end])
        old_count = len(cumulative)
        cumulative = np.union1d(cumulative, selected)
        print("Interval (exclusive, inclusive), records, primes, positions, new, coordinate SHA-256",
              previous, high, end-row, groups-group, len(selected),
              len(cumulative)-old_count, digest(selected))
        print("Cumulative records, primes, positions, remaining, coordinate SHA-256",
              end, groups, len(cumulative), 21_235_644-len(cumulative), digest(cumulative))
        previous, row, group = high, end, groups
    assert len(cumulative) == 780_641 and digest(cumulative) == FINAL_DIGEST
    extra = np.setdiff1d(cumulative, original, assume_unique=True)
    print("New since 76M, coordinate SHA-256", len(extra), digest(extra))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for witness verification")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("path", nargs="?", type=Path, default=SOURCE)
    parser.add_argument("--coverage", action="store_true",
                        help="independently enumerate all trial lines and check for omissions")
    args = parser.parse_args()
    ctx.threads = 1
    start = process_time()
    records, coordinates, starts, primes = read_records(args.path)
    a_lcm, split, _, _, _ = parameters()
    d, norms = check_coordinates(records, split)
    all_split = split_primes()
    assert np.array_equal(split, all_split[all_split <= B])
    trial = all_split[all_split > CUTOFF] if args.coverage else primes
    index = np.searchsorted(trial, primes)
    assert np.array_equal(trial[index], primes)
    values = residues(trial, full_z(a_lcm, all_split))
    check_divisibility(records, d, starts, values[index])
    if args.coverage:
        check_coverage(records, norms, trial, values)
    summarize(records, coordinates, primes)
    children = getrusage(RUSAGE_CHILDREN)
    print("Verification CPU seconds", process_time()-start+children.ru_utime+children.ru_stime)


if __name__ == "__main__":
    main()
