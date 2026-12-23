"""Directed and contiguous factor witnesses for the fixed 100-million-digit mask."""

import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
from hashlib import sha256
from math import isqrt
from pathlib import Path
import subprocess
from time import process_time

from structure import primes_through


N = 332_192_807
B = 1 << 28
LIMIT = 1 << 34
STEP = 1 << 14
SLOTS = 2*((LIMIT-B)//STEP)
TRIAL = primes_through(isqrt(LIMIT))
SMALL = {p: pow(2, -N, p) for p in TRIAL if 2 < p <= 257}
RECORD = Path(__file__).with_name("jacobi_factors.txt")


def progression(first, count, step):
    flags = bytearray([1])*count
    for q in TRIAL[1:]:
        offset = -first*pow(step, -1, q) % q
        if offset < count:
            flags[offset::q] = bytes((count-1-offset)//q+1)
    return (first+i*step for i, flag in enumerate(flags) if flag)


def proposals(sparse):
    if sparse:
        yield from progression(B+1, SLOTS//2, STEP)
        yield from progression(B+STEP-1, SLOTS//2, STEP)
    else:
        yield from progression(B+1, SLOTS, 2)


def prepare(sparse):
    counts = Counter()
    candidates = defaultdict(list)
    start = process_time()
    for p in proposals(sparse):
        counts["prime moduli"] += 1
        k = pow(2, -N, p)
        if k > B or k % 9 not in (3, 6):
            continue
        counts["in range"] += 1
        if any(k % q == r for q, r in SMALL.items()):
            continue
        candidates[k].append(p)
    print("sparse" if sparse else "contiguous", dict(counts), "to inspect", len(candidates),
          "CPU", process_time()-start)
    return candidates


def census(program, keys):
    result = subprocess.run([str(program.resolve()), "--inspect", *map(str, keys)],
                            text=True, stdout=subprocess.PIPE, check=True)
    assert "k mod 9 at 3 and 6 2590181 2588951 sum k 695030545541439" in result.stdout
    assert "primes 14630843 sum 1906816620981654" in result.stdout
    seen = {}
    for line in result.stdout.splitlines():
        if line.startswith("sieve "):
            print(line)
        fields = line.split()
        if len(fields) == 3 and fields[0] == "ordinary" and fields[1].isdigit():
            seen[int(fields[1])] = int(fields[2])
    assert set(seen) == keys
    return {k for k, active in seen.items() if active}


def discover(program):
    sparse = prepare(True)
    control = prepare(False)
    active = census(program, sparse.keys() | control.keys())
    return sorted({(k, p) for group in (sparse, control) for k in active for p in group.get(k, ())})


def audit(rows):
    assert rows and rows == sorted(set(rows))
    groups = {"sparse": set(), "control": set()}
    forced = defaultdict(set)
    levels = Counter()
    for k, p in rows:
        assert 1 <= k <= B and k % 9 in (3, 6)
        assert B < p < LIMIT and all(p % q for q in TRIAL[:bisect_right(TRIAL, isqrt(p))])
        assert k*pow(2, N, p) % p == 1
        assert k*pow(2, N, p*p) % (p*p) != 1
        assert p < B+2*SLOTS or p % STEP in (1, STEP-1)
        if p < B+2*SLOTS:
            groups["control"].add(k)
        if p % STEP in (1, STEP-1):
            groups["sparse"].add(k)
            # With p odd, v2(p^2-1) is one above the larger of the two valuations.
            square_gap = p*p-1
            a = (square_gap & -square_gap).bit_length()-2
            levels[a] += 1
            for t in range(14, a+1):
                forced[t].add(k)
    active = groups["control"] | groups["sparse"]
    print("distinct per arm", {g: len(keys) for g, keys in groups.items()},
          "overlap", len(groups["sparse"] & groups["control"]))
    print("witnesses, unique, remaining", len(rows), len(active), 5_179_132-len(active))
    print("sparse exact levels", sorted(levels.items()))
    print("forced unresolved by residue bits", [(t, len(keys)) for t, keys in sorted(forced.items())])
    if forced:
        k = min(forced[max(forced)])
        print("deepest example", k, [p for i, p in rows if i == k])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sieve", type=Path, help="fresh TF28 census using dyadic_sieve.c")
    args = parser.parse_args()
    if args.sieve:
        rows = discover(args.sieve)
    else:
        rows = [tuple(map(int, line.split())) for line in RECORD.read_text().splitlines()]
    audit(rows)
    data = "".join(f"{k} {p}\n" for k, p in rows).encode()
    if RECORD.exists():
        assert RECORD.read_bytes() == data
    else:
        with RECORD.open("xb") as output:
            output.write(data)
    print("sha256", sha256(data).hexdigest())


if __name__ == "__main__":
    main()

