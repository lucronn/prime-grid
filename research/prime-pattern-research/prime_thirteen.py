"""Full grid census, spacing prediction and leave-the-middle-out check."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from hashlib import sha256
from math import gcd, isqrt, log, sqrt
from pathlib import Path
from struct import pack
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx, fmpz

from prime_line_13 import START, GAP, END
from structure import primes_through

WIDTH = 32767
SIZE = (WIDTH**2+1)//2
RESIDUES = np.array([i for i in range(1, GAP) if gcd(i, GAP) == 1])
VIEWER_HASH = "79e6c99df85344bff73f326632a67db17464035481846dcbbc6f1a798ac62103"
MAX_M = (SIZE-1)//(12*GAP)


def prime_grid(lo, hi):
    """Segment consecutive odds and pack the surviving 5,760 columns."""
    base = (lo-1)//GAP*GAP
    rows = (hi-base+GAP-1)//GAP
    raw = np.zeros((rows, len(RESIDUES)//8), dtype=np.uint8)
    primes = primes_through(isqrt(hi))[1:]
    for first in range(0, rows, 128):
        length = min(128, rows-first)
        left = base+first*GAP+1
        mask = np.ones(length*(GAP//2), dtype=np.bool_)
        for p in primes:
            n = max(p*p, left+(-left % p))
            if n % 2 == 0:
                n += p
            mask[(n-left)//2::p] = False
        mask[:max(0, (max(3, lo)-left+1)//2)] = False
        mask[max(0, (hi-left)//2+1):] = False
        grid = mask.reshape(length, -1)[:, RESIDUES//2]
        raw[first:first+length] = np.packbits(grid, axis=1, bitorder="little")
    checksum = sha256(raw).hexdigest()
    print("Rows, packed prime count and hash", rows, np.bitwise_count(raw).sum(), checksum)
    if lo == 1:
        assert checksum == VIEWER_HASH
    return base, raw


def find(binary, lo, hi):
    before = process_time()
    base, raw = prime_grid(lo, hi)
    print("Sieve CPU seconds", round(process_time()-before, 4))
    hits = run([binary], input=pack("<I", len(raw))+raw.tobytes(),
               stdout=PIPE, check=True, timeout=90)
    hidden = {}
    complete = set()
    for line in hits.stdout.splitlines():
        kind, m, index, flag = line.split()
        r, col = divmod(int(index), len(RESIDUES))
        start, step = base+r*GAP+int(RESIDUES[col]), int(m)*GAP
        assert lo <= start < start+12*step <= hi
        pair = start, step
        if kind == b"H":
            assert pair not in hidden
            hidden[pair] = bool(int(flag))
        else:
            assert kind == b"C" and pair not in complete and flag == b"1"
            complete.add(pair)
    assert complete == {pair for pair, flag in hidden.items() if flag}
    for (a, d), middle in hidden.items():
        for j in range(13):
            assert bool(fmpz(a+j*d).is_prime()) == (middle or j != 6)
    exceptional = set()
    if lo == 1:
        for step in range(2310, (hi-13)//12+1, 2310):
            if all(fmpz(13+i*step).is_prime() for i in range(1, 13)):
                exceptional.add((13, step))
        print("Start 13, exceptional hits", sorted(exceptional))
    print("Complete regular, hidden center windows", len(complete), len(hidden))
    return complete, hidden, exceptional


def visible(a, d):
    dy = (d+WIDTH//2)//WIDTH
    dx = d-WIDTH*dy
    y, x = divmod(SIZE-a, WIDTH)
    return 0 <= x-12*dx < WIDTH and y >= 12*dy


def describe(hits):
    maximal = []
    memberships = Counter()
    for a, d in hits:
        if (a-d, d) in hits:
            continue
        length = 13
        while (a+(length-12)*d, d) in hits:
            length += 1
        maximal.append((length, a, d))
        memberships.update(a+i*d for i in range(length))
    assert sum(n-12 for n, _, _ in maximal) == len(hits)
    lengths = Counter(n for n, _, _ in maximal)
    print("Maximal lengths", sorted(lengths.items()), "total", len(maximal))
    print("Membership in distinct maximal runs", sorted(Counter(memberships.values()).items()))
    for k in range(13, max(lengths)+1):
        candidates = [(a+(k-1)*d, a, d) for n, a, d in maximal if n >= k]
        print("Earliest finish", k, min(candidates), "smallest step", min(d for _, _, d in candidates))
    print("Longest examples", sorted(row for row in maximal if row[0] == max(lengths))[:6])
    print("Width 32,767 visible", sum(visible(*row) for row in hits))
    print("Saved column multiplicities", [memberships[START+i*GAP] for i in range(13)])
    print("Same residue as saved line", sorted((n, a, d) for n, a, d in maximal if a % GAP == START % GAP))
    print("Per spacing top five", Counter(d for a, d in sorted(hits)).most_common(5))
    assert sum(visible(*row) for row in hits) == 58
    assert sum(a+12*d <= END for a, d in hits) == 7
    assert {a for a, d in hits if d == GAP} == {START}
    return sorted(maximal)


def spacing_weights(lo, hi, order):
    """Integrate after the change of variable x = exp(t)."""
    m = np.arange(1, MAX_M+1)
    nodes, quadrature = np.polynomial.legendre.leggauss(order)
    left = log(max(17, lo))
    half = (np.log(hi-12*m*GAP)-left)/2
    x = np.exp(left+half[:, None]*(nodes+1))
    terms = x.copy()
    for i in range(13):
        terms /= np.log(x+(i*GAP*m)[:, None])
    exposure = half*(terms @ quadrature)
    weights = exposure.copy()
    for p in primes_through(MAX_M):
        if p > 13:
            weights[p-1::p] *= (p-1)/(p-13)
    return exposure, weights


def scores(lo, hi, hits):
    exposure, weights = spacing_weights(lo, hi, 48)
    assert np.allclose(weights, spacing_weights(lo, hi, 80)[1], rtol=1e-11, atol=0)
    m = np.arange(1, MAX_M+1)
    observed = np.bincount([d//GAP for _, d in hits], minlength=MAX_M+1)[1:]
    top = MAX_M//10
    print("Steps, nonempty, total windows", MAX_M, np.count_nonzero(observed), observed.sum())
    for name, raw in [("Exposure", exposure), ("Spacing", weights)]:
        prob = raw/raw.sum()
        best = np.argsort(-prob, kind="stable")[:top]
        print(name, "top", top, "hits", observed[best].sum(), "predicted",
              round(len(hits)*prob[best].sum(), 3), "log score per window",
              round(observed @ np.log(prob)/len(hits), 6))
    for p in (17, 19, 23, 17*19, 17*23, 19*23):
        subset = m % p == 0
        mass = weights[subset].sum()/weights.sum()
        print("Factor, observed, predicted share, predicted count", p, observed[subset].sum(),
              round(mass, 6), round(mass*len(hits), 2))
    return observed


def centers(lo, hi, hidden):
    """Match positions within a column and a block, once per distinct target."""
    labels = {}
    used = set()
    for (a, d), flag in hidden.items():
        center = a+6*d
        assert labels.setdefault(center, flag) == flag
        used.update(a+i*d for i in range(13))
    groups = defaultdict(list)
    for n in labels:
        groups[(n//(512*GAP), n % GAP)].append(n)
    primes = primes_through(719)[6:]
    if lo > 719:
        survival = np.ones(MAX_M+1)
        controls = 1.0
        steps = np.arange(MAX_M+1)
        for p in primes:
            survival[steps % p != 0] *= (p-13)/(p-12)
            controls *= (p-1)/p
        expected = sum(survival[d//GAP] for a, d in hidden)
        print("Predicted 719 survivors by line and by column", expected, len(hidden)*controls)
    print("Distinct centers, prime, duplicates", len(labels), sum(labels.values()),
          len(hidden)-len(labels))
    stats = {13: Counter(), 719: Counter()}
    for (block, col), targets in groups.items():
        controls = [t for j in range(block*512, block*512+512)
                    if lo <= (t := j*GAP+col) <= hi and t not in used and t > 719]
        values = np.array(targets+controls, dtype=np.int64)
        nt = len(targets)
        # Independently check controls with FLINT before using the screen.
        flags = np.fromiter((fmpz(int(n)).is_prime() for n in values), dtype=np.bool_)
        assert list(flags[:nt]) == [labels[n] for n in targets]
        clear = np.ones(len(values), dtype=np.bool_)
        for limit in stats:
            if limit == 719:
                for p in primes:
                    clear &= values % p != 0
            positive = int(flags[:nt].sum())
            n = int(clear[:nt].sum())
            if not n:
                continue
            size = int(clear[nt:].sum())
            other = int(flags[nt:].sum())
            assert np.all(clear[flags]) and size > 0
            s = stats[limit]
            s["targets"] += n
            s["prime"] += positive
            s["controls"] += size
            s["control prime"] += other
            s["expected"] += n*other/size
            # Finite-population reference for permuting the labels in a cell.
            # Convert its variance to the scale of target - n*controls/size.
            total = size+n
            rate = (positive+other)/total
            s["variance"] += n*rate*(1-rate)*total**2/(size*(total-1))
    for limit, s in stats.items():
        delta = s["prime"]-s["expected"]
        print("Matching cut", limit, dict(s), "rate, control, ref SD",
              *(round(z, 6) for z in (s["prime"]/s["targets"], s["expected"]/s["targets"],
                                     delta/sqrt(s["variance"]))))
    return stats


def main():
    parser = ArgumentParser()
    parser.add_argument("--panels", nargs="+", type=int, choices=range(3), default=[0, 1, 2])
    parser.add_argument("--export", type=Path, help="Save the verified maximal runs in the first panel")
    args = parser.parse_args()
    ctx.threads = 1
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"grid"
        run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
             Path(__file__).with_suffix(".cpp"), "-o", binary], check=True, timeout=30)
        for panel in args.panels:
            lo, hi = panel*SIZE+1, (panel+1)*SIZE
            print("Interval", lo, hi)
            hits, hidden, extra = find(binary, lo, hi)
            if panel == 0:
                groups = describe(hits | extra)
                if args.export:
                    with args.export.open("w") as out:
                        print("length,first,step,last", file=out)
                        for n, a, d in groups:
                            print(n, a, d, a+(n-1)*d, sep=",", file=out)
            scores(lo, hi, hits)
            before = process_time()
            centers(lo, hi, hidden)
            print("Control CPU seconds", round(process_time()-before, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable exhaustive checks")
    main()
