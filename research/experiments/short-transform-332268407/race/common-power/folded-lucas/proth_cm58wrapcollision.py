"""Exact projections of short powers to a trial-prime band and a refreshed mask."""

from hashlib import sha256
from math import ceil, comb, log, log1p
from struct import pack
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from proth_cm58wrapheight import FIRST, M, SIZE, mask as initial_mask
from proth_cm58wraplcm import odd_exponent, residuals
from proth_diffusion_fareyboxzeros import hits, primes

HIGH = SIZE+(1 << 21)
BOUNDS = (71359, 169709)
N = 12_796_732
MASK_HASH = "0c17f4be64fb107351897ed32dc797dcdeb483c3dfe4c59f136f41ace467f23c"


def scan(live):
    rows = []
    band = primes(SIZE, HIGH).tolist()
    for p in band:
        for i in hits(p):
            if live[i]:
                rows.append((p, i))
    return len(band), rows


def remove(live, rows):
    for p, i in rows:
        assert SIZE < p < HIGH and fmpz(p).is_prime()
        assert (1+29*(FIRST+6*i)**2*pow(2, M, p)) % p == 0
        live[i] = 0
    assert live.count(1) == N and sha256(live).hexdigest() == MASK_HASH
    return live


def mask():
    live = initial_mask()
    return remove(live, scan(live)[1])


def probe(p, exponent):
    """First zero coordinate, or -1 if neither base meets minus one in time."""
    reduced = int(exponent % (p-1))
    for b, shift in ((3, 0), (2, 8)):
        x = pow(b, reduced, p)
        for j in range(8):
            if x == p-1:
                return shift+j
            x = x*x % p
    return -1


def measure(rows):
    for bound in (0, *BOUNDS):
        start = process_time()
        common = odd_exponent(bound) if bound else None
        built = process_time()
        counts = [0]*16
        chosen = set()
        for p, i in rows:
            exponent = common if bound else 29*(FIRST+6*i)**2
            j = probe(p, exponent)
            if j >= 0:
                counts[j] += 1
                chosen.add(i)
        done = process_time()
        eligible = len(chosen)
        if bound:
            eligible = sum(all(q <= bound for q, _ in fmpz(FIRST+6*i).factor()) for i in chosen)
        print("Y, first coordinates, hits, unique, in subset, build CPU, probe CPU",
              bound, counts, sum(counts), len(chosen), eligible, built-start, done-built)


def census(live):
    hist = np.zeros(180002, dtype=np.int64)
    for indices, residual in residuals(live):
        hist += np.bincount(np.minimum(residual, len(hist)-1), minlength=len(hist))
    total = hist.cumsum()
    n = live.count(1)
    assert int(total[-1]) == n
    for mean in ("1.78825", "1.5"):
        threshold = ceil(log(0.5)/log1p(-float(mean)/n))
        bound = int(np.searchsorted(total, threshold))
        selected = int(total[bound])
        p = arb(mean)/n
        assert (1-p)**threshold < arb(1)/2 < (1-p)**(threshold-1)
        chance = sum(comb(selected, r)*p**r*(1-p)**(selected-r) for r in range(1, 9))
        assert chance > arb(1)/2 and fmpz(bound).is_prime()
        print("Mean, needed, T4-years, Y, subset, D bits, modeled chance", mean, threshold,
              ((threshold+1)*2300000+1000)/31536000, bound, selected,
              odd_exponent(bound).bit_length(), chance.str(14))


def main():
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    live = initial_mask()
    before = live.count(1)
    loaded = process_time()
    count, rows = scan(live)
    scanned = process_time()
    remove(live, rows)
    verified = process_time()
    print("Before, primes, pairs, distinct indices, now live, excluded", before, count, len(rows),
          before-live.count(1), live.count(1), SIZE-live.count(1), flush=True)
    print("Load, scan, verify CPU", loaded-start, scanned-loaded, verified-scanned)
    print("Pairs, mask SHA-256", sha256(b"".join(pack("<II", *row) for row in rows)).hexdigest(),
          sha256(live).hexdigest())
    print("First and last pairs", rows[0], rows[-1])
    measure(rows)
    census(live)
    print("CPU", process_time()-start)


if __name__ == "__main__":
    main()
