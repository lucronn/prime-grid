"""Evaluate the first possible dyadic discrepancy for every 25-bit survivor."""

from hashlib import sha256
from math import ceil, log, log1p
from time import process_time

from proth_cm58band25 import FIRST, SIZE, U, ctx, fmpz, mask as prior, np, represented, segmented

LOW = 1 << 25
HIGH = 2*LOW
PRIOR = 13_332_059
PRIOR_HASH = "b4bece803856920e4d6a8831f06a32f8405de1d2767fc3a29fba83c3ca6565fd"
N = 12_824_929
MASK_HASH = "710aa43630b9c387c2318a065a97ea2b49c493c0cc663d34c8de8df92711baf8"


def check_primes(visited):
    """Require the independently sieved split primes to exhaust the recorded keys."""
    checked = 0
    for start in range(LOW, HIGH, 1 << 21):
        for p in segmented(start, start+(1 << 21)):
            p = int(p)
            key = (p-LOW)//2
            if fmpz(-58).jacobi(p) == 1:
                assert visited[key]
                visited[key] = 0
                checked += 1
            else:
                assert not visited[key]
    assert not any(visited)
    return checked


def discrepancies(live, verify):
    assert len(live) == SIZE == HIGH
    assert live.count(1) == PRIOR and sha256(live).hexdigest() == PRIOR_HASH
    counts = bytearray(SIZE)
    visited = bytearray((HIGH-LOW)//2) if verify else None
    split = raw = hits = 0
    repeats = []
    for p, b, c in represented(LOW, HIGH):
        scale = b*pow(2, U, p) % p
        inv = pow(6*scale, -1, p)
        left = (c-FIRST*scale)*inv % p
        right = (-c-FIRST*scale)*inv % p
        split += 1
        if verify:
            assert LOW < p < HIGH
            key = (p-LOW)//2
            assert not visited[key] and left != right
            visited[key] = 1
            # Verifying one root and the sum verifies both roots of the quadratic.
            factor = 29*pow(2, 2*U+1, p*p)
            assert (1+factor*(FIRST+6*left)**2) % p == 0
            assert (3*(left+right)+FIRST) % p == 0
        for r in (left, right):
            for i in range(r, SIZE, p):
                raw += 1
                if live[i]:
                    counts[i] += 1
                    hits += 1
                    if verify and (1+factor*(FIRST+6*i)**2) % (p*p) == 0:
                        repeats.append((i, p))
    if verify:
        assert check_primes(visited) == split
        print("Split primes, raw hits, incoming hits, repeats", split, raw, hits, repeats)
        hist = [counts.count(j) for j in range(max(counts)+1)]
        hist[0] -= SIZE-PRIOR
        assert sum(hist) == PRIOR and sum(j*c for j, c in enumerate(hist)) == hits
        print("Discrepancy histogram, SHA-256", hist, sha256(counts).hexdigest())
        for i in (58_853_637, 52_993_582):
            assert live[i] and counts[i] and (1+58*(FIRST+6*i)**2*pow(4, U, 33_554_473)) % 33_554_473 == 0
            print("Example", i, counts[i])
    return counts


def extend(live, verify=False):
    counts = discrepancies(live, verify)
    block = 1 << 20
    for start in range(0, SIZE, block):
        window = np.frombuffer(live, dtype=np.uint8, offset=start, count=block)
        values = np.frombuffer(counts, dtype=np.uint8, offset=start, count=block)
        window[values != 0] = 0
    remaining = live.count(1)
    assert remaining == PRIOR-SIZE+counts.count(0) == N
    assert sha256(live).hexdigest() == MASK_HASH
    if verify:
        tests = ceil(log(.5)/log1p(-1.78825/remaining))
        print("New, remaining, excluded, SHA-256", PRIOR-remaining, remaining, SIZE-remaining,
              sha256(live).hexdigest())
        print("Tests, T4-years, selection seconds per label",
              tests, ((tests+1)*2_300_000+1000)/31_536_000, 26_935_000/remaining)
    return live


def mask():
    return extend(prior())


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    live = prior()
    ready = process_time()
    print("Previous mask CPU", ready-start, flush=True)
    extend(live, True)
    print("New band and independent checks, total CPU", process_time()-ready, process_time()-start)
