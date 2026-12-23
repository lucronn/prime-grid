"""Measure screened exponents and verify the masks using independent progression solvers."""
from hashlib import sha256
from math import log, prod
from time import process_time

import numpy as np

from principal_relations import active_orders, index_pair, least_primes, prime_power_log
from principal_window import FIRST, FINAL_CUTOFF, prime_table, progression


LIMIT = 1 << 20
MID = (FIRST+1)//2
CUTS = (FINAL_CUTOFF, 2*FINAL_CUTOFF, LIMIT)
BASELINE = (
    "cb919856fa09f8770c392a1043a8ead2ee0e451c22cd3e7a99e63fd56a2ec38e",
    "b3812dba394f61f550ff250a4e0946f30c4ff73dcd6874b60a716a0670cad68e",
)


def summarize(steps, width, as_bytes):
    result = []
    for lower, upper in ((0, MID), (MID, FIRST)):
        counts = [0]*len(CUTS)
        digests = [sha256() for _ in CUTS]
        for start in range(lower, upper, width):
            size = min(width, upper-start)
            if as_bytes:
                live = bytearray([1])*size
            else:
                live = np.ones(size, dtype=np.bool_)
            for k, group in enumerate(steps):
                for first, period in group:
                    offset = (first-start) % period
                    if as_bytes:
                        if offset < size:
                            live[offset::period] = bytes(1+(size-1-offset)//period)
                    else:
                        live[offset::period] = False
                bits = np.frombuffer(live, dtype=np.uint8)
                counts[k] += int(np.count_nonzero(bits))
                digests[k].update(np.packbits(bits, bitorder="little").tobytes())
        result.append([(n, h.hexdigest()) for n, h in zip(counts, digests)])
    return result


def forecast(primes, steps, bands):
    """Model conditional survival by increasing exponent on the actual first-half mask."""
    cutoff = CUTS[bands-1]
    density = prod(1-1/q for q in primes if q <= cutoff)
    width = 1 << 21
    remaining = log(2)
    trials = 0
    for start in range(0, MID, width):
        size = min(width, MID-start)
        live = np.ones(size, dtype=np.bool_)
        for band in steps[:bands]:
            for first, period in band:
                live[(first-start) % period::period] = False
        exponents = FIRST+2*(start+np.flatnonzero(live))
        probabilities = 1/(density*(log(5)+exponents*log(2)))
        cumulative = np.cumsum(-np.log1p(-probabilities))
        position = int(np.searchsorted(cumulative, remaining))
        if position < len(exponents):
            trials += position+1
            print("model cutoff, tests for 50%, final exponent, seconds allowed per test",
                  cutoff, trials, int(exponents[position]), round(365*86400/trials, 5))
            return
        if len(exponents):
            remaining -= cumulative[-1]
            trials += len(exponents)
    raise AssertionError("The first interval did not reach the modeled median")


def run():
    start = process_time()
    primes = prime_table(LIMIT)
    table = least_primes(LIMIT)
    setup = process_time()-start
    steps, reference = [], []
    projected_work = direct_work = 0.0
    left = 0
    for right in CUTS:
        packet = [q for q in primes if left < q <= right]
        start = process_time()
        solved = {q: index_pair(q, h, prime_power_log(q, h, table))
                  for q, h in active_orders(packet, table).items()}
        split = process_time()
        check = {}
        for q in packet:
            hit = progression(FIRST, q)
            if hit:
                check[q] = hit
        end = process_time()
        assert solved == check
        steps.append(list(solved.values()))
        reference.append(list(reversed(check.values())))
        projected_work += split-start
        direct_work += end-split
        print("band, trial primes, progressions, projected and direct CPU s",
              left, right, len(packet), len(solved), round(split-start, 4),
              round(end-split, 4), flush=True)
        left = right
    start = process_time()
    output = summarize(steps, 1 << 22, False)
    split = process_time()
    check = summarize(reference, 6_000_000, True)
    end = process_time()
    assert output == check and tuple(block[0][1] for block in output) == BASELINE
    assert [block[-1] for block in output] == [
        (13_681_044, "ceaa036cde0d4833a9d8df4a4b8c545576f0fdf5f0611be071fc521631287c3c"),
        (13_682_448, "0d9d7cab1368138c7774706b17516551f2098e653a4712154d86cc1df8aa31ee"),
    ]
    print("prime and divisor table CPU s", round(setup, 4))
    print("logs CPU s", round(projected_work, 4), round(direct_work, 4))
    print("masks CPU s", round(split-start, 4), round(end-split, 4))
    for k, cutoff in enumerate(CUTS):
        print("factor cutoff, survivors", cutoff, sum(block[k][0] for block in output))
        for block in output:
            print(*block[k])
    for bands in (1, len(CUTS)):
        forecast(primes, steps, bands)


if __name__ == "__main__":
    run()
