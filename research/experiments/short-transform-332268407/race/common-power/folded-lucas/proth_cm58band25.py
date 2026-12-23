"""A whole-pool first moment of new prime-factor incidences, checked against progressions."""

from collections import Counter
from hashlib import sha256
from math import ceil, log, log1p
from time import process_time

import numpy as np
from flint import ctx, fmpq, fmpz

from proth_cm58lowpart import FIRST, SIZE, U, MASK_HASH as PRIOR_HASH, N as PRIOR_N, mask as prior
from proth_diffusion_fareyboxzeros import primes as segmented
from proth_diffusion_fareydouble import primes as represented

LOW = 1 << 24
HIGH = 2*LOW


def record(live, verify):
    counts = bytearray(SIZE)
    roots = memoryview(bytearray(2*(HIGH-LOW))).cast("I") if verify else None
    nprimes = raw = incoming = 0
    repeated = []
    largest = (0, 0)
    for p, b, c in represented(LOW, HIGH):
        scale = b*pow(2, U, p) % p
        inv = pow(6*scale, -1, p)
        offset = FIRST*scale
        left = (c-offset)*inv % p
        right = (-c-offset)*inv % p
        assert left != right
        nprimes += 1
        if verify:
            key = (p-LOW)//2
            assert not roots[key]
            roots[key] = min(left, right)+1
        for r in (left, right):
            for i in range(r, SIZE, p):
                raw += 1
                if live[i]:
                    counts[i] += 1
                    incoming += 1
                    largest = max(largest, (p, i))
                    if verify:
                        rem = (1+29*(FIRST+6*i)**2*pow(2, 2*U+1, p*p)) % (p*p)
                        assert rem % p == 0
                        if rem == 0:
                            repeated.append((i, p))
    if verify:
        print("Split primes, raw incidences, incoming incidences, largest, square hits",
              nprimes, raw, incoming, largest, repeated, flush=True)
        checked = 0
        for p in segmented(LOW, HIGH):
            p = int(p)
            key = (p-LOW)//2
            if pow(-58, (p-1)//2, p) != 1:
                assert not roots[key]
                continue
            checked += 1
            d = -pow(29*pow(2, 2*U+1, p), -1, p) % p
            root = int(fmpz(d).sqrtmod(p))
            inv = pow(6, -1, p)
            first = (root-FIRST)*inv % p
            second = (-root-FIRST)*inv % p
            assert min(first, second)+1 == roots[key]
            assert (3*(first+second)+FIRST) % p == 0
        assert checked == nprimes
    return counts


def ranks(live, counts):
    """Associate each incoming hit with its rank in the previous survivor list."""
    selected = []
    values = []
    start = 0
    stride = 1 << 20
    for pos in range(0, SIZE, stride):
        block = np.frombuffer(live, dtype=np.uint8, count=stride, offset=pos)
        entries = np.frombuffer(counts, dtype=np.uint8, count=stride, offset=pos)
        hits = np.flatnonzero(entries)
        selected.append(start+np.searchsorted(np.flatnonzero(block), hits).astype(np.uint32))
        values.append(entries[hits])
        start += int(block.sum())
    assert start == PRIOR_N
    return np.concatenate(selected), np.concatenate(values)


def selected_primes(selected):
    """Use consecutive primes above 2^24 as tags in rank order."""
    tags = np.empty(len(selected), dtype=np.uint32)
    lo = LOW
    base = pos = 0
    while base < PRIOR_N:
        hi = lo+(1 << 22)
        values = segmented(lo, hi)
        stop = min(PRIOR_N-base, len(values))
        end = np.searchsorted(selected, base+stop)
        tags[pos:end] = values[selected[pos:end]-base]
        pos = end
        base += stop
        lo = hi
    assert pos == len(tags) and values[stop-1] < 1 << 29
    print("Last tag, largest selected", int(values[stop-1]), int(tags[-1]), flush=True)
    return tags


def combine(items, merge):
    """Balanced accumulation with logarithmically many live partial sums."""
    saved = {}
    for item in items:
        depth = 0
        while depth in saved:
            item = merge(saved.pop(depth), item)
            depth += 1
        saved[depth] = item
    items = iter(saved.values())
    result = next(items)
    for item in items:
        result = merge(result, item)
    return result


def moment(live, counts):
    start = process_time()
    selected, values = ranks(live, counts)
    tagged = selected_primes(selected)
    ready = process_time()
    # Independent of hit multiplicity, the denominator should be the product of the distinct tags.
    expected = combine((fmpz(int(p)) for p in tagged), lambda a, b: a*b)
    direct = process_time()
    series = (fmpq(int(v), int(p)) for v, p in zip(values, tagged, strict=True))
    value = combine(series, lambda a, b: a+b)
    done = process_time()
    assert value.q == expected
    print("Multiplicity histogram", sorted(Counter(map(int, values)).items()))
    print("Numerator and denominator bits", value.p.bit_length(), value.q.bit_length())
    print("CPU tags, product, first moment", ready-start, direct-ready, done-direct, flush=True)


def extend(live, verify=False):
    assert sha256(live).hexdigest() == PRIOR_HASH
    start = process_time()
    counts = record(live, verify)
    if verify:
        print("Sieve and checks CPU", process_time()-start, flush=True)
        moment(live, counts)
    array = np.frombuffer(live, dtype=np.uint8)
    array[np.frombuffer(counts, dtype=np.uint8) > 0] = 0
    remaining = live.count(1)
    digest = sha256(live).hexdigest()
    assert remaining == PRIOR_N-(SIZE-counts.count(0))
    if verify:
        tests = ceil(log(.5)/log1p(-1.78825/remaining))
        print("New, remaining, excluded, hash", PRIOR_N-remaining, remaining, SIZE-remaining, digest)
        print("Tests, years, seconds", tests, ((tests+1)*2300000+1000)/31536000, 26935000/remaining)
    return live


def mask():
    return extend(prior())


if __name__ == "__main__":
    ctx.threads = 1
    begin = process_time()
    live = prior()
    print("Prior CPU", process_time()-begin, flush=True)
    extend(live, True)
    print("CPU seconds", process_time()-begin)
