"""Test two new progression bands on the frozen ascending shift-four prefixes."""

from collections import defaultdict
from decimal import Decimal as D, localcontext
from hashlib import sha256
from math import prod

import numpy as np

from gfn_class_screen import collect_strikes
from gfn_progression_transfer import fold_hits, transfer_census
from gfn_shift_four import PLAN, SIZE
from structure import progression_primes


PREFIXES = (476057, 952272, 1428424, 1904399, 2380634, 2856688, 3332687, 3427946)
QUOTAS = (1_653_856, 1_670_641)
FIRST_SHA = "fefbb3ae472dfdf607ef878263494a0aa024e24d7b71f1e950555dd7d7c30c69"
SURVIVORS = (454326, 908806, 1363239, 1817561, 2272183, 2726370, 3180654, 3271642)


def freeze():
    """Freeze the original 3.6 million before removing their 41- and 42-bit hits."""
    lines, left, right, live, first = transfer_census()
    assert lines == ["TRANSFER 41 143056 6db38a81469650ba", "TRANSFER 42 139258 0301fe4ff034a0a5"]
    assert sha256(first).hexdigest() == FIRST_SHA
    keep = first[:PLAN.counts[-1]] == 0
    assert tuple(np.count_nonzero(keep[:n]) for n in PLAN.counts) == PREFIXES
    frozen = live[:len(keep)][keep]
    assert frozen.dtype == "<u8" and np.all(frozen[1:] > frozen[:-1])
    assert sha256(frozen).hexdigest() == "c3397e7b3f3ed92444fad476e0ef75727aa483e861d1cb2a787847d04f275af3"
    frozen.flags.writeable = False
    print("Frozen D, count and ascending LE u64 SHA256", len(frozen), sha256(frozen).hexdigest())
    return left, right, frozen


def direct_pairs(left, right, q):
    """Independent full join at a sampled prime using individual Python inverses."""
    columns = defaultdict(list)
    for j, y in enumerate(right):
        columns[-pow(16*y, -(1 << 23), q) % q].append(j)
    return [SIZE*i+j for i, x in enumerate(left) for j in columns.get(pow(x, 1 << 23, q), ())]


def strikes(left, right, frozen, primes):
    ranks = (1, 2, 3, 257, 1025, 8193, 16385, len(primes))
    sample = {primes[rank-1]: rank for rank in ranks}
    counts = {43: 0, 44: 0}
    hashes = {43: 0, 44: 0}
    checked = combined = 0

    def record(q, hits):
        nonlocal checked, combined
        bits = q.bit_length()
        counts[bits] += len(hits)
        hashes[bits] = fold_hits(hashes[bits], q, hits)
        if q in sample:
            assert hits.tolist() == direct_pairs(left, right, q)
            checked += len(hits)
            combined = fold_hits(combined, q, hits)
            print("Sample rank, q, k, count and fold", sample[q], q, q >> 24, len(hits),
                  f"{fold_hits(0, q, hits):016x}")

    first, raw = collect_strikes(frozen, primes, left, right, 4, "--shift-four-holdout",
                                 record_hits=record, timeout=60)
    assert first.dtype == "<u4" and raw == sum(counts.values())
    assert sha256(first).hexdigest() == "2b292654fbabae71456f50e6987cdeae32511be28e2e856a8d1fcdce8230d886"
    assert checked == 76 and combined == 0x6aee34a3fdd79700
    assert tuple(n-np.count_nonzero(first[:n]) for n in PREFIXES) == SURVIVORS
    assert np.all((first == 0) | ((first >= 1 << 18) & (first < 1 << 20)))
    print("All sampled pairs and fold", checked, f"{combined:016x}")
    for bits in (43, 44):
        print("HOLDOUT", bits, counts[bits], f"{hashes[bits]:016x}")
    print("First new k per frozen D, LE u32 SHA256", sha256(first).hexdigest())
    return first


def forecasts(primes):
    """Percentage removed among the candidates entering each interval."""
    predictions = []
    for start, end in ((42, 43), (43, 44), (42, 44)):
        band = [q for q in primes if 1 << start < q < 1 << end]
        ratio = D(100)*(end-start)/end
        local = 100*(1-prod(1-D(1)/(2*(q >> 24)) for q in band))
        predictions.append((ratio, local))
        print("Depths, prime count, depth and local forecasts %", start, end, len(band),
              round(ratio, 10), round(local, 10))
    return predictions


def compare(first, predictions):
    print("Original prefix (0 for fixed quota), frozen count, new 43, new 44, total removed, "
          "survivors, observed 43/44/cumulative %, cumulative errors in pp")
    accepted = True
    cutoffs = list(zip(PLAN.counts, PREFIXES, strict=True))
    cutoffs.extend((0, n) for n in QUOTAS)
    for old, n in cutoffs:
        removed = np.count_nonzero(first[:n])
        later = np.count_nonzero(first[:n] >= 1 << 19)
        earlier = removed-later
        observed = D(100)*earlier/n, D(100)*later/(n-earlier), D(100)*removed/n
        errors = [observed[2]-forecast for forecast in predictions[2]]
        limit = D(".10") if n == len(first) else D(".15")
        passed = max(map(abs, errors)) <= limit
        accepted &= passed
        print(old, n, earlier, later, removed, n-removed,
              *(round(x, 8) for x in (*observed, *errors)), "pass" if passed else "flag")
        if n == len(first):
            print("Cumulative pp above the 79-to-83 diagnostic",
                  round(observed[2]-D("4.1692243795"), 10))
    print("Holdout transfer accepted", accepted)
    return accepted


def holdout():
    if not __debug__:
        raise RuntimeError("enable the census and direct-power checks")
    left, right, frozen = freeze()
    all_primes = progression_primes(1 << 24, 1 << 44)
    primes = [q for q in all_primes if q > 1 << 42]
    assert len(primes) == 52_869 and sum(q < 1 << 43 for q in primes) == 17_728
    print("Progression primes LE u64 SHA256", sha256(np.asarray(primes, dtype="<u8")).hexdigest())
    predictions = forecasts(primes)
    first = strikes(left, right, frozen, primes)
    for bits in (43, 44):
        in_band = (first >= 1 << (bits-25)) & (first < 1 << (bits-24))
        index = int(np.argmax(in_band))
        d = int(frozen[index])
        q = (int(first[index]) << 24)+1
        assert q.bit_length() == bits
        assert next(p for p in all_primes if pow(16*d, 1 << 23, p) == p-1) == q
        print("Specimen bits, frozen rank, D, first q, residue", bits, index+1, d, q, q-1)
        live = frozen[(first == 0) | (first >= 1 << (bits-24))]
        print("Survivors, bits, count and ascending LE u64 SHA256",
              bits, len(live), sha256(live).hexdigest())
    return compare(first, predictions)


if __name__ == "__main__":
    with localcontext() as context:
        context.prec = 60
        if not holdout():
            raise SystemExit("holdout missed a preselected tolerance")
