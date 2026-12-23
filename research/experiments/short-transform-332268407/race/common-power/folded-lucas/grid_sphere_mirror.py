"""Use the viewer's mirror matches to find shared divisors of two trial survivors."""
from collections import Counter
from hashlib import sha256
from math import gcd, isqrt
from pathlib import Path
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_sphere_tree import viewer
from grid_strip_holdout import small_primes
from grid_translate_family import R, B, E, J, COUNTS, LIMIT, direct_flag
from mersenne_grid_selection import LAST, WIDTH

CENTER = 3*7*17*23
CENTERS = np.arange(CENTER-90, CENTER+91, 6)
MIN_GAP_POWER = 7
THRESHOLD = 1 << 34
RECORDS = Path(__file__).with_suffix(".tsv")


def visual(e, stop):
    """Read both copies of each actual grid cell and score the same offsets at 31 axes."""
    power = 1 << e
    radius = isqrt(power)
    z = np.arange(1, radius+1, 2)
    labels = z[(z % 3 != 0) & (power-z*z <= LAST)]
    seen = np.full(radius+1, 255, np.uint8)
    seen[labels] = viewer(e, labels)
    reference = np.array([fmpz(power-int(t)**2).is_prime() for t in labels], np.uint8)
    assert np.array_equal(seen[labels], reference)

    offsets = np.arange(2, stop+1, 2)
    offsets = offsets[offsets % 3 != 0]
    coords = np.stack([CENTERS[:, None]-offsets, CENTERS[:, None]+offsets])
    assert coords.min() > 0 and coords.max() <= radius
    n = power-coords*coords
    primes = seen[coords]
    assert primes.max() == 1
    keep = np.ones_like(n, bool)
    at = len(CENTERS)//2
    for q in (7, 17, 23):
        assert np.array_equal(n[0, at] % q, n[1, at] % q)
        keep &= n % q != 0
    assert (primes <= keep).all()
    eligible = (keep[0] & keep[1]).sum(axis=1)
    pairs = (primes[0] & primes[1]).sum(axis=1)
    others = CENTERS != CENTER
    assert pairs[at] > pairs[others].max()
    assert pairs[at] == {29: 158, 27: 87}[e]
    print("Viewer exponent, offsets, winning pairs, best other, average other",
          e, len(offsets), pairs[at], pairs[others].max(), pairs[others].mean())
    print("Surviving pairs, pooled other pairs and survivors, conditioned rates",
          eligible[at], pairs[others].sum(), eligible[others].sum(),
          pairs[at]/eligible[at], pairs[others].sum()/eligible[others].sum())
    first = np.flatnonzero(primes[0, at] & primes[1, at])[0]
    numbers = n[:, at, first]
    print("First prime pair, offset, values, (row, column)", offsets[first], numbers,
          [divmod(LAST-int(value), WIDTH) for value in numbers])
    return offsets, primes, keep, pairs, eligible


def pair_gcd(r, b, u, v):
    """Both gcds use only small moduli, including when r is 166 million."""
    q = 2 << (2*b)
    diff = q-u*u
    left = pow(2, 2*r, u)*q-(1+pow(2, r, u)*(v-u))**2
    return gcd(left, u)*gcd(diff, 1+pow(2, r, diff)*v)


def divisor_scan(r, b, min_gap_power, threshold, stats):
    """Find every paired factor at the selected half-gaps, retaining single matches."""
    bound = isqrt(2 << (2*b))
    stride_mod3 = pow(2, r, 3)
    assert threshold > 2*bound and threshold % 2 == 0
    for k in range(min_gap_power, b+1):
        # Write u = 2^k t for odd t. Only the odd part of Q-u^2 matters.
        top = 2 << (2*(b-k))
        if top <= threshold:
            break
        for c in range(1, (top-1)//threshold+1, 2):
            # If (top-t^2)/c is a prime above the cutoff then c is odd.
            # Each odd t giving this divisor is in one of these progressions.
            stop = isqrt(top-c*threshold-1)+1
            for root in range(1, 2*c, 2):
                if (top-root*root) % c:
                    continue
                for t in range(root, stop, 2*c):
                    q = (top-t*t)//c
                    stats[k, "tested"] += 1
                    if not fmpz(q).is_prime():
                        continue
                    stats[k, "prime"] += 1
                    half = q//2
                    v = (half-pow(2, -r, q)) % q-half
                    u = t << k
                    if abs(v)+u <= bound:
                        stats[k, "inside"] += 1
                    labels = []
                    for root_label in (v-u, v+u):
                        j = (root_label+half) % q-half
                        if abs(j) <= bound and j % 2 and (1+stride_mod3*j) % 3:
                            labels.append(j)
                    if not labels:
                        continue
                    if len(labels) == 2:
                        stats[k, "eligible"] += 1
                    yield k, u, v, q, labels


def controls():
    """Check the exact gcd on all small pairs, and the complete shared-prime list."""
    total = shared = 0
    for b in range(4, 10):
        r = 2*b+3
        top = 2 << (2*b)
        bound = isqrt(top)
        threshold = 1 << (b+2)
        by_label = [(j, top*(1 << (2*r))-(1+(j << r))**2)
                    for j in range(-bound, bound+1) if j % 12 in COUNTS]
        expected = set()
        for i, (left, n) in enumerate(by_label):
            for right, m in by_label[i+1:]:
                u, v = (right-left)//2, (right+left)//2
                common = gcd(n, m)
                assert pair_gcd(r, b, u, v) == common
                total += 1
                if u % 2 == 0 and common > threshold:
                    for p, _ in fmpz(common).factor():
                        if p > threshold:
                            expected.add((u, v, int(p)))
        results = [(u, v, q) for _, u, v, q, labels in divisor_scan(r, b, 1, threshold, Counter())
                   if len(labels) == 2]
        assert len(results) == len(expected) and set(results) == expected
        shared += len(results)
    assert shared > 0
    print("Small exact gcds and complete shared-prime matches", total, shared)


def table(records):
    return "".join(f"{q}\t{j}\t{records[q][j]}\n"
                   for q in sorted(records) for j in sorted(records[q]))


def prize():
    stats = Counter()
    small = list(small_primes(LIMIT))
    pairs = []
    records = {}
    for k, u, v, q, labels in divisor_scan(R, B, MIN_GAP_POWER, THRESHOLD, stats):
        assert all(abs(j) <= J and j % 12 in COUNTS for j in labels)
        assert q not in records
        if len(labels) == 2:
            assert labels == [v-u, v+u]
            assert pair_gcd(R, B, u, v) % q == 0
        for j in labels:
            status = direct_flag(j, small)
            if status != 2:
                records.setdefault(q, {})[j] = status
        if len(records.get(q, {})) == 2 and not any(records[q].values()):
            stats[k, "both"] += 1
            pairs.append((q, *labels))
    for k in range(MIN_GAP_POWER, B+1):
        if stats[k, "tested"]:
            print("Gap exponent, trials, primes, inside, eligible, both clear", k,
                  *(stats[k, stage] for stage in ("tested", "prime", "inside", "eligible", "both")))
    # Verify using positive modular powers in the original expression and
    # independent trial division up to the largest factor's square root.
    trial = list(small_primes(isqrt(max(records))))
    removed = {}
    for q, flags in records.items():
        assert all(q % p for p in trial if p*p <= q)
        assert THRESHOLD < q < 1 << 53
        for j, status in flags.items():
            m = q*q
            residue = (pow(2, E, m)-(1+j*pow(2, R, m))**2) % m
            assert residue and residue % q == 0
            removed[j] = status
    for q, left, right in sorted(pairs):
        print("Shared prime, left and right labels", q, left, right)
    digest = sha256(table(records).encode("ascii"))
    print("New factor digest", digest.hexdigest())
    clean = sum(status == 0 for status in removed.values())
    assert (len(records), len(pairs), clean, len(removed)) == (191, 12, 189, 204)
    print("Factors, paired survivors, newly eliminated trial and square terms",
          len(records), len(pairs), clean, len(removed)-clean)
    print("Remaining trial survivors and unresolved parities",
          sum(t[0] for t in COUNTS.values())-clean,
          sum(t[0]+t[1] for t in COUNTS.values())-len(removed))
    return records


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    visual(29, 7800)
    visual(27, 3240)
    controls()
    records = prize()
    assert table(records) == RECORDS.read_text(encoding="ascii")
    print("CPU seconds", round(process_time()-start, 3))
