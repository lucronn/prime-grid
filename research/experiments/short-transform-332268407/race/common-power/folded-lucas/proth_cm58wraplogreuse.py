"""Transfer paired divisors and bound one-measurement recovery using local gaps."""

from bisect import bisect_right
from fractions import Fraction
from hashlib import sha256
from math import comb, factorial, prod
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from proth_cm58wraplogroot import BUCKET, COUNT, EXPONENT, HERE, WIDE, prefix_counts, wide_mask
from proth_eta_band import BAND, RECORD_DIGEST
from proth_eta_band31 import FILE as BAND31, DIGEST as DIGEST31
from proth_eta_band34 import FILE as BAND34, DIGEST as DIGEST34
from proth_eta_products import extra_labels

PAIRED_SHA = "95a718ca8debc289c23b9e5b8c309d4d41a2fde912945477e53f654f8588238e"
TAG = 1 << 31
STRIDE = 2*BUCKET
BLOCKS = 1728
CLIP = 192


def proth_root(indices, primes):
    """5^24 (1+6j) / 2^55 modulo the odd 29- or 30-bit primes."""
    inverse = (3*primes) ^ 2  # correct modulo 32
    for _ in range(3):
        inverse *= 2-primes*inverse
    value = 1+6*indices
    for shift in (27, 28):
        value *= 5**12
        # Only the low shift bits of the wrapping product are needed.
        adjustment = (-inverse*value) & ((1 << shift)-1)
        value = (value+adjustment*primes) >> shift
    return value % primes


def transfer(mask):
    """Solve the coefficient congruence, lifting to 2 modulo 3 before dividing."""
    raw = (HERE/"paired_band.u32le").read_bytes()
    assert sha256(raw).hexdigest() == PAIRED_SHA
    source = np.frombuffer(raw, dtype="<u4").reshape(-1, 2)
    candidates = []
    for first in range(0, len(source), 1 << 16):
        rows = source[first:first+(1 << 16)]
        rows = rows[rows[:, 1] > WIDE]
        if not len(rows):
            continue
        labels, p = rows.T.astype(np.uint64)
        plus = labels >= TAG
        h = (2*((1 << 30)+1+6*labels)) % p
        h = p-h
        h[plus] = proth_root(labels[plus]-TAG, p[plus])
        lift = ((2-h.astype(np.int64)) * p.astype(np.int64) % 3).astype(np.uint64)
        t = (h+lift*p)//3
        keep = t < WIDE
        pos = t[keep]
        live = ((mask[pos//8] >> (pos%8)) & 1).astype(bool)
        candidates.append(np.column_stack((pos[live], p[keep][live],
                                           plus[keep][live], lift[keep][live])))
    hits = np.concatenate(candidates)
    within = hits[:, 0] < COUNT
    for name, group in (("prefix", hits[within]), ("extension", hits[~within])):
        print(name, "source counts and lifts", np.bincount(group[:, 2].astype(int)),
              np.bincount(group[:, 3].astype(int)))
    pairs = np.unique(hits[:, :2], axis=0)
    prefix = pairs[pairs[:, 0] < COUNT]
    assert len(prefix) == 15_669 and len(np.unique(prefix[:, 0])) == 15_644
    return pairs


def verify(pairs):
    """Directly check every distinct translated divisor on the target number."""
    for t, p in pairs.tolist():
        assert WIDE < p < 1 << 30 and fmpz(p).is_prime()
        assert (1+(2+3*t)*pow(2, EXPONENT, p)) % p == 0


def clear(mask, labels):
    indices = np.asarray(labels, dtype=np.int64)
    bits = np.left_shift(np.uint8(1), (indices%8).astype(np.uint8))
    np.bitwise_and.at(mask, indices//8, ~bits)


def survivors(mask):
    return int(np.bitwise_count(mask.view(np.uint64)).sum())


def restore_prefix(mask):
    """Load the earlier 29–34-bit witnesses and smooth-order/algebraic cases."""
    original = mask[:COUNT//8]
    for path, digest in ((BAND, RECORD_DIGEST), (BAND31, DIGEST31), (BAND34, DIGEST34)):
        raw = path.read_bytes()
        assert sha256(raw).hexdigest() == digest
        if path == BAND34:
            indices = np.frombuffer(raw, dtype="<u8") % COUNT
        else:
            indices = np.frombuffer(raw, dtype="<u4")[::2]
        clear(original, indices)
    clear(original, list(extra_labels()))
    assert survivors(original) == 4_798_678+440


def algebraic(mask):
    """Odd powers and Sophie Germain factorizations of 1 + kQ in the extension."""
    powers = set()
    for a in range(30):
        for d, _ in fmpz(EXPONENT+a).factor():
            d = int(d)
            if d == 2:
                continue
            v = 1
            while (h := v**d << a) < 3*WIDE:
                if h%3 == 2:
                    powers.add(h//3)
                if d > 29:
                    break
                v += 2
    assert (EXPONENT+1)%4 == 0
    assert 8*101**4 > 3*WIDE
    quartics = {8*v**4//3 for v in range(1, 101) if v%3 and 8*v**4 < 3*WIDE}
    for kind, labels in (("odd powers", powers), ("quartics", quartics)):
        active = sorted(t for t in labels if t >= COUNT and mask[t//8] >> (t%8) & 1)
        print(kind, "remaining factorizations", active)
        clear(mask, active)


def refined_mask(raw):
    mask = np.frombuffer(raw, dtype=np.uint8).copy()
    start = process_time()
    pairs = transfer(mask)
    second = process_time()
    verify(pairs)
    print("Transfer and verification CPU", second-start, process_time()-second)
    extension = pairs[pairs[:, 0] >= COUNT]
    ext_labels, counts = np.unique(extension[:, 0], return_counts=True)
    assert len(np.unique(extension[:, 1])) == len(extension)
    assert len(extension) == 45_846 and len(ext_labels) == 45_789
    print("Extension records, labels, multiplicities", len(extension), len(ext_labels),
          np.bincount(counts))
    print("First three pairs", extension[:3])
    print("SHA256 of extension pairs", sha256(extension.astype("<u4").tobytes()).hexdigest())
    restore_prefix(mask)
    prefix = pairs[pairs[:, 0] < COUNT, 0]
    assert not np.any((mask[prefix//8] >> (prefix%8)) & 1)
    clear(mask, ext_labels)
    algebraic(mask)
    assert survivors(mask) == 22_226_881
    assert sha256(mask).hexdigest() == "b7b6e1684a3bb8d52be1b2fa2fb12ef94431e5f135fce1ceab8e2d181fed8d3f"
    print("Final counts", [survivors(chunk) for chunk in np.split(mask, 4)], survivors(mask))
    print("Mask SHA256", sha256(mask).hexdigest())
    return mask


def shortlist(mask, x, cap):
    """Read at most cap multipliers from the first survivor above x - 0.02."""
    start = max(0, 1+(Fraction(x)-Fraction(1, 50)-2)//3)
    chosen = []
    for t in range(start, WIDE):
        if mask[t//8] >> (t%8) & 1:
            chosen.append(2+3*t)
            if len(chosen) == cap:
                break
    return chosen


def gap_histogram(raw, cap):
    """Distance to the cap-th previous survivor in the original 28-bit mask."""
    hist = np.zeros((BLOCKS, CLIP+1), dtype=np.int64)
    prior = np.arange(-CLIP-cap, -CLIP)
    for first in range(0, BLOCKS, 16):
        size = min(16, BLOCKS-first)
        left, right = first*STRIDE, (first+size)*STRIDE
        chunk = np.frombuffer(raw, dtype=np.uint8)[left//8:right//8]
        points = np.flatnonzero(np.unpackbits(chunk, bitorder="little"))+left
        assert len(points) >= cap
        prior_points = np.concatenate((prior, points[:-cap]))
        distances = np.minimum(points-prior_points, CLIP)
        prior = points[-cap:]
        indices = ((points-left)//STRIDE)*(CLIP+1)+distances
        hist[first:first+size] = np.bincount(indices, minlength=size*(CLIP+1)).reshape(size, -1)
    return hist


def assign_gaps(hist, s):
    """Choose the first exclusion endpoint b that makes the recovery inequality strict."""
    powers = [i**s for i in range(WIDE//STRIDE+1)]
    totals = np.zeros(len(powers)+1, dtype=np.int64)
    outside = Fraction(41*WIDE, 100*(s-1)*powers[-1])
    for a, row in enumerate(hist, 1):
        upper = 3*a*STRIDE
        # Require fixed + scale/b^s < 3d, exactly.
        fixed = Fraction(1, 50)+Fraction(upper, s)*(Fraction(1, 10**9)+outside*powers[a])
        scale = Fraction(1251*upper*powers[a], 1000*s)*fixed.denominator
        top = scale.numerator
        bottom = scale.denominator
        for d in np.flatnonzero(row).tolist():
            slack = 3*d*fixed.denominator-fixed.numerator
            if slack > 0:
                b = bisect_right(powers, top//(bottom*slack))
                assert b >= a
                totals[b] += row[d]
            else:
                totals[-1] += row[d]
    assert totals.sum() == hist.sum()
    return totals


def recovery(raw, counts, clean, s, cap):
    """Pair-moment bound on later competitors under the original supply model."""
    delta = Fraction(1, 2**30)
    kmax = 3*STRIDE*BLOCKS
    assert kmax*delta/(s*(1-delta))+Fraction(1, 2**160) < Fraction(1, 50)
    small = (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53)
    density = prod(Fraction(p-1, p) for p in small)
    outside = density*(1+Fraction(WIDE, s-1))+2**len(small)
    assert (1+delta)*outside < Fraction(41*WIDE, 100*(s-1))
    assert (1+delta)*Fraction(5, 4) < Fraction(1251, 1000)
    totals = assign_gaps(gap_histogram(raw, cap), s)
    assert totals.sum() == counts[BLOCKS]
    lo, hi = arb(149)/10**9, arb(151)/10**9
    threshold = WIDE//STRIDE
    tail = arb(0)
    excluded = counts[BLOCKS]-clean[BLOCKS]
    floor = -lo*excluded
    for b in range(threshold, 0, -1):
        if b < threshold:
            tail = counts[b+1]-counts[b]+tail*(arb(b)/(b+1))**s
        if not totals[b]:
            continue
        n = counts[b]-1
        intensity = hi*n
        lower = intensity**12/factorial(12)
        upper = intensity**11/factorial(11)
        for j in (2, 4, 6, 8, 10):
            lower += intensity**j*comb(j+1, 2)/(factorial(j)*(WIDE-j-2))
        for j in (1, 3, 5, 7, 9):
            upper += intensity**j*comb(j+3, 2)/(factorial(j)*(WIDE-j-4))
        loss = 16*(hi*tail)**2/5
        assert loss < 1
        independent = (1-hi)**n
        weight = (1-loss)*independent - lower - loss*upper
        assert 0 < weight < 1
        floor += lo*int(totals[b])*weight
    print("s, tests, omitted, power exceptions, conditional floor",
          s, cap, int(totals[-1]), excluded, floor.str(11))
    return floor


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    raw = wide_mask(False)
    updated = refined_mask(raw)
    trial = 2+3*67_114_943
    assert shortlist(raw, trial, 1) == [trial]
    assert shortlist(updated, trial, 1)[0] > trial
    print("Updated mask CPU seconds", round(process_time()-start, 6))
    # Keep the supply assumptions on the original positions, before further screens.
    counts, clean = prefix_counts(raw)
    counts, clean = counts[::2], clean[::2]
    for s, cap in ((28, 1), (25, 1), (24, 2), (23, 4), (22, 7)):
        assert recovery(raw, counts, clean, s, cap) > arb(1)/2
    print("CPU seconds", round(process_time()-start, 6))
