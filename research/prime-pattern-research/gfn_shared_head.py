"""Bound the savings from grouping equal leading bits of actual shift-four powers."""

from collections import Counter, defaultdict
from decimal import Decimal
from hashlib import sha256
from math import prod

from flint import arb, ctx, fmpz
import numpy as np

from gfn_doubled_order import L, component
from gfn_order_remainders import retained
from gfn_shift_four import SIZE, axis


SCALE = 1 << 64
DISTINCT = 5_360_223
MAX_HEAD = 44
ERROR = 22
YEAR = Decimal(31_557_600)
PRICE = Decimal(".006519932732")


def ticks(value, multiplier=1):
    if value.bit_count() == 1:
        return (value.bit_length()-1)*multiplier*SCALE
    scaled = arb(value).log()*multiplier*SCALE/arb(2).log()
    return int(scaled.floor().unique_fmpz())


def limits():
    """Gap upper bound at each possible number of shared leading bits."""
    return np.array([(100*SCALE)//(69 << (width-1))+ERROR
                     for width in range(2, MAX_HEAD+1)], dtype=np.uint64)


def small():
    references = checks = savings = damaged = 0
    for length in (4, 8, 16):
        words = []
        integer_codes = []
        for d in range(53, 101):
            if d % 3 == 0:
                continue
            odd = {int(p): k for p, k in fmpz(d).factor() if p != 2}
            w = prod(odd)
            modulus = (16*d)**length+1
            exponent = (modulus-1)//(2*w)
            assert exponent*2*w == modulus-1
            word = bin(exponent)[2:]
            words.append((word, modulus))
            code = sum(e*ticks(p, length)-ticks(p) for p, e in odd.items()) % SCALE
            assert -6 <= ticks(exponent) % SCALE-code <= 15
            integer_codes.append(code)
            references += 1
        ordered = sorted(integer_codes)
        gaps = np.diff(np.asarray(ordered, dtype=np.uint64))
        assert np.all(gaps > 0)
        for width, bound in enumerate(limits(), 2):
            groups = defaultdict(list)
            for word, modulus in words:
                if len(word) >= width:
                    groups[word[:width]].append(modulus)
            shared = sum(len(group)-1 for group in groups.values())
            assert shared <= np.count_nonzero(gaps <= bound)
            savings += shared
            for prefix, moduli in groups.items():
                if len(moduli) < 2:
                    continue
                combined = pow(3, int(prefix, 2), prod(moduli))
                for modulus in moduli:
                    assert combined % modulus == pow(3, int(prefix, 2), modulus)
                    assert combined % modulus != pow(3, int(prefix, 2) ^ 1, modulus)
                    checks += 1
                    damaged += 1
        assert len({w[:MAX_HEAD+1] for w, _ in words}) == len(words)
        assert (int(gaps.min())-ERROR)*69*(1 << MAX_HEAD) > 100*SCALE
    print("Small exponents, shared steps, CRT projections, changed final bits",
          references, savings, checks, damaged)


def axes():
    result = []
    for lo, hi in ((237377, 247389), (219468, 228725)):
        values, rows = axis(lo, hi)
        result.append([(value, Counter(p for p in row if p != 2))
                       for value, row in zip(values, rows, strict=True)])
    return result


def census():
    left, right = axes()
    assert L == 2**23 and SIZE == 2400 and left[-1][0]*right[-1][0] < 5**16
    primes = {p for _, row in left+right for p in row}
    weights = {p: component(p, 37) for p in primes}
    base_logs = {p: ticks(p, L) for p in primes}
    adjustments = {p: ticks(weights[p]) for p in primes}

    def initial(rows):
        return np.asarray([sum(e*base_logs[p]-adjustments[p] for p, e in row.items())
                           % SCALE for _, row in rows], dtype=np.uint64)

    # Subtract each shared adjustment only once. The three omitted whole
    # prime powers always lie below 256, so all higher values may be capped.
    restore = np.zeros(256, dtype=np.uint64)
    for p in primes:
        power = p
        while power < len(restore):
            restore[power] = adjustments[p] % SCALE
            power *= p
    assert max(len(row) for _, row in left+right) <= 5
    grid = np.full((SIZE, 10), 258, dtype=np.int32)
    locations = defaultdict(list)
    for j, (_, row) in enumerate(right):
        for k, (p, exponent) in enumerate(row.items()):
            grid[j, k] = min(p**exponent, 257)
            locations[p].append((j, k))
    overlap = {p: np.asarray(indices, dtype=np.int32).T for p, indices in locations.items()}
    sizes = np.array([len(row) for _, row in right], dtype=np.int32)
    keys = initial(left)[:, None]+initial(right)
    counts = np.zeros(10, dtype=np.int64)
    for i, (x, row) in enumerate(left):
        work = grid.copy()
        num = sizes+len(row)
        for k, (p, exponent) in enumerate(row.items(), 5):
            power = min(p**exponent, 257)
            work[:, k] = power
            if p in overlap:
                cols, spots = overlap[p]
                work[cols, k] = np.minimum(257, work[cols, spots]*power)
                work[cols, spots] = 258
                num[cols] -= 1
                keys[i, cols] += np.uint64(adjustments[p] % SCALE)
        counts += np.bincount(num, minlength=10)
        work.partition((0, 1, 2), axis=1)
        for k, limit in enumerate((5, 8, 9)):
            omit = num >= limit
            assert np.all(work[omit, k] < 256)
            keys[i, omit] += restore[work[omit, k]]

        # Independent projection of one entry per row via whole integers.
        j = 137*i % SIZE
        y, other = right[j]
        merged = sorted((p**e, p) for p, e in (row+other).items())
        omit = len(merged)-retained(4, "gates", len(merged))
        w = prod(weights[p] for _, p in merged[omit:])
        direct = (L*arb(x*y).log()-arb(w).log())*SCALE/arb(2).log()
        error = (int(direct.floor().unique_fmpz())-int(keys[i, j])+SCALE//2) % SCALE-SCALE//2
        assert -6 <= error <= 15

    print("Pair counts by odd support", counts.tolist())
    assert all(t-retained(4, "gates", t) == (t >= 5)+(t >= 8)+(t >= 9)
               for t in range(2, 10))
    codes = keys.reshape(-1)
    codes.sort()
    digest = sha256(codes.astype("<u8", copy=False)).hexdigest()
    print("Sorted raw digest", digest)
    assert digest == "7ce0f8a3a0ccefe84648ea25225679653eca9443d13c3e73c594d2149e942574"
    return codes


def bound(codes):
    assert int(codes[0]) > ERROR and int(codes[-1])+ERROR < SCALE
    upper = limits()
    close = np.zeros(len(upper), dtype=np.int64)
    gap = SCALE
    unique = 1
    for first in range(1, len(codes), 65536):
        end = min(len(codes), first+65536)
        delta = codes[first:end]-codes[first-1:end-1]
        positive = delta[delta > 0]
        unique += len(positive)
        if len(positive):
            gap = min(gap, int(positive.min()))
            positive.sort()
            close += np.searchsorted(positive, upper, side="right")
    wrap = SCALE+int(codes[0])-int(codes[-1])
    assert unique == DISTINCT and min(wrap, gap) > ERROR
    assert (gap-ERROR)*69*(1 << MAX_HEAD) > 100*SCALE
    print("Distinct codes, minimum positive gap, wrap gap", unique, gap, wrap)
    print("Close pairs at shared widths 2..44", close.tolist())
    for jobs, years in ((1_570_382, "113261.546648"), (1_586_320, "114389.054316")):
        cap = int(np.minimum(close, jobs-1).sum())
        crude = PRICE*(MAX_HEAD-1)*jobs/YEAR
        gain = PRICE*cap/YEAR
        baseline = Decimal(years)
        print("Jobs, crude years, steps, years, percent, speedup",
              jobs, crude, cap, gain, 100*gain/baseline, baseline/(baseline-gain))
        assert gain < crude < Decimal(".02")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    with ctx.workprec(160):
        small()
        bound(census())
