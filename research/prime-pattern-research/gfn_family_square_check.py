"""Independent eager geometry and column-to-row sieve for square radices."""

from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
from math import isqrt, prod
from struct import pack

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import powmod


N = 1 << 21
LOW, HIGH = ((256*d)**4 for d in (3256033567, 3536515888))
GEOMETRY = "474bca7e1adb7f12ec8ac6c56072d01899a90097f2ecea6ad5ba638908111943"
SURVIVORS = "372190d01443e4f484b12233bcd80289a75b0395d59fc2c52fa0eae2b0c33566"


def right_keys():
    # Check all possible roots up to 56,000. Any later root is too large.
    ys = []
    for d in range(isqrt(50500**2//2), 56001):
        if d % 3 and all(p <= 2017 for p, e in fmpz(d).factor()):
            ys.extend(y for y in (d*d, 2*d*d) if y >= 50500**2)
    columns = sorted(ys)[:3000]
    assert len(set(columns)) == 3000 and columns[-1] < 56001**2
    return columns


def bits(values, group):
    flags = bytes(v in group for v in values)
    packed = np.packbits(np.frombuffer(flags, dtype=np.uint8), bitorder="little")
    return int.from_bytes(packed, "little")


def eager_geometry():
    """Build per-pair queues from exact products. Merge by gain, then m,p,q."""
    fields = [p for p in range(1_103_626_241, 810_024_960, -(N//4))
              if fmpz(p).is_prime()]
    fixed, variable = fields[:6], fields[6:]
    assert len(variable) == 58 and all((r-1) % (2*N) for r in variable[:5])
    ys = right_keys()
    max_h = isqrt(HIGH // (variable[-1]*variable[-2])**2 // ys[0])
    assert max(max_h, isqrt(ys[-1])) < min(variable)
    ks = [z*h*h for h in range(1, max_h+1) if h % 3 for z in (1, 2)]
    products = {m: [m*y for y in ys] for m in ks}

    # A product can occur in another row only for this very same p,q,
    # since the two small roots are strictly below every transform prime.
    available = []
    constant = prod(fixed)
    for p, q in combinations(variable, 2):
        rotation = [r for r in variable if r != p and r != q][:3]
        t = constant*prod(rotation)
        low = -(-LOW//(p*q)**2)
        high = min(HIGH//(p*q)**2, isqrt(t//(5450*(p*q)**3)))
        rows = {}
        raw = {}
        for m, values in products.items():
            begin = bisect_left(values, low)
            end = bisect_right(values, high)
            if end <= begin:
                continue
            entries = {v for v in values[begin:end] if v % 2 == 0}
            if entries:
                rows[m] = entries
                raw[m] = entries.copy()
        local = []
        while rows:
            m = min(rows, key=lambda k: (-len(rows[k]), k))
            owned = rows.pop(m)
            if not owned:
                break
            local.append((-len(owned), m, p, q, t, raw[m], owned))
            for remaining in rows.values():
                remaining.difference_update(owned)
        # Convert to compact masks before storing any other pair's records.
        for gain, m, p, q, t, original, owned in local:
            raw_mask = bits(products[m], original)
            mask = bits(products[m], owned)
            assert mask.bit_count() == -gain
            available.append((gain, m, p, q, t, raw_mask, mask))

    digest = sha256()
    for y in ys:
        digest.update(pack("<Q", y))
    rows = []
    for _, m, p, q, t, raw, owned in sorted(available)[:2675]:
        x = m*(p*q)**2
        assert m % 3 and m < q < p
        digest.update(pack("<III", p, q, m))
        digest.update(raw.to_bytes(375, "little"))
        digest.update(owned.to_bytes(375, "little"))
        rows.append((x, t*p*q, raw, owned))
    assert len(rows) == 2675 and digest.hexdigest() == GEOMETRY
    print("Geometry digest, columns", digest.hexdigest(), len(ys))
    return rows, ys


def column_join(rows, ys):
    """Test both classes r = 1+2Nt. All primes certified by trial division."""
    divisors = [r for r in range(2*N+1, 1 << 32, 2*N)
                if all(r % d for d in range(3, isqrt(r)+1, 2))]
    strikes = [0]*len(ys)
    active = Counter()
    zeros = Counter()
    pairs = Counter()
    for r in divisors:
        omitted = (r-1)//(2*N) % 2
        active[omitted] += 1
        lookup = defaultdict(int)
        for i, (x, _, _, _) in enumerate(rows):
            residue = int(powmod(x, N, r))
            if residue:
                lookup[residue] |= 1 << i
            else:
                assert x % r == 0
                zeros[omitted, "row"] += 1
        for j, y in enumerate(ys):
            if y % r == 0:
                zeros[omitted, "column"] += 1
                continue
            expected = -int(powmod(y, -N, r)) % r
            hit = lookup.get(expected, 0)
            if omitted:
                assert not hit
            strikes[j] |= hit
            pairs[omitted] += hit.bit_count()
    assert active == {0: 44, 1: 52} and not pairs[1]
    print("Divisors, zero keys, full-grid hits (1 means omitted class)",
          sorted(active.items()), sorted(zeros.items()), sorted(pairs.items()))
    # Bit i of column j must become bit j of row i.
    data = b"".join(bits.to_bytes((len(rows)+7)//8, "little") for bits in strikes)
    packed = np.frombuffer(data, dtype=np.uint8).reshape(len(ys), -1)
    flags = np.unpackbits(packed, axis=1, count=len(rows), bitorder="little")
    rejected = np.packbits(flags.T, axis=1, bitorder="little")
    cuts = [int.from_bytes(row, "little") for row in rejected]
    assert sum(mask.bit_count() for mask in cuts) == sum(mask.bit_count() for mask in strikes)
    return divisors, cuts


def valuation(n):
    return (n & -n).bit_length()-1


def digits(base):
    with ctx.workprec(192):
        counts = [int((N*arb(n).log()/arb(10).log()).floor().unique_fmpz())+1
                  for n in (base, base+1)]
    assert counts[0] == counts[1] >= 100_000_000
    return counts[0]


def check(rows, ys, divisors, cuts):
    classes = defaultdict(int)
    for j, y in enumerate(ys):
        assert y % 3
        classes[valuation(y)] |= 1 << j
    trials = Counter()
    hist = defaultdict(Counter)
    extrema = defaultdict(list)
    digest = sha256()
    for i, ((x, bound, raw, owned), cut) in enumerate(zip(rows, cuts, strict=True)):
        live = owned & ~cut
        digest.update(live.to_bytes(375, "little"))
        assert owned and not owned & ~raw
        for label, mask in (("raw", raw), ("distinct", owned), ("live", live)):
            if not mask:
                continue
            left, right = valuation(mask), mask.bit_length()-1
            low, high = x*ys[left], x*ys[right]
            assert LOW <= low <= high <= HIGH and bound >= 5450*high**2
            extrema[label].extend((low, high))
            for k, cells in classes.items():
                hist[label][valuation(x)+k] += (mask & cells).bit_count()

        # Directly recompute a deterministic sample of each row and a repeated
        # product where available, without using either modular join.
        for label, mask in (("owned", owned), ("duplicate", raw ^ owned)):
            if not mask:
                continue
            shift = (923*i+311) % len(ys)
            j = shift + valuation(mask >> shift) if mask >> shift else valuation(mask)
            base = x*ys[j]
            hits = [r for r in divisors if pow(base, N, r) == r-1]
            assert all((r-1) % (4*N) == 0 for r in hits)
            assert bool(hits) == bool(cut >> j & 1)
            trials[label, bool(hits)] += 1

    for label, counts in hist.items():
        assert not counts[0]
        lower, upper = min(extrema[label]), max(extrema[label])
        squares = sum(n for k, n in counts.items() if k % 2 == 0)
        print(label, "total, square, twice square", counts.total(), squares, counts.total()-squares)
        print("Range, digits", lower, upper, digits(lower), digits(upper))
    assert hist["raw"].total() == 6_203_798 and hist["distinct"].total() == 5_925_542
    assert hist["live"].total() == 5_164_853 and digest.hexdigest() == SURVIVORS
    print("Surviving v2", sorted((k, v) for k, v in hist["live"].items() if v))
    print("Independent direct trials (true means excluded)", sorted(trials.items()))
    print("Survivor mask SHA-256", digest.hexdigest())
    return [owned & ~cut for (_, _, _, owned), cut in zip(rows, cuts, strict=True)]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all checks")
    geometry, columns = eager_geometry()
    primes, strikes = column_join(geometry, columns)
    check(geometry, columns, primes, strikes)
