"""Check a signed Pell count against independent prime labels and the grid."""
from collections import Counter
from math import isqrt
from statistics import median
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_record_level7_predict import LAST, pixels
from grid_record_phasepair import direct
from grid_sphere_lucas import candidate, certify
from grid_translate_family import B, R, locate


def sphere(k):
    """Independently enumerate primitive points, without prime or factor data."""
    scale = 2 << (2*k)
    radius = isqrt(scale)
    rows = []
    for z in range(-radius+(1+radius) % 4, radius+1, 4):
        if z % 3:
            points = list(direct(scale-z*z))
            assert points
            rows.append((z, points))
    return rows


def literal_counts(points, h):
    """Histograms of signed x over a complete period, projected to smaller h."""
    modulus = 1 << h
    x, y = np.array(points, dtype=np.int64).T
    counts = np.zeros(modulus, dtype=np.int64)
    for _ in range(modulus//8):
        w = np.where(x % 4 == 1, x, -x) % modulus
        counts += np.bincount(w, minlength=modulus)
        x, y = (3*x+4*y) % modulus, (2*x+3*y) % modulus
    tables = {h: counts}
    for level in range(h-1, 5, -1):
        twice = tables[level+1].reshape(2, -1).sum(axis=0)
        assert not (twice % 2).any()
        tables[level] = twice//2
    return tables


def multiplicity(n, w, h):
    """Half the number of roots of b² = (w²+n)/8 modulo 2^(h-2)."""
    precision = h-2
    value = ((w*w+n)//8) % (1 << precision)
    if not value:
        return 1 << (precision//2-1)
    valuation = (value & -value).bit_length()-1
    if valuation % 2:
        return 0
    bits = min(3, precision-valuation)
    if (value >> valuation) % (1 << bits) != 1:
        return 0
    return 1 << (valuation//2+bits-2)


def difference(count, c, h):
    """Signed difference between the two lifts of c modulo 2^(h-1)."""
    modulus = 1 << h

    def delta(w):
        return count(w % modulus)-count((w+modulus//2) % modulus)

    if h % 2:
        numerator = delta(c*(1+modulus//8))
    else:
        numerator = delta(c)+delta(c+modulus//4)
    quotient, remainder = divmod(numerator, 1 << (h//2-1))
    assert remainder == 0
    return quotient


def verify_histograms(rows, k):
    tables = literal_counts([p for _, points in rows for p in points], k+3)
    checked = 0
    for h, bins in tables.items():
        modulus = 1 << h
        target = Counter()
        for z, points in rows:
            target[z % modulus] += len(points)
        for c in range(1, modulus//2, 4):
            assert difference(bins.__getitem__, c, h) == target[c]-target[c+modulus//2]
            checked += 1
    return tables, checked


def check_kernel(h):
    """Check every column for z=1 and all nonzero cyclic shift ratios."""
    modulus = 1 << h
    period = modulus//8
    values = []
    x, y = 1, 0
    for i in range(period):
        values.append((x if i % 2 == 0 else -x) % modulus)
        x, y = (3*x+4*y) % modulus, (2*x+3*y) % modulus
    hist = Counter(values)
    assert all(multiplicity(-1, w, h) == hist[w] for w in range(1, modulus, 4))
    inverses = [pow(w, -1, modulus) for w in values]
    for q in range(1, period):
        step = 8*(q & -q)
        ratios = Counter(values[(s+q) % period]*inv % modulus
                         for s, inv in enumerate(inverses))
        assert len(ratios) == modulus//step
        assert all((v-values[q]) % step == 0 and m == step//8
                   for v, m in ratios.items())
    return period-1


def reader(norms, r, tables=None):
    """Read a bit by querying only x histograms. Cache repeated coordinates."""
    counts = {}

    def read(a, stride):
        h = r+stride.bit_length()
        c = 1+(a << r)

        def count(w):
            if (h, w) not in counts:
                total = sum(multiplicity(n, w, h) for n in norms)
                if tables is not None:
                    assert total == tables[h][w]
                counts[h, w] = total % (1 << (h//2))
            return counts[h, w]

        return difference(count, c, h) % 2

    return read, counts


def controls(k, totals, predictions):
    start = process_time()
    rows = sphere(k)
    norms = [2*y*y-x*x for z, points in rows for x, y in points]
    setup = process_time()-start
    totals["sphere labels"] += len(rows)
    totals["points"] += len(norms)
    tables = None
    if k <= 11:
        tables, checked = verify_histograms(rows, k)
        totals["signed differences"] += checked
    for b in range(1, (k-2)//3+1):
        r = k-b
        start = process_time()
        read, counts = reader(norms, r, tables)
        found = locate(read, b)
        elapsed = process_time()-start
        first_counts = len(counts)
        start = process_time()
        refined = locate(read, b, initial_modulus=16)
        refined_time = process_time()-start
        extra_counts = len(counts)-first_counts

        # All strip predictions use the compressed counts, before consulting primes.
        bound = isqrt(2 << (2*b))
        labels = {j: candidate(r, b, j) for j in range(-bound, bound+1)
                  if j % 2 and (1+(j << r)) % 3}
        final = 4 << b
        bits = {j: read(j % final, final) for j in labels}
        assert len(set(labels.values())) == len(labels)
        assert all(n not in predictions for n in labels.values())
        predictions.update({n: bits[j] for j, n in labels.items()})
        good = {j for j, n in labels.items() if fmpz(n).is_prime()}
        assert {j for j, bit in bits.items() if bit} == good
        assert {j for j in labels if certify(r, b, j)} == good

        # Include empty cells as well as cells where two or more primes cancel.
        for power in range(2, b+3):
            stride = 1 << power
            for a in range(1, stride, 2):
                truth = sum(j % stride == a for j in good)
                assert read(a, stride) == truth % 2
                totals["strip queries"] += 1
        initial = [sum(j % 4 == a for j in good) for a in (1, 3)]
        if any(n % 2 for n in initial):
            assert found in good
            totals["located"] += 1
        else:
            assert found is None
            totals["misses with primes"] += int(bool(good))
        finer = [sum(j % 16 == a for j in good) for a in range(1, 16, 2)]
        if any(n % 2 for n in finer):
            assert refined in good
            totals["located with finer split"] += 1
        else:
            assert refined is None
            totals["finer misses with primes"] += int(bool(good))
        totals["families"] += 1
        totals["compressed counts"] += len(counts)
        print("k r b, labels primes, initial counts, selected j", k, r, b,
              len(labels), len(good), initial, found)
        if k == 14 and b == 4:
            clocks = []
            for _ in range(101):
                start = process_time()
                result = {j for j in labels if certify(r, b, j)}
                middle = process_time()
                reference = {j for j, n in labels.items() if fmpz(n).is_prime()}
                clocks.append((middle-start, process_time()-middle))
                assert result == reference == good
            print("Largest case, sphere labels, points, counts requested by locate",
                  len(rows), len(norms), first_counts)
            print("Counts mod 16, selected j, n, extra counts, extra seconds",
                  finer, refined, labels[refined], extra_counts, refined_time)
            print("CPU seconds, wedge, search after setup, median Lucas and FLINT",
                  setup, elapsed, *(median(v) for v in zip(*clocks)))
    for z, points in rows:
        n = (2 << (2*k))-z*z
        assert len(points) == 1 << (len(fmpz(n).factor())-1)


def supplied_parity():
    """Test just the decoder on larger examples with independently supplied bits."""
    seen = set()
    totals = Counter()
    for b in range(4, 10):
        bound = isqrt(2 << (2*b))
        for r in range(2*b+4, 2*b+68):
            good = set()
            for j in range(-bound, bound+1):
                if not j % 2 or not (1+(j << r)) % 3:
                    continue
                n = candidate(r, b, j)
                assert n > LAST and n not in seen
                seen.add(n)
                if fmpz(n).is_prime():
                    good.add(j)
            totals["groups"] += 1
            totals["primes"] += len(good)
            totals["groups with primes"] += int(bool(good))
            for stride in (4, 16):
                def read(c, m):
                    totals["calls", stride] += 1
                    return sum(j % m == c for j in good) % 2

                found = locate(read, b, initial_modulus=stride)
                bins = Counter(j % stride for j in good)
                assert (found is not None) == any(v % 2 for v in bins.values())
                if found is not None:
                    assert found in good and certify(r, b, found)
                    totals["located", stride] += 1
                elif good and stride == 16:
                    if not totals["misses"]:
                        print("Finer split counterexample r, b, prime offsets", r, b, sorted(good))
                    totals["misses"] += 1
    print("Supplied parity, distinct labels and totals", len(seen), dict(totals))


def main():
    ctx.threads = 1
    started = process_time()
    totals = Counter()
    for h in range(6, 14):
        totals["ratio histograms"] += check_kernel(h)
    predictions = {}
    for k in range(5, 15):
        controls(k, totals, predictions)
    visible = pixels([n for n in predictions if n <= LAST])
    assert all(predictions[n] == flag for n, flag in visible.items())
    print("Unique grid labels, above grid, primes", len(visible),
          len(predictions)-len(visible), sum(predictions.values()))
    print(dict(totals))
    supplied_parity()
    assert R == 166_096_393 and B == 27
    print("First h, bits/count, log2(period), log2(K)", R+3, (R+3)//2, R, R+B)
    print("Python CPU seconds", process_time()-started)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
