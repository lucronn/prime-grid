"""Audit the group parities for 2·9^e−z² and their use as a prime selector."""

from math import isqrt

import numpy as np
from flint import arb, ctx, fmpz

from grid_census_diagonal import predict_shift, recount, scan
from grid_parallel_sqchain import checkpoints, cubic_pair, seed, trace
from grid_parallel_sqfamily import predicted_small
from grid_parallel_sqfold import SPLIT, screen
from grid_strip_holdout import Score, small_primes

START = 589_825
ROWS = 65_536
STEP = 32_768
GAP = 2_310


def spacing():
    source_line = 31880
    assert predict_shift(source_line) == GAP
    best = scan("down", source_line, max_span=150)
    assert best == {"span": 150, "count": 60179, "from": source_line, "to": source_line + GAP}
    assert recount(source_line, GAP) == best["count"]
    samples = {
        START: (1405244, 828325, 1266115, 277367, 163406, 53597, 31625),
        2**21 + 1: (1399579, 787811, 1266589, 262833, 148008, 48123, 27258),
        2**23 + 1: (1398200, 747738, 1262114, 249011, 133007, 43068, 22848),
        2**20 + 1: (1402281, 809949, 1267343, 271212, 156935, 51101, 29480),
        1_572_865: (1399742, 795610, 1266328, 265889, 151135, 49450, 28149),
    }
    totals = [Score(), Score()]
    end = 0
    for start, expected in sorted(samples.items()):
        assert start >= end
        end = start + ROWS
        assert spacing_sample(start, totals) == expected
    for score in totals:
        score.report("Combined spacing")
    assert totals[1].hits == 139_360 and abs(totals[1].expected - totals[1].hits) < 1


def spacing_sample(start, totals=None):
    """Replay the same neighbor choices on a disjoint range of rows."""
    primes = [(p, pow(STEP, -1, p)) for p in small_primes(isqrt((start + ROWS) * STEP)) if p > 2]

    def progression(offset):
        base = start * STEP + offset
        flags = np.ones(ROWS, dtype=bool)
        for p, inverse in primes:
            flags[(-base * inverse) % p :: p] = False
            if p == 2657:
                first = flags.copy()
            if p == 6553:
                second = flags.copy()
        return first, second, flags

    def blocks(values):
        return values.reshape(-1, 256).sum(axis=1)

    counts = [Score(), Score()]
    extra = 0
    residues = set()
    for sign in (-1, 1):
        for offset in range(-886, -736):
            target = 1 + sign * (offset + GAP)
            offsets = (target, target - GAP, target + GAP)
            residues.update(x % STEP for x in offsets)
            if target % 2 == 0:
                continue
            eligible, deep, prime = progression(target)
            source = progression(target - sign * GAP)[2]
            other = progression(target + sign * GAP)[2]
            assert np.all(prime <= deep) and np.all(deep <= eligible)
            extra += int(deep.sum())
            for i, select in enumerate((source, source & other)):
                observations = (
                    blocks(eligible),
                    blocks(eligible & select),
                    blocks(prime),
                    blocks(prime & select),
                )
                counts[i].add(*observations)
                if totals is not None:
                    totals[i].add(*observations)
    assert len(residues) == 900
    print("First row", start)
    for score in counts:
        score.report("Spacing")
        print(
            "Baseline, selected yield", score.positives / score.eligible, score.hits / score.picks
        )
    print("Extra trial primes, survivors and yield", extra, counts[0].positives / extra)
    one, both = counts
    return one.eligible, one.positives, extra, one.picks, one.hits, both.picks, both.hits


def group(z, e, width):
    modulus = 4 * width
    t = z * pow(3, -e, modulus) % modulus
    if t % 4 == 3:
        t = modulus - t
    return (t - 1) // 4


def width_for(e, f):
    assert e > f > 0 and e % 2 and f % 2
    return 2 * max((e + f) & -(e + f), (e - f) & -(e - f))


def marked(e):
    total = 2 * 9**e
    for z in range(1, isqrt(total) + 1, 2):
        if z % 3 and fmpz(total - z * z).divisor_sigma(0) % 4 == 2:
            yield z


def parities(values, e, width):
    odd = set()
    for z in values:
        cell = group(z, e, width)
        odd.symmetric_difference_update([cell])
    return odd


def triples(z, x, y, depth):
    if depth == 1:
        yield abs(z), abs(x), abs(y)
        return
    for u, v, w in ((-z, x, y), (z, -x, y), (z, x, -y)):
        shift = 2 * (u + v + w)
        yield from triples(3 * u - shift, 3 * v - shift, 3 * w - shift, depth - 1)


def verify_fold():
    tables = {}
    pairs = 0
    for e in range(1, 12, 2):
        points = list(triples(1, 1, 4, e))
        assert len(points) == len(set(points)) == 3 ** (e - 1)
        assert all(
            z * z + x * x + y * y == 2 * 9**e and z % 2 and x % 2 and y % 4 == 0 and (z * x * y) % 3
            for z, x, y in points
        )
        if e <= 7:
            direct = set()
            for z in range(1, isqrt(2 * 9**e) + 1, 2):
                if z % 3 == 0:
                    continue
                n = 2 * 9**e - z * z
                for y in range(4, isqrt(n) + 1, 4):
                    x = isqrt(n - y * y)
                    if x * x + y * y == n:
                        direct.add((z, x, y))
            assert direct == set(points)
        odd = set()
        for z, _, _ in points:
            odd.symmetric_difference_update([z])
        assert set(marked(e)) == odd
        for f, earlier in tables.items():
            width = width_for(e, f)
            assert parities(odd, e, width) == parities(earlier, f, width)
            pairs += 1
        tables[e] = odd
    assert pairs == 15
    print("Matched exponent pairs", pairs)


def corrected(e, f):
    assert fmpz(e).is_prime() and e > 17
    width = width_for(e, f)
    cells = parities(marked(f), f, width)
    inherited, _ = predicted_small(2 * e, 1, 17, e, 4 * width)
    cells.symmetric_difference_update([group(inherited, e, width)])
    return width, cells


def residues(e, f, b):
    """Both signs of z in each odd group give congruences on signed c."""
    width, cells = corrected(e, f)
    modulus = 4 * width
    scale = pow(3, b, modulus)
    inverse = pow(3, b - e, modulus)
    offsets = {(sign * (1 + 4 * g) * scale - inverse) % modulus for g in cells for sign in (1, -1)}
    assert len(offsets) == 2 * len(cells) and all(c % 2 == 0 for c in offsets)
    return modulus, sorted(offsets)


def proof(n, b, e, c):
    top, bottom = seed(n)
    t = top * pow(bottom, -1, n) % n
    x, y = checkpoints(t, e - b, n)
    main = trace(y, 2 * 9**b - c * c, n)
    shift = trace(x, 2 * abs(c), n)
    return cubic_pair(main, shift, n) == 0


def controls():
    b = 7
    edge = isqrt(2 * 9**b) // 2 * 2
    positions = np.arange(-edge, edge + 1, 2, dtype=np.int64)
    rows = []
    for e in small_primes(149):
        if e < 29:
            continue
        f = 1 if e % 8 in (1, 7) else 3
        modulus, offsets = residues(e, f, b)
        chosen = np.isin(positions % modulus, offsets)
        passed = screen(2 * b, e - b, positions, 2657)
        q = fmpz(3) ** (e - b)
        assert q > 8 * 9**b
        total = 2 * fmpz(9) ** e
        wins = np.zeros(len(positions), dtype=bool)
        for i in np.flatnonzero(passed):
            c = int(positions[i])
            n = total - (1 + c * q) ** 2
            if n.is_probable_prime():
                assert proof(n, b, e, c)
                wins[i] = True
        rows.append((passed.sum(), (passed & chosen).sum(), wins.sum(), (wins & chosen).sum()))
    score = Score()
    score.add(*np.array(rows).T)
    print("Strips, candidates per strip", len(rows), len(positions))
    assert (score.eligible, score.picks, score.positives, score.hits) == (21130, 4039, 1946, 344)
    assert abs(score.expected - 363.657723) < 1e-5
    score.report("Matched by exponent")


def selected(e, f, b):
    modulus, offsets = residues(e, f, b)
    edge = isqrt(2 * 9**b)
    return sorted(
        c for offset in offsets for c in range((offset + edge) % modulus - edge, edge + 1, modulus)
    )


def target(e, f):
    width, cells = corrected(e, f)
    assert (width, len(cells)) == ((2**23, 2) if f == 1 else (2**25, 10))
    print("Index, groups, odd cells", e, width, sorted(cells))
    bits = e * arb(3).log() / arb(2).log()
    print("Log2 of conservative group size", bits - (width.bit_length() + 2))
    digits = e * arb(9).log() / arb(10).log()
    assert digits > 100_000_000
    print("Log10 of 9^e", digits)
    b = 14
    shortlist = selected(e, f, b)
    edge = isqrt(2 * 9**b) // 2 * 2
    positions = np.arange(-edge, edge + 1, 2, dtype=np.int64)
    passed = screen(2 * b, e - b, positions, 65536)
    print("b=14, positions, passed and picks", len(positions), int(passed.sum()), shortlist)
    assert shortlist == ([-3188646, 0] if f == 1 else [648890])
    assert int(passed.sum()) == (1265300 if f == 1 else 1265530)
    for c in shortlist:
        divisor = next(
            p
            for p in small_primes(65536)
            if (2 * pow(9, e, p) - (1 + c * pow(3, e - b, p)) ** 2) % p == 0
        )
        assert not passed[(c + edge) // 2]
        print("Position and divisor", c, divisor)
    b = 20
    values = selected(e, f, b)
    print("b=20, picks", len(values))
    # Reduce first so each signed 64-bit product stays below 2^54.
    counts = [len(values)]
    previous = 3
    for cutoff in (65536, 1048576):
        primes = [p for p in small_primes(cutoff) if p > previous and p % 8 in (1, 7)]
        q = np.array([pow(3, e - b, p) for p in primes], dtype=np.int64)
        total = np.array([2 * pow(9, e, p) for p in primes], dtype=np.int64)
        primes = np.array(primes, dtype=np.int64)

        survivors = []
        for c in values:
            z = (1 + c * q) % primes
            if ((total - z * z) % primes).all():
                survivors.append(c)
        values = survivors
        print("Through", cutoff, len(values))
        counts.append(len(values))
        previous = cutoff
    assert counts == ([1175, 212, 167] if f == 1 else [1470, 301, 225])
    # The small residue determines the same witness as the full candidate.
    auxiliary = 1
    for prime in SPLIT:
        auxiliary *= prime
    total = 2 * pow(9, e, auxiliary)
    q = pow(3, e - b, auxiliary)
    witnesses = {int(seed((total - (1 + c * q) ** 2) % auxiliary)[1]) for c in values}
    print("Auxiliary norms covering survivors", sorted(witnesses))
    return values


def certificate_depth(a, b, excess, k):
    """Check the sufficient conditions for excluding a proper divisor ±1 mod 3^s."""
    assert a >= 2 * (2 * b + 3) + 1
    assert 0 < excess < a and (a + excess) % 2 == 0
    s = (a + excess) // 2
    # 8T = 16·3^(2b) < 3^(2b+3). Compare exponents only.
    assert excess >= 1 + (2 * b + 3) * (k + 1)
    assert (excess - (2 * b + 3)) * (k + 1) > a - s
    return s


def triple(t, count, modulus):
    for _ in range(count):
        t = t * ((t * t - 3) % modulus) % modulus
    return t


def difference(t, k, n):
    """E_k for t = u + 1/u, with E_0 = 0 and E_1 = 1. No division by u - 1/u."""
    current, following = 0, 1
    for bit in bin(abs(k))[2:]:
        middle = (following * following - current * current) % n
        if bit == "0":
            current = current * (2 * following - t * current) % n
            following = middle
        else:
            following = following * (t * following - 2 * current) % n
            current = middle
    return current if k >= 0 else -current


def certificates(t, n, a, s, total, c):
    """Accumulate the signed power difference while stepping between the two checkpoints."""
    first = triple(t, a - s, n)
    square = first * first % n
    product = square - 1
    second = first * (square - 3) % n
    for _ in range(a - 1):
        square = second * second % n
        product = product * (square - 1) % n
        second = second * (square - 3) % n
    k = total - c * c
    x = trace(second, k, n)
    y = trace(first, 2 * abs(c), n)
    cross = (first * first - 4) * product % n
    cross = cross * difference(second, k, n) % n
    cross = cross * difference(first, 2 * c, n) % n
    single = (x * y - cross) * ((n + 1) // 2) % n
    return x, y, single


def verify_certificates():
    b = 3
    total = 2 * 9**b
    edge = isqrt(total) // 2 * 2
    tested = hits = 0
    for a in range(45, 96, 2):
        s = certificate_depth(a, b, 39, 3)
        q = fmpz(3) ** a
        for c in range(-edge, edge + 1, 2):
            n = total * q * q - (1 + c * q) ** 2
            top, bottom = seed(n)
            t = top * pow(bottom, -1, n) % n
            x, y, single = certificates(t, n, a, s, total, c)
            value = cubic_pair(triple(x, s - 1, n), triple(y, s - 1, n), n)
            assert single == trace(t, (n + 1) // (3**s), n)
            assert (value == 0) == (triple(single, s - 1, n) == n - 1)
            assert (value == 0) == bool(n.is_prime())
            assert (value == 0) == (trace(t, (n + 1) // 3, n) == n - 1)
            tested += 1
            hits += int(value == 0)
    assert (tested, hits) == (1014, 25)
    print("One- and two-trace checks and primes", tested, hits)
    for e, excess, k in ((104857601, 47513, 1103), (117440509, 50269, 1168)):
        a = e - 20
        s = certificate_depth(a, 20, excess, k)
        print(
            "e, s, direct, pair generation and verification, single generation and verification",
            e,
            s,
            4 * a - 2,
            4 * a - 2 * s,
            4 * (s - 1) + 2,
            5 * a - 2 * s - 1,
            2 * (s - 1),
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    ctx.threads = 1
    spacing()
    verify_fold()
    controls()
    target(104857601, 1)
    target(117440509, 3)
    verify_certificates()
