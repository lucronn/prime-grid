"""Check every parity base through 40 bits and condition deeper supply on the result."""

from collections import defaultdict
from decimal import Decimal as D, localcontext
from fractions import Fraction
from hashlib import sha256
from itertools import chain
from math import prod
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
from time import monotonic

from flint import fmpz
import numpy as np

from gfn_aligned_octet_axes import harmonic, packed
from gfn_aligned_octet_moment import supply_score
from gfn_discovery_ordinary_stress import JOBS, MEAN_FLOOR, TARGET
from gfn_discovery_parity_grid import N, SIZE, VARIABLE, axis, clusters, screen, select
from gfn_discovery_parity_price import grid, replacement
from structure import progression_primes


STEP = 2 * N
BASES = (535255573885629324128182618837934620010063331812,
         574094988618953658392043778029369607617131840026)
MASKS = {
    36: "aca88b2ffd6b1496871f2188ee3984ea245cc66f8d92e143663214004de4a0eb",
    40: "61a2522e609ee6272ed9934ab4cd2210f56d4f7fc3eab98f530caafa3cfdcbf1",
}


def raw_hits(columns, rows, primes, *, band41=False, band42=False):
    if band41 and band42:
        raise ValueError("choose a single progression band")
    values = list(VARIABLE) + sorted({r.d for r in rows}) + [1]
    assert len(values) == 120
    indices = [group for _, group in columns]
    indices.extend((*r.pair, values.index(r.d)) for r in rows)
    for group, value in zip(indices, chain((x for x, _ in columns), (r.key for r in rows)), strict=True):
        assert prod(values[i] for i in group) == value
    payload = " ".join(map(str, chain(values, chain.from_iterable(indices), primes))).encode()
    with TemporaryDirectory() as temp:
        binary = Path(temp)/"screen"
        run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
             "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
             Path(__file__).with_suffix(".cpp"), "-lgmpxx", "-lgmp", "-o", binary],
            check=True, timeout=20)
        start = monotonic()
        command = [binary]
        if band41 or band42:
            command.append("--band42" if band42 else "--band41")
        result = run(command, input=payload, stdout=PIPE, check=True, timeout=30)
        print("Join elapsed seconds, stream bytes", round(monotonic()-start, 4), len(result.stdout))
    return np.frombuffer(result.stdout, dtype="<u4")


def direct(columns, rows, q):
    by_key = defaultdict(list)
    for j, (x, _) in enumerate(columns):
        by_key[pow(x, N, q)].append(j)
    return [i*SIZE+j for i, r in enumerate(rows) for j in by_key.get(-pow(r.key, -N, q) % q, ())]


def positions(columns, rows, initial):
    lookup = {value: j for j, (value, _) in enumerate(columns)}
    for base in BASES:
        matches = []
        for i, row in enumerate(rows):
            x, remainder = divmod(base, row.key)
            if not remainder and x in lookup and (initial[i] >> lookup[x]) & 1:
                matches.append((i, lookup[x]))
        (i, j), = matches
        yield base, rows[i].d, i, j


def inventory(columns, rows, initial):
    primes = [q for q in progression_primes(STEP, 1 << 40) if q > 1 << 32]
    assert primes == [q for q in range((1 << 32)+1, 1 << 40, STEP) if fmpz(q).is_prime()]
    raw = raw_hits(columns, rows, primes)
    bits = np.frombuffer(packed(initial, SIZE), dtype=np.uint8).reshape(SIZE, -1)
    live = np.unpackbits(bits, axis=1, count=SIZE, bitorder="little").reshape(-1)
    first = np.full(live.size, 1 << 18, dtype="<u4")
    population = int(live.sum())
    assert population == 4_701_323
    offset = audited = total = 0
    local = D(1)
    flags = []
    for b in range(33, 41):
        band = [q for q in primes if q.bit_length() == b]
        sample = {0, len(band)//2, len(band)-1}
        before = int(live.sum())
        for rank, q in enumerate(band):
            length = int(raw[offset])
            hits = raw[offset+1:offset+1+length]
            assert len(hits) == length
            if length:
                assert hits[-1] < SIZE**2 and np.all(hits[1:] > hits[:-1])
                first[hits] = np.minimum(first[hits], q // STEP)
                live[hits] = 0
            if rank in sample:
                assert hits.tolist() == direct(columns, rows, q)
                audited += length
            offset += length+1
            total += length
            local *= 1-D(1)/(2*(q//STEP))
        count = int(live.sum())
        print("Bits, primes, deleted, remaining", b, len(band), before-count, count)
        if b in MASKS:
            matrix = np.packbits(live.reshape(SIZE, SIZE), axis=1, bitorder="little")
            digest = sha256(matrix).hexdigest()
            assert digest == MASKS[b]
            print("Mask SHA256", digest)
            measured = D(count)/population
            for label, estimate in (("depth", D(32)/b), ("local", local)):
                error = measured/estimate-1
                print(label, "predicted, observed, relative error %",
                      round(estimate, 10), round(measured, 10), round(100*error, 7))
                if abs(error) > D(".01"):
                    flags.append((b, label))
    assert offset == len(raw) and len(primes) == 19_492 and total == 1_549_030
    print("Raw and directly reconstructed sample hits, flagged ratios", total, audited, flags)
    result = []
    for i, mask in enumerate(initial):
        remaining = np.packbits(first[i*SIZE:(i+1)*SIZE] == 1 << 18, bitorder="little")
        result.append(mask & int.from_bytes(remaining, "little"))
    assert packed(result, SIZE) == matrix.tobytes()
    for base, d, i, j in positions(columns, rows, initial):
        earliest = next((q for q in primes if pow(base, N, q) == q-1), None)
        k = int(first[i*SIZE+j])
        assert earliest == (1+STEP*k if k < 1 << 18 else None)
        print("Timing base multiplier, row, column, first new divisor", d, i, j, earliest)
    return result


def supply(columns, rows, live):
    _, count, second, fourth = clusters(columns, rows, live)
    odd_rows = [(row.key // (row.d & -row.d), row.pair) for row in rows]
    draws = 1 << 20
    bands, hits, upper = harmonic(columns, odd_rows, live, seed=20261221542,
                                   draws=draws, depths=[82], exponent=27, first_band=18)[82]
    assert bands == 43
    for u in (upper-1, upper):
        assert (u-hits-hits*(D(u)/hits).ln() >= 27) == (u == upper)
    minimum = 1 << 18
    lower = count*(-D(minimum*bands*upper)/((minimum-1)*draws)).exp()
    assert 3*(-D(27)).exp()+(-D(25)).exp() < D("1e-10")
    print("Conditional mean lower and required floor", round(lower, 6), MEAN_FLOOR)
    if lower < MEAN_FLOOR:
        raise SystemExit("conditional supply floor failed")
    moment = Fraction(3*second**2+fourth, 16) + Fraction(4652*second**2, 2*(minimum-1)**2)
    windows = 234_858_361_249
    depth = 44+D(windows).ln()/D(2).ln()
    debit = replacement(sorted({r.d for r in rows}), windows)
    score, starts, missing = supply_score(JOBS, grid.PROBABILITY*D(".95")*depth, moment,
                                          mean=MEAN_FLOOR)
    print("Jobs, starts, expected shortage cap, net score, target",
          JOBS, starts, round(missing, 9), round(score-debit, 14), TARGET)
    if score-debit < TARGET or starts != 3_356_100:
        raise SystemExit("revised supply failed the .95 delivery diagnostic")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all census assertions")
    with localcontext() as context:
        context.prec = 60
        x = axis()
        y = select(x)
        survivors = inventory(x, y, screen(x, y))
        supply(x, y, survivors)
