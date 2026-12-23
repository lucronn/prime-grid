"""Compare a single signed displacement with small scalars on the full odd list."""

from collections import Counter
from hashlib import sha256
from math import prod
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory
from time import monotonic
from unittest.mock import patch

from flint import fmpz
from gmpy2 import powmod
import numpy as np

import gfn_bases as base
import gfn_rank_budget as rank
from structure import progression_primes


LOW, HIGH = base.LOW-2, base.HIGH+2
SCALARS = (3, 5, 7, 11, 13)
PERIOD = 2*prod(SCALARS)
ROTATE = 17  # Table label for a two-term witness, not a scalar.
TOTAL = (HIGH-LOW)//2+1


def progression(r, modulus):
    return range(LOW+(r-LOW) % modulus, HIGH+1, modulus)


def scalar_classes():
    counts = Counter()
    table = np.zeros(PERIOD, dtype=np.uint8)
    for d in range(1, PERIOD, 2):
        # Independent of the vectorized Euler-symbol check on physical inputs.
        n = pow(d << base.SHIFT, base.L, 4*PERIOD)+1
        assert n % 4 == 1
        negatives = [a for a in range(1, 16, 2) if fmpz(a).jacobi(fmpz(n)) == -1]
        chosen = next((a for a in SCALARS if a in negatives), ROTATE)
        assert chosen == (negatives[0] if negatives else ROTATE)
        counts[chosen] += len(progression(d, PERIOD))
        table[d] = chosen
    assert sum(counts.values()) == TOTAL
    print("Raw by progression", dict(sorted(counts.items())))
    shared = list(progression(257*65537, 2*257*65537))
    assert shared == [84_215_045] and shared[0] % 3
    for step in (6, 30):
        all_d = progression(step//2, step)
        exceptional = progression(step*257//2, step*257)
        assert all(d % 65537 for d in exceptional)
        print("Step, coefficient two, four", step, len(all_d)-len(exceptional), len(exceptional))
    return table, counts


def rotation_power(d, s, length, coefficient, *, bad=False):
    """Multiply by 1 + c*x with a signed wrap at x^8."""
    x = (d << s)**(length//8)
    n = x**8+1
    boundary = x**7
    y = 1+coefficient*x
    for bit in bin(d**length)[3:]:
        y = y*y % n
        if bit == "1":
            head, tail = divmod(y, boundary)
            rotated = tail*x + (head if bad else -head)
            y = (y+coefficient*rotated) % n
    for _ in range(s*length-1):
        y = y*y % n
    return y


def analogues():
    counts = Counter()
    for s in (23, 26):
        for length in (8, 16):
            for a in (2, 4):
                p = a**8+1
                assert fmpz(p).is_prime() and (base.L//8) % (p-1) == 0
                for residue in (0, 1):
                    start = residue*pow(1 << s, -1, p) % p
                    if start % 2 == 0:
                        start += p
                    for d in range(start, start+64*p, 2*p):
                        assert d < 1 << s
                        x = (d << s)**(length//8)
                        n = x**8+1
                        assert x % p == residue
                        prime = bool(fmpz(n).is_prime())
                        chi = int(fmpz(1+a*x).jacobi(fmpz(n)))
                        opposite = int(fmpz(1-a*x).jacobi(fmpz(n)))
                        assert chi == (1 if residue == 0 else -1)
                        assert opposite == (-1 if a == 4 and residue else 1)
                        counts[a, residue, prime] += 1
                        if not residue:
                            continue
                        desired = int(powmod(1+a*x, (n-1)//2, n))
                        assert (desired == n-1) == prime
                        assert rotation_power(d, s, length, a) == desired
                        bad = rotation_power(d, s, length, a, bad=True)
                        counts["wrong wrap", bad == desired] += 1
                        if prime:
                            assert powmod(1-a*x, (n-1)//2, n) == opposite % n
    print("Small exact decisions", dict(counts))
    assert counts["wrong wrap", False] and sum(counts[a, 1, True] for a in (2, 4))


def physical_classes(ds):
    """Classify directly by N modulo each small prime, independently of the table."""
    result = np.full(len(ds), ROTATE, dtype=np.uint8)
    for q in reversed(SCALARS):
        symbols = []
        for r in range(q):
            n = pow(r << base.SHIFT, base.L, q)+1
            symbols.append(pow(n, (q-1)//2, q) == q-1)
        result[np.array(symbols)[ds % q]] = q
    return result


def census():
    """Replay the existing screen, retaining every odd input in the interval."""
    started = monotonic()
    primes = progression_primes(2*base.L, 1 << 32)
    assert len(primes) == 44 and all(fmpz(p).is_prime() for p in primes)
    source = base.SOURCE.with_suffix(".cpp").read_text()
    source = base.carry.replace_once(source, "if (d % 3 != 0) bases.push_back(d);", "bases.push_back(d);")
    with TemporaryDirectory() as folder:
        binary = Path(folder)/"screen"
        subprocess.run(["clang++", "-std=c++17", "-O3", "-isystem", "/opt/homebrew/include",
                        "-I", str(base.SOURCE.parent), "-x", "c++", "-", "-o", binary],
                       input=source, text=True, check=True, timeout=20)
        with patch.multiple(base, LOW=LOW, HIGH=HIGH):
            records = base.sieve(binary, range(LOW, HIGH+1, 2), primes, 32)
    print("Build, screen, recheck seconds", monotonic()-started)
    rng = Random(20261220445)
    sample = set()
    while len(sample) < 256:
        i = rng.randrange(TOTAL)
        if not records[i]:
            sample.add(LOW+2*i)
    assert all(powmod(d << base.SHIFT, base.L, q) != q-1 for d in sample for q in primes)
    print("Survivor sample SHA256", sha256(np.array(sorted(sample), dtype="<u4").tobytes()).hexdigest())
    return records


def inventory(records, table, counts):
    totals = Counter()
    live = Counter()
    sums = Counter()
    rotations = Counter()
    block = 1 << 17
    for start in range(0, TOTAL, block):
        grid = np.arange(start, min(TOTAL, start+block), dtype=np.uint32)
        ds = LOW+2*grid
        chosen = physical_classes(ds)
        assert np.array_equal(chosen, table[ds % PERIOD])
        survivors = records[start:start+len(ds)] == 0
        for a in (*SCALARS, ROTATE):
            mask = chosen == a
            totals[a] += int(mask.sum())
            selected = ds[mask & survivors]
            live[a] += len(selected)
            sums[a] += int(selected.sum(dtype=np.uint64))
        remaining = ds[chosen == ROTATE]
        assert np.all(remaining % 15 == 0)
        for a, mask in ((2, remaining % 257 != 0), (4, remaining % 257 == 0)):
            assert np.all(remaining[mask] % (a**8+1) != 0)
            rotations[a] += int(mask.sum())
    assert counts == totals
    assert live[3] == base.SURVIVORS32 and sums[3] == rank.OBSERVED[32][1]
    assert totals[3] == base.RAW and totals[5] == 1_848_279 and totals[7] == 264_040
    print("Remaining two/four", rotations)
    for a in (*SCALARS, ROTATE):
        print("Witness, raw, live, sum, fraction", a, totals[a], live[a], sums[a], live[a]/totals[a])
    print("Full count and sum", sum(live.values()), sum(sums.values()))
    print("Difference from pilot lower bound", live[5]-1_560_039)
    return live


def odds(live):
    p = rank.GAMMA*32/rank.WIDTHS[-1]
    n = 0
    for a in (*SCALARS, ROTATE):
        n += live[a]
        print("Through, live, gross, net", a, n, rank.hit(n, p), rank.hit(n, p)-rank.DEBIT)
    print("Full list, recall, singleton recall, share, enrichment, hazard, library, bits")
    print(*rank.requirement(n, 12, p, rank.TARGET))
    seconds = base.YEAR-12*(2_298_973.896701268+1)-3_872_501.972040332
    print("Seconds after primaries and confirmation, per raw candidate", seconds, seconds/TOTAL)


if __name__ == "__main__":
    classes, raw = scalar_classes()
    analogues()
    odds(inventory(census(), classes, raw))
