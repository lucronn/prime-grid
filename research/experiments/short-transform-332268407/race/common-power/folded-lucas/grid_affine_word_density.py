"""Column-dependent survival and an independent sieve of all 16 columns divisible by 2^15."""
from collections import defaultdict
from hashlib import sha256
from math import exp, expm1, fsum, gcd, isqrt, log, log1p
from time import process_time

from flint import ctx, fmpz
from gmpy2 import powmod

from grid_affine_word_shifts import COUNT, SIZE, STEP, bases
from grid_strip_holdout import small_primes


DEEP = range(15, 20)
# Each band covers the specified minimum valuation through g=19.
BANDS = ((26, 1), (27, 1), (28, 1), (29, 1), (30, 5), (31, 5), (32, 5),
         (33, 8), (34, 9), (35, 9), (36, 9), (37, 12), (38, 13), (39, 14),
         (40, 15), (41, 15), (42, 15), (43, 18), (44, 19))
F23 = 28.39506469


def progression(low, high, first):
    """Segmented Eratosthenes for p = 1 mod 2^(first+6), with all p > sqrt(high)."""
    step = 1 << (first+6)
    assert low % step == high % step == 0 and low > isqrt(high)
    chunk = 1 << 18
    for start in range(low//step, high//step, chunk):
        length = min(high//step-start, chunk)
        keep = bytearray([1])*length
        for q in small_primes(isqrt(high)):
            if q == 2:
                continue
            j = (-pow(step, -1, q)-start) % q
            if j < length:
                keep[j::q] = bytes(1+(length-j-1)//q)
        j = keep.find(1)
        while j != -1:
            yield 1 + step*(start+j)
            j = keep.find(1, j+1)


def active_groups(p, first):
    """Return the root count when positive and the interval of contributing g."""
    roots = min(SIZE, (p-1) & -(p-1))
    quotient = (p-1)//roots
    value = pow(2, (STEP << first)*quotient, p)
    g = first
    while value != 1:
        value = value*value % p
        g += 1
    if quotient % 2:
        return roots, range(max(g-1, first), g)
    return roots, range(g, 20)


def columns(g):
    return range(1 << g, COUNT+1, 2 << g)


def direct(rows, survivors, low, high):
    """Check the small deep band independently using FLINT primes and direct powers."""
    for g in DEEP:
        step = 1 << (g+6)
        first = ((low+step-1)//step)*step+1
        for p in range(first, high, step):
            if not fmpz(p).is_prime():
                continue
            powers = {k: pow(2, STEP*k, p) for k in columns(g)}
            for b in rows:
                value = pow(b, SIZE, p)
                for k, two in powers.items():
                    if (value*two+1) % p == 0:
                        survivors[g].discard((b, k))


def strike(p, groups, rows, survivors, bits):
    targets = defaultdict(list)
    for g in groups:
        if g in DEEP and bits <= 25+g:
            for k in columns(g):
                targets[-pow(2, -STEP*k, p) % p].append((g, k))
    if not targets:
        return
    for b in rows:
        for g, k in targets.get(int(powmod(b, SIZE, p)), ()):
            assert (pow(2, STEP*k, p)*pow(b, SIZE, p)+1) % p == 0
            survivors[g].discard((b, k))


def controls():
    """Enumerate roots in complete small fields. Check prime generation separately."""
    total = 0
    for p in small_primes(16_384):
        if p % 128 != 1:
            continue
        roots, active = active_groups(p, 1)
        values = [pow(b, SIZE, p) for b in range(p)]
        for g in range(1, 20):
            observed = values.count(-pow(2, -(STEP << g), p) % p)
            assert observed == (roots if g in active else 0)
            total += 1
    trial = list(progression(1 << 23, 1 << 24, 1))
    assert trial == [p for p in range((1 << 23)+1, 1 << 24, 128) if fmpz(p).is_prime()]
    print("Root counts, checked progression primes", total, len(trial))


def forecast():
    rows = tuple(sorted(bases()))
    survivors = {g: {(b, k) for b in rows for k in columns(g)} for g in DEEP}
    check = {g: cells.copy() for g, cells in survivors.items()}
    direct(rows, check, 2, 1 << 23)
    assert check == survivors
    cumulative = [0.]*20
    start = 23
    snapshots = {23: tuple(cumulative)}
    for stop, first in BANDS:
        survival = [0.]*20
        visited = 0
        for p in progression(1 << start, 1 << stop, first):
            roots, active = active_groups(p, first)
            increment = log1p(-roots/p)
            for g in active:
                survival[g] += increment
            if visited % 1024 == 0:
                c = (p-1)//gcd(SIZE, p-1)
                for g in range(first, 20):
                    assert (g in active) == (pow(2, (STEP << g)*c, p) == pow(-1, c, p))
            if p % (1 << 21) == 1:
                strike(p, active, rows, survivors, stop)
            visited += 1
        for g in range(first, 20):
            cumulative[g] += survival[g]
        snapshots[stop] = tuple(cumulative)
        print("Prime band, lowest g, primes", start, stop, first, visited)
        if stop <= 36:
            direct(rows, check, 1 << start, 1 << stop)
            assert survivors == check
        counts = tuple(len(survivors[g]) for g in DEEP)
        print("Actual survivors capped at 2^(25+g)", stop, counts, sum(counts))
        if stop == 32:
            assert counts == (514, 289, 147, 76, 65)
        if stop == 36:
            assert counts == (458, 266, 130, 71, 58)
        if stop == 40:
            assert counts == (412, 236, 117, 65, 52)
        if stop == 44:
            assert counts == (412, 231, 114, 57, 48)
        if stop in (40, 44):
            cells = sorted(cell for group in survivors.values() for cell in group)
            data = "".join(f"{b},{k}\n" for b, k in cells).encode()
            print("SHA-256 b,k lines", stop, sha256(data).hexdigest())
        start = stop
    return survivors, snapshots


def report(survivors, snapshots):
    expected_deep = []
    entrants = dict(zip(DEEP, (514, 289, 147, 76, 65), strict=True))
    print("g, initial and final bits, predicted survival, conditional density correction")
    for g in range(1, 20):
        start = 32 if g in DEEP else 23
        bits = 25+g
        assert all(first <= g for stop, first in BANDS if stop <= bits)
        survival = exp(snapshots[bits][g]-snapshots[start][g])
        print(g, start, bits, survival, survival*bits/start)
        if g in DEEP:
            expected_deep.append(entrants[g]*survival)
    print("Predicted deep survivors", expected_deep, fsum(expected_deep))
    print("g, cutoff, local survival from 2^23, multiplier over 23, over 32 when screened")
    for g in range(1, 20):
        end = max(stop for stop, first in BANDS if g >= first)
        s = exp(snapshots[end][g])
        after32 = end/32*exp(snapshots[end][g]-snapshots[32][g]) if g in DEEP else None
        print(g, end, s, s*end/23, after32)
    for start, stop, counts in [(32, 36, entrants.values()), (36, 40, (458, 266, 130, 71, 58))]:
        forecast = [n*exp(snapshots[stop][g]-snapshots[start][g])
                    for g, n in zip(DEEP, counts, strict=True)]
        print("Expected remaining", start, stop, forecast, fsum(forecast))
    rates = []
    for g, entries in survivors.items():
        end = max(stop for stop, first in BANDS if g >= first)
        cutoff = 25+g
        tail = end/cutoff*exp(snapshots[end][g]-snapshots[cutoff][g])
        print("Residual correction", g, cutoff, end, tail)
        for b, k in entries:
            rates.append(F23*(cutoff/23)*tail/(SIZE*log(b)+STEP*k*log(2)))
    print("Deep peak rate, expected count, independent chance", max(rates),
          fsum(rates), -expm1(fsum(log1p(-p) for p in rates)))
    print("Chance for 56 tests at peak", -expm1(56*log1p(-max(rates))))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for this replay")
    ctx.threads = 1
    started = process_time()
    controls()
    report(*forecast())
    print("CPU seconds", round(process_time()-started, 4))
