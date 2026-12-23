"""Cover the four prime exponent strip with two key tables, then screen to 32 bits."""

from bisect import bisect_left, bisect_right
from collections import defaultdict
from hashlib import sha256
from itertools import product
from math import prod

import numpy as np
from flint import fmpz

from gfn_discovery_smooth_twist import K, PRIMARY, bounds
from structure import progression_primes, primes_through


ODD = (3, 5, 7)
L = 1 << K
LOWER, UPPER = bounds(K-1)
WITNESSES = tuple(a for a in primes_through(61) if a > 7)


def powers(p):
    values = [1]
    while values[-1] < UPPER:
        values.append(p*values[-1])
    return values


P3, P5, P7 = map(powers, ODD)


def coarse_limits(da, db):
    for a in range(1, len(P3), da):
        if 2*P3[a]*35 >= UPPER:
            break
        for b in range(1, len(P5), db):
            z = P3[a]*P5[b]
            maximum = bisect_right(P7, (UPPER-1)//(2*z))-1
            if maximum < 1:
                break
            yield a, b, maximum


def widths():
    costs = []
    for da, db in product(range(5, 19), repeat=2):
        maxima = [c for _, _, c in coarse_limits(da, db)]
        for dc in range(5, 19):
            rows = sum((c+dc-1)//dc for c in maxima)
            costs.append((rows+3*da*db*dc, (da, db, dc)))
    return min(costs)


def axes(width):
    da, db, dc = width
    coarse = []
    for a, b, maximum in coarse_limits(da, db):
        for c in range(1, maximum+1, dc):
            odd = P3[a]*P5[b]*P7[c]
            shift = ((LOWER-1)//odd).bit_length()
            z = odd << shift
            assert LOWER <= z < 2*LOWER
            coarse.append((z, (shift, a, b, c)))

    # A common power-of-two denominator puts the entire fine table in integers.
    exponent = (P3[da-1]*P5[db-1]*P7[dc-1]).bit_length()
    fine = []
    for a, b, c in product(range(da), range(db), range(dc)):
        odd = P3[a]*P5[b]*P7[c]
        for d in (-1, 0, 1):
            shift = d+1-odd.bit_length()
            fine.append((odd << (exponent+shift), (shift, a, b, c)))
    fine.sort()
    assert LOWER*2 < UPPER < LOWER*4
    return coarse, fine, 1 << exponent


def populations(coarse, fine, denominator):
    """One byte per cell. A zero witness excludes absent or ineligible inputs."""
    nums, digits = zip(*fine)
    digits = np.asarray(digits, dtype=np.int16).T
    witnesses = np.zeros((len(coarse), len(fine)), dtype=np.uint8)
    primitive = np.zeros_like(witnesses, dtype=bool)
    witness_tables = []
    for q in WITNESSES:
        good = [pow(1+pow(z, L, q), (q-1)//2, q) == q-1 for z in range(q)]
        residues = np.array([(z*pow(denominator, -1, q)) % q for z in nums], dtype=np.int16)
        lookup = np.arange(q)[:, None]*residues[None, :] % q
        witness_tables.append((q, np.asarray(good)[lookup]))

    raw = paired = usable = 0
    for i, (z, offsets) in enumerate(coarse):
        lo, hi = (bisect_left(nums, -(-(bound*denominator)//z)) for bound in (LOWER, UPPER))
        e, a, b, c = digits+np.array(offsets, dtype=np.int16)[:, None]
        valid = (e > 0) & (a > 0) & (b > 0) & (c > 0)
        valid[:lo] = False
        valid[hi:] = False
        raw += np.count_nonzero(valid)
        valid &= (e != a) & (b != c)
        paired += np.count_nonzero(valid)
        common = np.gcd(np.gcd(e, a), np.gcd(b, c))
        primitive[i] = valid & (common == 1)
        valid &= (common & (common-1)) == 0
        usable += np.count_nonzero(valid)
        for q, table in witness_tables:
            chosen = valid & table[z % q]
            witnesses[i, chosen] = q
            valid &= ~chosen
            if not valid.any():
                break
    print("Raw, unequal, primitive, gcd power of two", raw, paired, primitive.sum(), usable)
    hist = np.bincount(witnesses[primitive], minlength=62)
    print("Primitive first witness", [(q, int(hist[q])) for q in WITNESSES])
    assert (raw, paired, int(primitive.sum())) == (7_719_724, 7_650_636, 7_087_793)
    assert list(hist[list(WITNESSES[:7])]) == [4248594, 923962, 0, 1064058, 464319, 276053, 59049]
    return witnesses, primitive


def mask_digest(mask):
    return sha256(np.packbits(mask, axis=1, bitorder="little").tobytes()).hexdigest()


def report(witnesses, primitive, live=None):
    allowed = witnesses > 0
    if live is not None:
        allowed &= live
    for name, selected in (("primitive through 19", primitive & (witnesses <= 19)),
                           ("primitive through 31", primitive & (witnesses <= 31)),
                           ("primitive through 61", primitive), ("all through 61", True)):
        mask = allowed & selected
        n = int(mask.sum())
        print(name, n, "projected at 80.773", round(n*28.8/80.773, 2),
              "quota feasible by proxy", n*28800 >= PRIMARY*80773, "digest", mask_digest(mask))


def screen(coarse, fine, denominator, *, bits=32):
    if not 2*L < (1 << bits) <= (1 << 32):
        raise ValueError("Expected a shallow progression cutoff through 32 bits")
    primes = progression_primes(2*L, (1 << bits)-1)
    assert primes == [q for q in range(2*L+1, 1 << bits, 2*L) if fmpz(q).is_prime()]
    rows = [(1 << len(fine))-1]*len(coarse)
    bits = [1 << j for j in range(len(fine))]
    hits = 0
    for q in primes:
        targets = defaultdict(int)
        shared = pow(denominator, L, q)
        for (num, _), bit in zip(fine, bits):
            targets[-shared*pow(num, -L, q) % q] |= bit
        for i, (z, _) in enumerate(coarse):
            deleted = targets.get(pow(z, L, q), 0)
            rows[i] &= ~deleted
            hits += deleted.bit_count()
    packed = b"".join(row.to_bytes((len(fine)+7)//8, "little") for row in rows)
    live = np.unpackbits(np.frombuffer(packed, dtype=np.uint8).reshape(len(rows), -1),
                         axis=1, count=len(fine), bitorder="little").view(bool)
    print("Progression primes, full rectangle hits, live digest", len(primes), hits, mask_digest(live))
    return live


def assembly(keys, denominator, direction):
    """Count ordinary products of pre-powered keys in the two exponent tables."""
    q = (25 << 78)+1
    assert fmpz(q).is_prime()
    count = 0
    tables = []
    for p, exponents in zip((2, *ODD), zip(*(e for _, e in keys)), strict=True):
        start, stop = min(exponents), max(exponents)
        unique = sorted(set(exponents))
        step = min(y-x for x, y in zip(unique, unique[1:]))
        assert all((x-start) % step == 0 for x in exponents)
        row = {}
        root = pow(p, direction, q)
        for _ in range(K):
            root = root*root % q
            count += 1
        # Binary powers for the step and the initial signed exponent.
        def cost(n):
            return abs(n).bit_length()+abs(n).bit_count()-2 if n else 0
        delta = pow(root, step, q)
        count += cost(step)+cost(start)
        row[start] = pow(root, start, q)
        for j in range(start+step, stop+1, step):
            row[j] = row[j-step]*delta % q
            count += 1
        tables.append(row)
    for z, digits in keys:
        factors = [table[n] for table, n in zip(tables, digits) if n]
        count += max(0, len(factors)-1)
        assert prod(factors) % q == pow(z*pow(denominator, -1, q), direction*L, q)
    return count


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable grid checks")
    total, width = widths()
    coarse, fine, denominator = axes(width)
    assert total == len(coarse)+len(fine)
    print("Widths, coarse, fine, total, fee scale", width, len(coarse), len(fine), total, total/5350)
    print("Assembly excluding inversions", assembly(coarse, 1, 1), assembly(fine, denominator, -1))
    witnesses, primitive = populations(coarse, fine, denominator)
    report(witnesses, primitive)
    if np.count_nonzero(witnesses)*28800 >= PRIMARY*80773:
        report(witnesses, primitive, screen(coarse, fine, denominator))
