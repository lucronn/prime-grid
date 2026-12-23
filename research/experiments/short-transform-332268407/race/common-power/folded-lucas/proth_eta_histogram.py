"""Recover up to two raw odd divisor counts from small residue tables."""

import argparse
from hashlib import sha256
from itertools import combinations
from math import isqrt, prod
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter

from flint import fmpz

from proth_eta import CLEAN, COUNT, EXPONENT, HERE, MASK, special_multipliers
from proth_eta_band import BAND, LE, RECORD_DIGEST, selected
from proth_eta_band31 import (DIGEST as BAND31_SHA, FILE as BAND31, LIVE, LIVE_SHA,
                              current_mask, selection_model)
from proth_eta_binary import LIVE_SHA as PREVIOUS_SHA, SIZES, tail_records
from proth_eta_erasure import trial_support, verified_tile
from proth_eta_poles import coefficient_records
from proth_eta_smooth import smooth_records


MODULI = (5, 7, 9, 11, 13, 19, 23, 29, 31, 37, 41, 43)
PREFIX = (23, 17, 78, 928, 5270, 388806, 2518611, 102633818, 1242153979,
          95363083883, 1243613139006, 5604216921116)
PREFIX_SHA = "f9ebd9c8cd49d600a9e6bc6052ff7d9ec44ad1c9ff5575951a3179b523ab6925"


def prefix_table():
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/"eta"
        subprocess.run(["c++", "-std=c++17", "-O3", "-Wall", "-Wextra",
                        str(HERE/"proth_eta.cpp"), "-o", exe], check=True)
        start = perf_counter()
        run = subprocess.run([exe, "--pair-prefix"], capture_output=True, check=True)
        print("Native prefix seconds", round(perf_counter()-start, 3))
    raw = run.stdout
    assert len(raw) == COUNT//8
    bits = int.from_bytes(raw, "little")
    clean = int.from_bytes(MASK.read_bytes(), "little")
    assert clean & bits == clean
    assert int(run.stderr) == 468_424_548 and bits.bit_count() == 22_173_966
    assert sha256(raw).hexdigest() == PREFIX_SHA
    print("Incidences, odd positions, digest", int(run.stderr), bits.bit_count(), sha256(raw).hexdigest())
    return tuple(fold(bits, q) for q in MODULI)


def fold(bits, q):
    """Reduce a binary polynomial modulo X^q+1, grouping coefficients by residue."""
    stride = q
    while stride < bits.bit_length():
        stride *= 2
    while stride > q:
        stride //= 2
        bits = (bits >> stride) ^ (bits & ((1 << stride)-1))
    return bits


def combine(left, right):
    return tuple(x ^ y for x, y in zip(left, right, strict=True))


def direct(labels):
    rows = [0]*len(MODULI)
    for label in labels:
        for i, q in enumerate(MODULI):
            rows[i] ^= 1 << (label % q)
    return tuple(rows)


def pack(rows):
    """Drop residue -1 in each row. A singleton can then be paired with -1."""
    output = 0
    shift = 0
    for q, row in zip(MODULI, rows, strict=True):
        if not 0 <= row < (1 << q):
            raise ValueError("row exceeds its residue range")
        output |= (row & ((1 << (q-1))-1)) << shift
        shift += q-1
    return output.to_bytes(32, "little")


def unpack(raw):
    """Complete each row to even parity, inserting the virtual -1 if necessary."""
    if len(raw) != 32:
        raise ValueError("expected 256 low-first bits in 32 bytes")
    code = int.from_bytes(raw, "little")
    rows = []
    for q in MODULI:
        row = code & ((1 << (q-1))-1)
        code >>= q-1
        rows.append(row | ((row.bit_count() % 2) << (q-1)))
    return tuple(rows)


def crt(terms):
    value, modulus = 0, 1
    for r, q in terms:
        value += modulus*((r-value)*pow(modulus, -1, q) % q)
        modulus *= q
    return value


def decode(rows):
    """Invert even rows for a two-point set in [-1, COUNT), or reject."""
    sums = []
    squares = []
    for q, row in zip(MODULI, rows, strict=True):
        if row.bit_count() not in (0, 2):
            return None
        if row:
            low = (row & -row).bit_length()-1
            high = row.bit_length()-1
            sums.append((low+high, q))
            squares.append(((high-low)**2, q))
        else:
            squares.append((0, q))
    if not sums:
        return ()
    modulus = prod(q for _, q in sums)
    first_sum = crt(sums)
    for square in range(crt(squares), COUNT**2+1, prod(MODULI)):
        diff = isqrt(square)
        if not diff or diff**2 != square:
            continue
        # Lift the sum into [diff-2, 2*COUNT-2-diff] with the required parity.
        minimum = diff-2
        total = minimum+(first_sum-minimum) % modulus
        if (total-diff) % 2:
            total += modulus
        if total > 2*COUNT-2-diff:
            continue
        left, right = (total-diff)//2, (total+diff)//2
        # A real solution has diff divisible by the product of the empty rows.
        # This forces uniqueness of its sum lift, even for composite q=9.
        if direct((left, right)) == rows:
            return (right,) if left == -1 else (left, right)
    return None


def eligible_triples(rows, mask, limit=COUNT):
    """List all eligible triples when the distinct rows determine their sum."""
    if max(row.bit_count() for row in rows) != 4:
        return []
    # Packed triples have a fourth, virtual position at -1.
    terms = []
    residues = {}
    for q, row in zip(MODULI, rows, strict=True):
        raw = row ^ (1 << (q-1))
        if raw.bit_count() not in (1, 3):
            return []
        values = tuple(r for r in range(q) if raw & (1 << r))
        if len(values) == 3:
            terms.append((sum(values), q))
        residues[q] = values
    if prod(q for _, q in terms) <= 3*(limit-1):
        return []
    total = crt(terms)
    if total > 3*(limit-1):
        return []
    for q, values in residues.items():
        if len(values) == 1:
            repeated = (total-values[0])*pow(2, -1, q) % q
            residues[q] = tuple(sorted((values[0], repeated, repeated)))

    # Lift at most three choices per row. Stop when every possible label
    # is uniquely represented, then enforce the remaining congruences.
    candidates = [0]
    step = 1
    for q in reversed(MODULI):
        choices = set(residues[q])
        if step < limit:
            inverse = pow(step, -1, q)
            candidates = [x + step*((r-x)*inverse % q)
                          for x in candidates for r in choices]
            step *= q
            candidates = [x for x in candidates if x < limit]
        else:
            candidates = [x for x in candidates if x % q in choices]
    live = {x for x in candidates if selected(mask, x)}
    results = []
    for x, y in combinations(sorted(live), 2):
        z = total-x-y
        if z <= y or z not in live:
            continue
        if all(tuple(sorted((x % q, y % q, z % q))) == wanted
               for q, wanted in residues.items()):
            results.append((x, y, z))
    return results


class LocalBins:
    """One cyclic polynomial per modulus and a common parity bit."""

    def __init__(self, m, q):
        self.q = q
        self.modulus = 27 if q == 9 else q
        self.period = 9 if q == 9 else q-1
        if q == 9:
            generator = 4
        else:
            generator = next(g for g in range(2, q)
                             if len({pow(g, j, q) for j in range(q-1)}) == q-1)
        self.logs = {pow(generator, j, self.modulus): j for j in range(self.period)}
        self.weight = [self.weight_at(x) for x in range(self.modulus)]
        w = pow(2, m, self.modulus)
        self.indices = [self.weight[(1+w*(2+3*t)) % self.modulus] for t in range(q)]
        assert len(set(self.indices)) == q
        self.bits = 0

    def weight_at(self, x):
        if self.q == 9 and x % 3 == 2:
            x = -x % 27
        return self.logs.get(x)

    def add(self, a, b):
        left = self.weight[a % self.modulus]
        right = self.weight[b % self.modulus]
        if left is not None and right is not None:
            self.bits ^= 1 << ((left+right) % self.period)

    def row(self, parity):
        missing = parity ^ (self.bits.bit_count() % 2)
        result = 0
        for t, k in enumerate(self.indices):
            bit = missing if k is None else (self.bits >> k) & 1
            result |= bit << t
        return result


def below(a, b, m, bits):
    """Apply a leading-bit product gate, including when one operand is short."""
    shift_a = max(a.bit_length()-bits-2, 0)
    shift_b = max(b.bit_length()-bits-2, 0)
    low = ((a >> shift_a)*(b >> shift_b)) << (shift_a+shift_b)
    return low <= ((3 << bits)-1) << m


def small(m, bits):
    size = 1 << bits
    w = 1 << m
    cut = 3*size
    stop = 1 << ((m+bits+3)//2)
    assert w > cut**2
    bins = [LocalBins(m, q) for q in MODULI]
    parity = 0
    small_side = []
    for a in range(1, cut, 2):
        if a % 3:
            first = (-(1+2*w)*pow(3*w, -1, a)) % a
            small_side.extend(range(first, size, a))
    large_side = []
    for a in range(cut+1, stop, 2):
        b = pow(a, -1, w)
        if b <= cut or a*b % 3 != 2 or (b < stop and a % 3 != 1):
            continue
        h = a*b >> m
        assert below(a, b, m, bits) == (h < cut)
        if h >= cut:
            continue
        for table in bins:
            table.add(a, b)
        parity ^= 1
        large_side.append(h//3)
    rows = tuple(table.row(parity) for table in bins)
    assert rows == direct(large_side)
    expected = []
    for t in range(size):
        n = 1+w*(2+3*t)
        tau = prod(int(e)+1 for _, e in fmpz(n).factor())
        if tau % 4 == 2:
            expected.append(t)
    result = combine(direct(small_side), rows)
    assert result == direct(expected)
    if len(expected) <= 2:
        assert decode(unpack(pack(result))) == tuple(expected)
    print("Complete case", m, bits, "pairs by side", len(small_side),
          len(large_side), "odd labels", len(expected))
    return len(expected)


def archived():
    bins = [LocalBins(EXPONENT, q) for q in MODULI]
    records = verified_tile(trial_support())+tail_records()
    for a, t in records:
        for table in bins:
            modulus = a*table.modulus
            rem = (1+(2+3*t)*pow(2, EXPONENT, modulus)) % modulus
            assert rem % a == 0
            table.add(a, rem//a)
    result = tuple(table.row(len(records) % 2) for table in bins)
    assert result == direct(t for _, t in records)
    assert unpack(pack(result)) == result
    print("Actual factor pairs checked", len(records))


def controls():
    assert unpack(pack(PREFIX)) == PREFIX
    assert prod(MODULI) > COUNT**2//4
    assert sum(q-1 for q in MODULI) == 256
    rng = Random(828)
    labels = [0, 1, COUNT//2, COUNT-2, COUNT-1]
    # A difference divisible by the first six moduli erases all six rows.
    labels.append(prod(MODULI[:6]))
    labels.extend(rng.sample(range(2, COUNT//2), 94))
    assert len(set(labels)) == 100
    for n in range(3):
        for pair in combinations(sorted(labels), n):
            rows = direct(pair)
            assert decode(unpack(pack(rows))) == pair
    assert decode(unpack(pack(direct([0, 1, 2])))) is None
    for distance in (18_199_449, 17_215_695, 19_684_665, COUNT-1):
        for start in (-1, 0, COUNT-distance-1):
            pair = (start, start+distance)
            expected = pair[1:] if start == -1 else pair
            assert decode(unpack(pack(direct(pair)))) == expected
    bits = rng.getrandbits(2345)
    expected = direct(i for i in range(2345) if bits >> i & 1)
    assert tuple(fold(bits, q) for q in MODULI) == expected
    print("Checked 5051 supports including collisions and endpoints")
    hits = [small(*case) for case in ((13, 3), (17, 4), (21, 6), (25, 7), (27, 8))]
    assert min(hits) <= 2 < max(hits)
    archived()


def raw_exclusions():
    """Show each factor exclusion since the 28-bit clean mask also has even parity."""
    clean = bytearray(MASK.read_bytes())
    for t in special_multipliers():
        clean[t//8] &= ~(1 << (t % 8))
    assert int.from_bytes(clean, "little").bit_count() == CLEAN
    squares = [(p, pow(2, EXPONENT, p), {x*x % p for x in range(p)})
               for p in range(5, 314) if fmpz(p).is_prime()]
    witnesses = []

    def exclude(t, q):
        if not selected(clean, t):
            return
        h = 2+3*t
        residue = (1+h*pow(2, EXPONENT, q*q)) % (q*q)
        assert residue and residue % q == 0
        if q % 24 == 17:
            witness = next(p for p, w, sq in squares if q*(1+h*w) % p not in sq)
            witnesses.append(witness)
        clean[t//8] &= ~(1 << (t % 8))

    data = BAND.read_bytes()
    assert sha256(data).hexdigest() == RECORD_DIGEST
    for t, q in LE.iter_unpack(data):
        exclude(t, q)
    for t, q, _ in coefficient_records():
        exclude(t, q)
    for q, t in verified_tile(trial_support())+tail_records():
        exclude(t, q)
    for t, q, *_ in smooth_records(clean):
        exclude(t, q)
    assert sha256(clean).hexdigest() == PREVIOUS_SHA
    assert (CLEAN-SIZES["full"], len(witnesses), max(witnesses)) == (397_041, 49_327, 67)
    data = BAND31.read_bytes()
    assert sha256(data).hexdigest() == BAND31_SHA
    for t, q in LE.iter_unpack(data):
        exclude(t, q)
    assert sha256(clean).hexdigest() == LIVE_SHA
    assert int.from_bytes(clean, "little").bit_count() == LIVE
    print("Removed raw labels, nonresidue checks, maximum witness",
          CLEAN-LIVE, len(witnesses), max(witnesses))


def recover(tail, known=PREFIX, limit=COUNT):
    rows = combine(unpack(pack(known)), tail)
    support = decode(rows)
    if support is None:
        triples = eligible_triples(rows, current_mask(), limit)
        if len(triples) == 1:
            print("Eligible for a Proth check under the three-eligible-hit assumption", triples[0])
        else:
            print("Inconclusive, compatible eligible triples returned", len(triples))
        return
    if any(t >= limit for t in support):
        print("Decoded labels outside the search interval")
        return
    print("Raw labels under the two-hit assumption", support)
    if support:
        mask = current_mask()
        eligible = [t for t in support if mask[t//8] >> (t % 8) & 1]
        print("Eligible for a Proth check", eligible)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--rebuild", action="store_true", help="Recompute every small factor pair")
    parser.add_argument("--tail", type=Path, help="Packed parity rows from the larger factor pairs")
    args = parser.parse_args()
    controls()
    selection_model()
    if args.rebuild:
        raw_exclusions()
        assert prefix_table() == PREFIX
    if args.tail:
        recover(unpack(args.tail.read_bytes()))
