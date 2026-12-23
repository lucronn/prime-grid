"""Check odd-prime projections of the unit count on the saved Proth mask."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import gcd, prod
from pathlib import Path
from random import Random
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np
from flint import fmpz

from proth_divisor_band import LIMIT, MASK, MASK_DIGEST, RATE, SURVIVORS, probability_bounds
from proth_divisor_derivative import decode
from proth_divisor_order import M, WIDTH, family, products


HERE = Path(__file__).resolve().parent
WORD = 1 << 64
HALF = WIDTH // 2
BLOCK = 2_950_000


def multiplier(j, factors):
    return prod(p for i, p in enumerate(factors) if j & (1 << i))


def tables(factors, mask):
    """Exact binary data for both arithmetic checks, in little endian order."""
    if sys.byteorder != 'little':
        raise RuntimeError("the native reader requires a little-endian host")
    data = bytearray(mask)
    left = products(factors[:HALF])
    right = products(factors[HALF:])
    for p in factors:
        scale = pow(2, M, p)
        data.extend(p.to_bytes(16, "little"))
        data.extend(pow(-p, -1, WORD).to_bytes(8, "little"))
        for a, b in zip(left, right):
            x = a*scale % p
            data.extend(((x << 128) % p).to_bytes(16, "little"))
            data.extend(((x << 192)//p).to_bytes(24, "little"))
            data.extend((b % p).to_bytes(16, "little"))
    return data


def minima(factors, mask):
    with TemporaryDirectory(dir=HERE) as temp:
        exe = Path(temp)/"channels"
        subprocess.run(["c++", "-std=c++17", "-Wall", "-Wextra", "-O3",
                        str(HERE/"proth_divisor_channels.cpp"), "-o", str(exe)], check=True)
        data = tables(factors, mask)
        report = subprocess.run([str(exe)], input=data, capture_output=True, check=True)
    rows = report.stdout.decode().splitlines()
    assert len(rows) == WIDTH
    total = 0
    records = []
    for i, (p, row) in enumerate(zip(factors, rows)):
        bit, count, j, hi, lo, lower = map(int, row.split())
        assert bit == i and not j & (1 << i)
        assert mask[j//8] & (1 << (j % 8))
        residue = hi*WORD+lo
        assert residue == (1 + pow(2, M, p)*multiplier(j, factors)) % p
        assert lower*p <= (residue-1)*WORD < (lower+4)*p
        total += count
        records.append((residue, i, j, lower))
    assert total == 150_701_533
    print("Absent-bit pairs, minimum (residue, bit, label, lower bucket):", total, min(records))
    print("Minimum certified independently from below:", min(row[3] for row in records) << 60)
    assert min(records) == (389_411_854_920_518_221_826_009_141_675, 22, 33_845_561, 337_760_941_704)
    assert min(row[3] for row in records) > 1 << 38
    return records


def recover(units, one, m, w, cap):
    """Read Bw F'(0)/F(0) from bounded residues, allowing nonunit denominators."""
    modulus = w**(cap+1)
    units %= modulus
    one %= modulus
    common = gcd(units, modulus)
    if w**cap % common:
        raise OverflowError("need another digit in at least one channel")
    if w*one % common:
        raise ValueError("incompatible numerator")
    return pow(2, m, w)*(w*one//common)*pow(units//common, -1, w) % w


def direct_counts(n):
    """Independent enumeration for small products."""
    powers = set()
    for prime, exponent in fmpz(n).factor():
        for k in range(1, exponent+1):
            powers.add(int(prime)**k)
    units = one = 0
    for x in range(n):
        divisor = gcd(n, x)
        units += divisor == 1
        one += divisor in powers
    return units, one


def small_checks():
    tested = direct = contaminated = 0
    for m in range(2, 14, 2):
        factors = (3, 5, 7)
        w = prod(factors)
        options = products(factors)[1:]
        for size in range(1, len(options)+1):
            for labels in combinations(options, size):
                inputs = [1+(h << m) for h in labels]
                n = prod(inputs)
                if gcd(w, n) != 1:
                    continue
                hits = {a for a in inputs if fmpz(a).is_prime()}
                units, one = 1, 0
                clean = True
                for prime, power in fmpz(n).factor():
                    r = int(prime)
                    if r not in hits and gcd(w, r-1) > 1:
                        clean = False
                    lift = r**(power-1)
                    one = lift*((r-1)*one+units)
                    units *= (r-1)*lift
                if n <= 100_000:
                    assert direct_counts(n) == (units, one)
                    direct += 1
                if not clean:
                    contaminated += 1
                    continue
                expected = sum(w//h for h, a in zip(labels, inputs) if a in hits)
                assert recover(units, one, m, w, len(hits)) == expected % w
                tested += 1
    assert direct and tested and contaminated
    print("Clean toy groups, direct checks, groups failing the condition:", tested, direct, contaminated)


def example_projections(factors, mask):
    w = prod(factors)
    ceiling = prod(p+1 for p in factors)-w
    assert ceiling.bit_length() == 3105 and ceiling < w
    rng = Random(3105)
    for size in range(9):
        for _ in range(32):
            labels = set()
            while len(labels) < size:
                j = rng.randrange(1 << WIDTH)
                if mask[j//8] & (1 << (j % 8)):
                    labels.add(j)
            modulus = w**(size+1)
            units = rng.randrange(1, modulus)
            while gcd(units, w) != 1:
                units = rng.randrange(1, modulus)
            one = rng.randrange(modulus)
            total = pattern = 0
            scale = pow(2, M, modulus)
            for j in labels:
                h = multiplier(j, factors)
                total += w//h
                pattern |= j
                one = (one*scale*h+units) % modulus
                units = units*scale*h % modulus
            assert gcd(units, w) == multiplier(pattern, factors)
            assert recover(units, one, M, w, size) == total <= ceiling
            if size <= 2:
                assert decode(total) == (size, sorted(labels))
    print("Planted projections:", 9*32, "Maximum sum bits:", ceiling.bit_length())


def ordered_block(mask, byte_filter, size=BLOCK):
    """Materialize only the chosen 32-bit labels, scanning the mask in chunks."""
    labels = np.empty(size, dtype=np.uint32)
    used = 0
    for start in range(0, len(mask), 65536):
        data = np.frombuffer(mask[start:start+65536], dtype=np.uint8)
        indices = np.flatnonzero(np.unpackbits(data & byte_filter, bitorder="little"))
        count = min(len(indices), size-used)
        labels[used:used+count] = 8*start+indices[:count]
        used += count
        if used == size:
            return labels
    raise ValueError("insufficient labels")


def isolate(first, second, present):
    """Query one anchor per group. An implicit final position means no hit."""
    if present(0, first):
        bit, rows, end = 0, first, len(first)
    else:
        bit, rows, end = 1, second, len(second)+1
    start = 0
    while end-start > 1:
        mid = (start+end)//2
        if present(bit, rows[start:mid]):
            end = mid
        else:
            start = mid
    return int(rows[start]) if start < len(rows) else None


def enumerated_search():
    """Run the same traversal on actual counts, including an interfering factor."""
    cases = [
        (4, (7, 13, 19), [1, 3], [2, 6], 1),
        (4, (13, 7, 19), [1, 3], [2, 6], 2),
        (4, (7, 13, 19), [3], [2, 6], None),
        (5, (3, 5, 7), [3], [2], 3),
    ]
    for m, factors, first, second, expected in cases:
        inputs = [1+(h << m) for h in products(factors)]

        def query(bit, labels):
            modulus = prod(inputs[j] for j in labels)
            count = sum(gcd(x, modulus) == 1 for x in range(modulus))
            return count % factors[bit] == 0

        found = isolate(first, second, query)
        assert found == expected
        if found is None:
            assert not any(fmpz(inputs[j]).is_prime() for j in first+second)
        elif inputs[found] == 481:
            assert 481 == 13*37 and pow(3, 240, 481) != 480
        else:
            n = inputs[found]
            assert n == 113 and pow(3, (n-1)//2, n) == n-1 and fmpz(n).is_prime()
    print("Enumerated searches: first hit, second hit, empty, composite rejected")


def planted_search(mask):
    first = ordered_block(mask, 0b00101010)  # 1,3,5 mod 8
    second = ordered_block(mask, 0b11000100)  # 2,6,7 mod 8
    assert np.all(first & 1) and np.all(second & 2)
    rng = Random(5900000)
    cases = [set(), {first[0]}, {first[-1]}, {second[0]}, {second[-1]}]
    for size in range(1, 9):
        for _ in range(64):
            cases.append({rng.choice((first, second))[rng.randrange(BLOCK)] for _ in range(size)})
    worst = [0, 0]
    for planted in cases:
        calls = visits = 0

        def query(bit, labels):
            nonlocal calls, visits
            calls += 1
            visits += len(labels)
            assert len(labels) and labels[0] & (1 << bit)
            for j in planted:
                index = labels.searchsorted(j)
                if index < len(labels) and labels[index] == j:
                    return True
            return False

        result = isolate(first, second, query)
        assert (result in planted) if planted else (result is None)
        worst = [max(worst[0], calls), max(worst[1], visits)]
    assert worst == [23, 2*BLOCK]
    print("Last labels:", int(first[-1]), int(second[-1]))
    print("Planted searches, max queries and visits:", len(cases), *worst)


def bounds():
    root_bits = (M+3225+1)//2
    rough = 1+Fraction(root_bits//22, LIMIT)
    assert rough < Fraction(2801, 1000)
    harmonic = 1+root_bits*Fraction(694, 1000)
    tail = harmonic/(1 << 125)
    # Both a small qualifying prime and its small complementary divisor
    # lie in one of two progressions with step 2p. In the anchor case
    # the progressions coincide.
    all_risk = SURVIVORS*WIDTH*rough*(2*tail+Fraction(1, 1 << 98))
    anchored = 2*BLOCK*rough*tail
    lower = probability_bounds(2*BLOCK, RATE)[0][0]-anchored
    print("Full and anchored risk upper bounds:", float(all_risk), float(anchored))
    print("Modeled lower bound, seconds per visit:", float(lower), 27_022_998/(2*BLOCK))
    assert all_risk < Fraction(73, 10**22) and anchored < Fraction(45, 10**24)
    assert lower > Fraction(50138, 100000)


def main():
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    start = perf_counter()
    mask = MASK.read_bytes()
    assert sha256(mask).hexdigest() == MASK_DIGEST and not mask[0] & 1
    factors = family()
    minima(factors, mask)
    print("Seconds through native checks:", round(perf_counter()-start, 3), flush=True)
    small_checks()
    example_projections(factors, mask)
    enumerated_search()
    planted_search(mask)
    bounds()
    print("Elapsed seconds:", round(perf_counter()-start, 3))


if __name__ == "__main__":
    main()
