"""Aggregate whole families of divisor pairs without expanding their products."""

import argparse
from collections import Counter
from hashlib import sha256
from math import isqrt, prod
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter

from flint import fmpz

from proth_eta import (COUNT, EXPONENT, HERE, MASK, POSSIBLE, POWER_DIGEST,
                       special_multipliers)
from proth_eta_band import BAND, RECORD_DIGEST, LE, selected
from proth_eta_band31 import FILE as BAND31, DIGEST as BAND31_SHA, LIVE, OTHER
from proth_eta_bundle import CORE_TAIL, EXTRA_TAIL, LABEL, UNRESTRICTED_TAIL, verify
from proth_eta_histogram import MODULI, PREFIX, combine, direct, fold, pack, recover, unpack


SMOOTH = (22, 97, 465, 1327, 7432, 415787, 5744103, 470482328, 360859817,
          122518421085, 1680758926054, 7678536716078)
TOTAL = 138_213_285_959
PREFIX_COUNT = 468_424_548
EXTRA_PRIMES = (2_239_719_301, 2_440_740_457, 2_654_387_401, 2_776_231_361,
                4_253_086_657, 5_362_199_761, 6_874_718_401, 8_368_252_993,
                20_451_836_809, 63_661_281_217)


def rebuild():
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/"eta"
        subprocess.run(["c++", "-std=c++17", "-O3", "-Wall", "-Wextra",
                        str(HERE/"proth_eta.cpp"), "-o", exe], check=True)
        start = perf_counter()
        result = subprocess.run([exe, "--smooth-pairs"], capture_output=True, check=True)
        print("Sieve seconds", round(perf_counter()-start, 3))
    rows = [list(map(int, line.split())) for line in result.stderr.splitlines()]
    primes, lost, counts, *exceptions = rows
    assert primes == [14_630_843, 1_906_816_620_981_654, 160_646_580]
    assert lost == [48_670]
    assert result.stdout[:COUNT//8] == MASK.read_bytes()
    possible = result.stdout[COUNT//8:]
    assert sha256(possible).hexdigest() == POWER_DIGEST
    bits = int.from_bytes(possible, "little")
    assert bits.bit_count() == POSSIBLE
    assert tuple(fold(bits, q) for q in MODULI) == SMOOTH

    total, number = counts
    assert number == len(exceptions) == 2
    large = {}
    for t, initial, *records in exceptions:
        # At most 15 distinct prime powers fit in the initial divisor count.
        size = 125*(initial.bit_length()-1)
        ways = initial
        previous = 0
        for prime, order in zip(records[::2], records[1::2], strict=True):
            assert previous < prime < 2**28 and fmpz(prime).is_prime()
            modulus = prime**(order+1)
            residue = (1+(2+3*t)*pow(2, EXPONENT, modulus)) % modulus
            assert residue and residue % (modulus//prime) == 0
            size += prime.bit_length()*order
            ways *= order+1
            previous = prime
        assert size <= 2376 and ways % 2 == (bits >> t & 1)
        large[t] = ways
        total += ways
    assert large == {682: 2**20, 174_762: 2**37}
    assert total == TOTAL
    print("Smooth pairs, exceptional counts", total, large)


def even_parity(t, prime):
    """A valuation-one prime leaves a nonsquare cofactor."""
    assert fmpz(prime).is_prime()
    h = 2+3*t
    residue = (1+h*pow(2, EXPONENT, prime**2)) % (prime**2)
    assert residue and residue % prime == 0
    if prime % 24 == 17:
        assert any(pow(prime*(1+h*pow(2, EXPONENT, p)), (p-1)//2, p) == p-1
                   for p in range(5, 314, 2) if fmpz(p).is_prime())


def extra_labels():
    """Two algebraic products and the remaining smooth-order exclusions."""
    cubic, quartic = 1_568_424, 47_601_666
    assert 2+3*cubic == 2*133**3 and (EXPONENT+1) % 3 == 0
    x = 133*pow(2, (EXPONENT+1)//3, 33)
    assert x % 3 == 1 and ((x+1) % 11, (x*x-x+1) % 11) == (10, 7)
    assert {10, 7}.isdisjoint({i*i % 11 for i in range(11)})
    assert 2+3*quartic == 8*65**4 and (EXPONENT+1) % 4 == 0
    v = 65*pow(2, (EXPONENT+1)//4, 7)
    assert ((2*v*v-2*v+1) % 7, (2*v*v+2*v+1) % 7) == (5, 6)
    assert {5, 6}.isdisjoint({i*i % 7 for i in range(7)})
    labels = {cubic, quartic}
    for q in EXTRA_PRIMES:
        t, rem = divmod((-pow(2, -EXPONENT, q)) % q, 3)
        assert rem == 2 and t < COUNT
        even_parity(t, q)
        labels.add(t)
    assert len(labels) == 12
    return labels


def band_products():
    counts = Counter()
    special = special_multipliers()
    mask = MASK.read_bytes()
    for path, digest in ((BAND, RECORD_DIGEST), (BAND31, BAND31_SHA)):
        raw = path.read_bytes()
        assert sha256(raw).hexdigest() == digest
        for t, q in LE.iter_unpack(raw):
            if t in special:
                even_parity(t, q)
            counts[t] += 1
    assert Counter(counts.values()) == {1: 548_008, 2: 15_856, 3: 292, 4: 7}
    total = sum((1 << k)-1 for k in counts.values())
    assert total == 597_725
    # Every nonempty subset contributes at the same label, an odd number of times.
    extra = extra_labels()
    assert extra.isdisjoint(counts) and all(selected(mask, t) for t in extra)
    assert len(special.intersection(counts)) == 42 and len(special & extra) == 2
    assert POSSIBLE-len(counts)-len(extra) == LIVE+OTHER == 5_825_802
    assert LABEL not in counts and LABEL not in extra and not selected(mask, LABEL)
    mask = bytearray(COUNT//8)
    for t in counts:
        mask[t//8] |= 1 << (t % 8)
    data = int.from_bytes(mask, "little")
    rows = tuple(fold(data, q) for q in MODULI)
    assert direct(counts) == rows
    return total+len(extra), combine(rows, direct(extra))


def controls():
    checked = 0
    for exponent in (13, 17, 21):
        for label in range(64):
            n = 1+((2+3*label) << exponent)
            part = 1
            factors = []
            for p, order in fmpz(n).factor():
                if p <= 13:
                    part *= int(p)**order
                    factors.append(order)
            if part*part >= n:
                continue
            direct_count = sum(part % a == 0 for a in range(1, part+1))
            assert direct_count == prod(e+1 for e in factors)
            assert (direct_count % 2 == 1) == all(e % 2 == 0 for e in factors)
            if direct_count % 2 == 0:
                continue
            scale = isqrt(part)
            cofactor = n//part
            assert scale*scale*cofactor == n
            pairs = [(scale*d, scale*(cofactor//d))
                     for d in range(2, isqrt(cofactor)+1) if cofactor % d == 0]
            equal_parts = []
            for a in range(1, isqrt(n)+1):
                if n % a:
                    continue
                b = n//a
                if is_balanced(a, b):
                    equal_parts.append((a, b))
            assert pairs == equal_parts
            raw = sum(n % a == 0 for a in range(1, isqrt(n)+1))
            assert (raw-len(pairs)) % 2 == 1
            checked += 1
    print("Proper cofactor controls", checked)


def is_balanced(a, b):
    """Require equal small-prime parts and a nontrivial remainder on each side."""
    for prime in (2, 3, 5, 7, 11, 13):
        while a % prime == 0 and b % prime == 0:
            a //= prime
            b //= prime
        if a % prime == 0 or b % prime == 0:
            return False
    return a > 1 and b > 1


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--rebuild", action="store_true", help="Regenerate the smooth pair counts")
    parser.add_argument("--residual", type=Path, help="Packed parity of proper cofactor pairs")
    args = parser.parse_args()
    controls()
    if args.rebuild:
        rebuild()
    verify()
    count, rows = band_products()
    large = combine(SMOOTH, PREFIX)
    known = combine(SMOOTH, rows)
    assert pack(known).hex() == "d47b8fba73713e86184a9e3be8cbc882c9ba697e66b14b63ccb34933097ad278"
    print("Smooth tail", TOTAL-PREFIX_COUNT, pack(large).hex())
    print("Archived products and twelve extra pairs", count, pack(rows).hex())
    assert EXTRA_TAIL % 2 == 0
    # The two algebraic pairs have much larger smaller factors.
    limited = TOTAL-PREFIX_COUNT+count-2+EXTRA_TAIL
    unrestricted = TOTAL-PREFIX_COUNT+count+UNRESTRICTED_TAIL-CORE_TAIL
    assert limited == 9_227_086_737_195_722_698
    assert unrestricted == 1_180_591_620_717_717_809_100
    print("Capped and unrestricted tail subtotals", limited, unrestricted)
    print("Known unrestricted tail", pack(combine(large, rows)).hex())
    print("Combined with small prefix", pack(known).hex())
    if args.residual:
        recover(unpack(args.residual.read_bytes()), known)
