"""Whole-grid order thresholds, direct word checks, and reduced product tests."""
from argparse import ArgumentParser
from math import prod
from pathlib import Path
from statistics import median
from subprocess import check_output, run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_parallel_sqholdout import SURVIVING, survivor_flags
from grid_parallel_sqjoint import checkpoints, halves, locations, shares_factors, signed_product
from grid_parallel_sqprimitive import HEIGHT, LAST, LOWER, exponents

S, T = 166_096_510, 104_795_194
BINARY_END, TERNARY_START = 26_198_776, 26_198_798
SCALE = 1 << 64
ERROR = 43*256
# Divisors of the 21 labels that meet neither threshold, in increasing r.
GAP_FACTORS = (349, 2389, 454501, 66889, 13, 13, 13, 11497, 109, 73, 5869,
               16802449, 37, 145501, 13, 13, 13, 6065053, 7717, 37, 1069)
# Fields after "Window": base, exponent, positions, minimum low word, index,
# minimum one's complement, index. Times and memory vary by machine.
EXPECTED = (
    (2, S, 26_198_806, 43_219_177_782, 43_502_491, 6_265_039_623, 49_288_564),
    (3, T, 26_198_797, 2_178_511_553_671, 20_316_803, 467_579_656_530, 12_734_807),
)


def native(full):
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"cross"
        flags = check_output(["rtk", "proxy", "pkg-config", "--cflags", "--libs", "gmpxx"],
                             text=True).split()
        run(["rtk", "proxy", "clang++", "-std=c++17", "-O3", "-mcpu=native", "-Wall",
             "-Wextra", "-Wno-deprecated-literal-operator", Path(__file__).with_suffix(".cpp"),
             *flags, "-o", exe], check=True)
        if not full:
            run(["rtk", "proxy", exe], check=True)
            return
        for record, split in zip(EXPECTED, (BINARY_END, TERNARY_START)):
            base, exponent = record[:2]
            lines = check_output(["rtk", "proxy", exe, str(base), str(split), str(exponent)],
                                 text=True).splitlines()
            print(*lines, sep="\n")
            assert lines[-1].startswith("Window ")
            assert tuple(map(int, lines[-1].split()[1:8])) == record


def parameters():
    log3 = arb(3).log()/arb(2).log()
    assert LOWER < (log3-1)*SCALE/2 < LOWER+1
    assert HEIGHT > LAST*log3
    flags = survivor_flags()
    assert flags.sum() == SURVIVING
    half = LAST//2
    points = [np.argmax(flags)+1, half-np.argmax(flags[:half][::-1]),
              half+np.argmax(flags[half:])+1, LAST-np.argmax(flags[::-1])]
    addresses = [(int(r), 4*exponents(int(r))[0]+2, 4*int(r)+2) for r in points]
    assert addresses == [(9,332192762,38), (BINARY_END,S,104795106),
                         (TERNARY_START,166096366,T), (52397571,74,209590286)]
    assert not flags[BINARY_END:TERNARY_START-1].any()
    limit = 4*HEIGHT+10+2*log3
    assert limit-2*S < -194 and limit-2*T*log3 < -80
    assert len(GAP_FACTORS) == TERNARY_START-BINARY_END-1
    for r, p in enumerate(GAP_FACTORS, BINARY_END+1):
        v, _ = exponents(r)
        assert fmpz(p).is_prime()
        assert (1+pow(2, 4*v+2, p)*pow(3, 4*r+2, p)) % p == 0
    print("Direct gap certificates", len(GAP_FACTORS), max(GAP_FACTORS))
    for base, _, count, low, _, high, _ in EXPECTED:
        assert count == (LAST-BINARY_END if base == 2 else TERNARY_START-1)
        assert low > 2**30+ERROR and high > 2**30+ERROR
    print("First, flanks and last", addresses)
    log_e = addresses[0][1] + addresses[-1][2]*log3
    log_start = S-1 + (T-1)*log3
    bits = (SURVIVING*332_192_817-626_677_640_508_607-19_090_869_420_366)//3
    steps = int(log_e.floor().unique_fmpz())
    print("log2(E), log2(E0)", log_e, log_start)
    print("LCM lower bound in bits and write years", bits, bits*steps/(8*320e9*365*86400))


def direct_words():
    """Independently evaluate both extrema in each interval with FLINT."""
    for base, s, _, low, r_lo, high, r_hi in EXPECTED:
        for r, word in ((r_lo, low), (r_hi, SCALE-1-high)):
            v, _ = exponents(r)
            a, b = 4*v+2, 4*r+2
            if base == 2:
                assert s-a > 64
                exact = int(((fmpz(3)**b) >> (s-a-64)) % SCALE)
            else:
                den = fmpz(3)**(s-b)
                result = (fmpz(1) << a) % den
                exact = int((result << 64)//den)
            print("D base, position, exact word, floor difference", base, r, exact, exact-word)
            assert 0 <= exact-word < ERROR


def certified(labels, d):
    """Direct analogue of the fractional-part certificate at reduced height."""
    for item in labels:
        n = item.n
        if n-1 >= d*d:
            return False
        residue = (n-1) % d
        if residue and residue*d <= n-1:
            return False
    return True


def thresholds(labels):
    # Use the least cutoffs passing the sufficient cross check.
    a = min(i.a for i in labels if certified(labels, 1 << i.a))
    b = min(i.b for i in labels if certified(labels, 3**i.b))
    return a, b


def combined(labels, a, b, use_lcm=False):
    modulus = fmpz(1)
    for item in labels:
        modulus = modulus.lcm(item.n) if use_lcm else modulus*item.n
    small = fmpz(3)**(b-1) << (a-1)
    extension = fmpz(3)**(max(item.b for item in labels)-b+1)
    extension <<= max(item.a for item in labels)-a+1
    x = pow(fmpz(5), small, modulus)
    low = (x-1).gcd(modulus)
    high = (pow(x, extension, modulus)-1).gcd(modulus)
    return low, high


def reference(labels, a, b):
    two = [item for item in labels if item.a >= a]
    three = [item for item in labels if item.b >= b]
    assert len(two)+len(three) == len(labels)
    value = fmpz(1)
    for side, base in ((two, 2), (three, 3)):
        if side:
            small, large = checkpoints(side, base)
            value *= large//small
    return value


def reduced():
    total = positives = multiple = common = cancellation = groups = skipped = 0
    examples = []
    for height in range(7, 84, 2):
        parts = halves(height)
        row = parts[2]+parts[3]
        a, b = thresholds(row)
        labels = [i for i in row if i.a >= a or i.b >= b]
        skipped += len(row)-len(labels)
        primes = [i for i in labels if i.n.is_prime()]
        expected = prod((i.n for i in primes), start=fmpz(1))
        assert expected == signed_product(labels) == reference(labels, a, b)
        for compress in (False, True):
            low, high = combined(labels, a, b, compress)
            assert high == low*expected
            targets = (primes[0].r, primes[-1].v) if primes else None
            assert locations(labels, low, high) == targets
        if len(primes) > 1:
            examples.append((height,[item.r for item in primes]))
        total += len(labels)
        groups += 1
        positives += len(primes)
        multiple += len(primes) > 1
        common += shares_factors(labels)
        cancellation += low > 1
    print("Rows, covered labels, gap labels, primes, multiple, shared, cancellation",
          groups, total, skipped, positives, multiple, common, cancellation)
    print("Multiple-prime grids", examples)


def order_controls():
    """Measure only the two valuations at small prime factors of the product."""
    rows = labels = factors = marked = 0
    for height in range(7, 32, 2):
        sides = halves(height)
        row = sides[2]+sides[3]
        s, t = thresholds(row)
        covered = [i for i in row if i.a >= s or i.b >= t]
        primes = [i for i in covered if i.n.is_prime()]
        support = set()
        for item in covered:
            decomposition = item.n.factor()
            assert prod(p**e for p, e in decomposition) == item.n
            for p, _ in decomposition:
                assert p.is_prime()
                support.add(int(p))
        for ell, cutoff in ((2, s), (3, t)):
            largest = 0
            for p in support:
                order = p-1
                while order % ell == 0 and pow(5, order//ell, p) == 1:
                    order //= ell
                valuation = 0
                while order % ell == 0:
                    valuation += 1
                    order //= ell
                largest = max(largest, valuation)
            expected = max((i.a if ell == 2 else i.b for i in primes), default=0)
            assert max(largest, cutoff-1) == max(expected, cutoff-1)
            marked += largest >= cutoff
        rows += 1
        labels += len(covered)
        factors += len(support)
    print("Order controls, rows, labels, factor supports, positive sides",
          rows, labels, factors, marked)


def timings():
    for height in (33, 51, 83):
        parts = halves(height)
        row = parts[2]+parts[3]
        a, b = thresholds(row)
        labels = [i for i in row if i.a >= a or i.b >= b]
        costs = [[], [], []]
        for trial in range(6):
            for offset in range(3):
                method = (trial+offset) % 3
                start = process_time()
                if method == 0:
                    low, high = combined(labels, a, b)
                    value = high//low
                elif method == 1:
                    value = reference(labels, a, b)
                else:
                    value = signed_product(labels)
                costs[method].append(1000*(process_time()-start))
                if offset == 0:
                    expected = value
                assert value == expected
        print("Height, covered, CPU ms for one chain, two chains, individual tests",
              height, len(labels), [round(median(c), 4) for c in costs])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = ArgumentParser()
    parser.add_argument("--full", action="store_true", help="repeat both full digit scans")
    parser.add_argument("--words", action="store_true", help="recheck the four full-sized extrema")
    args = parser.parse_args()
    ctx.threads = 1
    ctx.prec = 144
    parameters()
    reduced()
    order_controls()
    timings()
    native(args.full)
    if args.words or args.full:
        direct_words()
