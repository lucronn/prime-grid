"""Cross-check a common eta section, two-hit decoder and conditional odds."""

import argparse
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from math import comb, factorial, isqrt, prod
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter

from flint import arb, ctx, fmpz, fmpz_series, fq_default_ctx, fq_default_poly_ctx, nmod_poly

from sieve import prime_stats


HERE = Path(__file__).resolve().parent
MASK = HERE / "proth_eta.bits"
EXPONENT = 332_192_807
DEPTH = (EXPONENT-3)//2
COUNT = 1 << 26
LIMIT = 1 << 28
SURVIVORS = 5_827_164
CLEAN = 5_826_647
POSSIBLE = 6_389_977
LOSS = 48_670
DIGEST = "f496a68af59a71439f9b83f3891919cd1af110d5b57741ae1634efd405d2b1ee"
POWER_DIGEST = "f9f368b16ab2ef40b8a47b88a6907a0c12ea288b69b315f3140f781262c1ccd4"
ORDER = COUNT-1
FACTORS = (3, 2731, 8191)
FIELD = fq_default_ctx(2, 26, "a")
GEN = FIELD.gen()
RING = fq_default_poly_ctx(FIELD)
WIDTH = 52
X = nmod_poly([0, 1], 2)


def mask_check():
    raw = MASK.read_bytes()
    assert len(raw) == COUNT//8 and sha256(raw).hexdigest() == DIGEST
    bits = int.from_bytes(raw, "little")
    assert bits.bit_count() == SURVIVORS and (bits & -bits) == 1 << 9
    assert not bits & 1
    assert (1+pow(2, EXPONENT+1, 257**2)) % 257**2 == 97*257
    assert ((1+pow(2, EXPONENT+1, 7))*pow(257, -1, 7)) % 7 == 6
    assert pow(2, EXPONENT, 24) == 8 and 2+3*ORDER < LIMIT
    log10_2 = arb(2).log()/arb(10).log()
    assert 99_999_999 < (EXPONENT+1)*log10_2 < 100_000_000
    assert 100_000_007 < EXPONENT*log10_2 + arb(2+3*ORDER).log()/arb(10).log()
    assert (EXPONENT+28)*log10_2 < 100_000_008
    print("Certified composites", COUNT-SURVIVORS, "survivors", SURVIVORS)
    return bits


def special_multipliers():
    """Identify all survivors for which n_t-1 is a proper power."""
    mask = MASK.read_bytes()
    excluded = set()
    forced = set()
    for a in range(28):
        for p, _ in fmpz(EXPONENT+a).factor():
            p = int(p)
            if p > 27:
                # Only v=1 could qualify, and then a is odd, covered by p=2.
                continue
            v = 1
            while (h := (v**p << a)) <= 2+3*ORDER:
                t, rem = divmod(h, 3)
                if rem == 2 and mask[t//8] & (1 << (t%8)):
                    excluded.add(t)
                    if p > 2:
                        forced.add(t)
                v += 2
    assert len(excluded) == SURVIVORS-CLEAN and forced == {502_380, 1_568_424}
    print("Set aside", len(excluded), "including odd-power composites", sorted(forced))
    return excluded


def replay_sieve(bits):
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "eta"
        subprocess.run(["c++", "-std=c++17", "-O3", "-Wall", "-Wextra",
                        str(HERE / "proth_eta.cpp"), "-o", exe], check=True)
        start = perf_counter()
        run = subprocess.run([exe, "--powers"], capture_output=True, check=True)
        print("Native replay seconds", round(perf_counter()-start, 3))
    count, total, incidences, loss = map(int, run.stderr.split())
    assert (count, total) == prime_stats(LIMIT) == (14_630_843, 1_906_816_620_981_654)
    assert (incidences, loss) == (160_646_580, LOSS)
    assert len(run.stdout) == COUNT//4 and run.stdout[:COUNT//8] == MASK.read_bytes()
    possible = run.stdout[COUNT//8:]
    assert sha256(possible).hexdigest() == POWER_DIGEST
    results = int.from_bytes(possible, "little")
    assert results.bit_count() == POSSIBLE and results & bits == bits
    print("Square small-prime part", POSSIBLE, "cofactor bit loss at most", loss)
    return results


def two_hit_comparison(clean, other, low, high):
    """One or two successes including a clean one, with joint bounds beyond LIMIT."""
    total = clean+other
    assert total*high/(1-high) < 1
    u, v = low/(1-low), high/(1-high)
    independent = ((1-low)**clean * (1-high)**other *
                   (clean*u + comb(clean, 2)*u*u + clean*other*u*v))
    # Truncate inclusion-exclusion over remaining hits at k=11.
    error = arb(0)
    for j in (1, 2):
        error += (total*high)**(j+12)/(factorial(j)*factorial(12))
        for k in range(0, 12, 2):
            m = j+k
            error += ((total*high)**m * comb(m, 2) /
                      (factorial(j)*factorial(k)*(LIMIT-m-1)))
    return independent, error


def probability():
    # Full cofactor range under the stated shared-residue heuristic.
    low, high = arb(149)/10**9, arb(151)/10**9
    assert low < arb.const_euler().exp()*28/(EXPONENT+28)
    assert high > arb.const_euler().exp()*28/(EXPONENT-LOSS)
    independent, error = two_hit_comparison(CLEAN, POSSIBLE-CLEAN, low, high)
    square_risk = arb(POSSIBLE)/(7*LIMIT)
    bound = independent-error-square_risk
    assert bound > arb("0.5050176")
    print("Independent comparison", float(independent), "moment allowance", float(error))
    print("Unsieved square allowance", float(square_risk), "modeled floor", float(bound))


def pentagonal(d, size):
    values = [1]+[0]*(size-1)
    for k in range(1, isqrt(size//d)+2):
        for sign in (-1, 1):
            index = d*k*(3*k+sign)//2
            if index < size:
                values[index] = (-1)**k
    return values


def triangular(d, size):
    values = [0]*size
    for k in range(isqrt(2*(size-1)//d)+1):
        index = d*k*(k+1)//2
        if index < size:
            values[index] = 1
    return nmod_poly(values, 2)


def check_identities(size=10_000):
    previous = ctx.cap
    ctx.cap = size
    try:
        e = {d: fmpz_series(pentagonal(d, size)) for d in (1, 2, 3, 4, 6, 8, 12, 24)}
        count = e[3]**2*e[4]**2*e[24]/(e[1]*e[8]*e[12])
        odd = e[1]**5*e[4]**2*e[6]*e[24]/(e[2]**3*e[8]*e[12])
        even = e[2]**3*e[3]**2*e[8]**2/(e[1]*e[4]*e[6])
        parity = e[6]**3/e[1]
        signed_even = e[1]*e[2]**2*e[8]**2/e[4]
        shortcut = e[1]*e[8]**2
    finally:
        ctx.cap = previous
    sums = [[0, 0, 0, 0] for _ in range(size)]
    limit = 24*size+17
    for a in range(1, isqrt(limit)+1, 2):
        if a % 3 == 0:
            continue
        signed_a = a if a % 3 == 1 else -a
        j = (1-signed_a)//6
        for b in range(1, isqrt(limit-a*a)//4+1):
            if b % 3 == 0:
                continue
            signed_b = b if b % 3 == 1 else -b
            k, rem = divmod(a*a+16*b*b-17, 24)
            assert rem == 0
            if k < size:
                row = sums[k]
                row[0] += 1
                row[1] += signed_a
                row[2] += signed_b
                row[3] += (-1 if j % 2 else 1)*signed_b
    primes = 0
    false_hits = []
    for k, row in enumerate(sums):
        n = 24*k+17
        assert row == [count[k], odd[k], even[k], signed_even[k]]
        assert (row[0] % 2 == row[1] % 2 == parity[k] % 2 ==
                (prod(v+1 for p, v in fmpz(n).factor())//2) % 2)
        assert row[2] % 2 == shortcut[k] % 2
        if fmpz(n).is_prime():
            primes += 1
            assert row[0] == 1 and row[1]**2+16*row[2]**2 == n
        elif row[0] % 2:
            false_hits.append(n)
    assert (primes, len(false_hits), false_hits[0]) == (2657, 420, 425)
    print("Eta checks", size, "primes", primes, "raw composite hits", len(false_hits))


def generator():
    assert prod(FACTORS) == ORDER and GEN**ORDER == FIELD.one()
    assert all(fmpz(p).is_prime() and GEN**(ORDER//p) != FIELD.one() for p in FACTORS)
    polynomial = RING.one()
    for beta in (GEN, GEN**3):
        for _ in range(26):
            polynomial *= RING([beta, 1])
            beta = beta**2
    result = nmod_poly([int(x) for x in polynomial], 2)
    assert result.degree() == WIDTH and result[0] == 1
    assert (X.pow_mod(ORDER, result)-1).is_zero()
    return result


@lru_cache(maxsize=None)
def subgroup(p):
    multiplier = GEN**(ORDER//p)
    table = {}
    value = FIELD.one()
    for j in range(p):
        table[value] = j
        value *= multiplier
    assert len(table) == p
    return table


def position(value):
    exponent = 0
    for p in FACTORS:
        rest = ORDER//p
        digit = subgroup(p)[value**rest]
        exponent += digit*rest*pow(rest, -1, p)
    # t=0 contributes zero. Use the residue zero for t=ORDER instead.
    return exponent % ORDER or ORDER


def decode(window, length, modulus):
    if len(window) != WIDTH or not WIDTH <= length <= COUNT:
        raise ValueError("invalid section window")
    tail = (nmod_poly(window, 2)*modulus).right_shift(WIDTH)
    overflow = RING([int(c) for c in tail])
    first, third = [beta**length*overflow(beta) for beta in (GEN, GEN**3)]
    if first.is_zero():
        return [] if third.is_zero() else None
    product = (third+first**3)/first
    if product.is_zero():
        hits = [position(first)]
    else:
        roots = RING([product, first, 1]).roots()
        if len(roots) != 2:
            return None
        hits = sorted(position(x) for x, multiplicity in roots)
    return hits if hits[-1] < length else None


def section_window(depth, length, modulus):
    """Literal finite-prefix reference for small depths, including seed weights."""
    step = 4**depth
    size = step*length
    euler = nmod_poly(pentagonal(1, length), 2)
    weights = (euler*modulus).inverse_series_trunc(length)
    expanded = [0]*size
    expanded[::step] = [int(weights[i]) for i in range(length)]
    layer = triangular(6, size).mul_low(nmod_poly(expanded, 2), size)
    for _ in range(depth):
        layer = triangular(1, size).mul_low(layer, size)
        layer = nmod_poly([int(layer[i]) for i in range(2, size, 4)], 2)
        size //= 4
    result = layer.mul_low(modulus, length)
    return [int(layer[i]) for i in range(length-WIDTH, length)], result


def sparse_layers(depth, length, modulus):
    """No division, dense seed or field arithmetic in the transfer itself."""
    assert length >= WIDTH and 4**((length.bit_length()-1)//2) == length
    size = 4**depth*length
    layer = triangular(6, size)
    for _ in range(depth):
        product = triangular(1, size).mul_low(layer, size)
        layer = nmod_poly([int(product[i]) for i in range(2, size, 4)], 2)
        size //= 4
    channels = [layer.left_shift(j).truncate(size) for j in reversed(range(WIDTH))]
    while size > 1:
        kernel = triangular(1, size).mul_low(modulus**3, size)
        for j, channel in enumerate(channels):
            product = kernel.mul_low(channel, size)
            channels[j] = nmod_poly([int(product[i]) for i in range(3, size, 4)], 2)
        size //= 4
    return [int(channel[0]) for channel in channels]


def section_checks(modulus):
    cases = 0
    for depth, length in ((0, 64), (1, 128), (2, 256), (3, 256), (4, 256), (5, 128)):
        window, actual = section_window(depth, length, modulus)
        if length in (64, 256):
            assert window == sparse_layers(depth, length, modulus)
        hits = []
        for i in range(length):
            n = 1+(2+3*i)*2**(3+2*depth)
            parity = (prod(v+1 for p, v in fmpz(n).factor())//2) % 2
            assert actual[i] == parity
            if parity:
                hits.append(i)
        direct = RING([int(actual[i]) for i in range(length)])
        tail = RING([int(c) for c in (nmod_poly(window, 2)*modulus).right_shift(WIDTH)])
        for beta in (GEN, GEN**3):
            assert direct(beta) == beta**length*tail(beta)
        cases += length
    print("Direct repeated-section coefficient checks", cases)


def merged_support():
    # Theorem 1.2 of Bennett, Martin, O'Bryant and Rechnitzer at x=12*4^d.
    # Work in log scale, avoiding integers of prize size.
    assert COUNT == 4**13 and DEPTH == 166_096_402
    for d, slack in ((DEPTH, 27), (DEPTH//2, 26)):
        log_x = arb(12).log()+2*d*arb(2).log()
        assert log_x > arb(8*10**9).log()
        assert arb(1)/8-1/(160*log_x) > arb(1)/9
        assert 3*log_x < 8*(1 << slack)
        print("Merged steps", d, "arbitrary-input row support exceeds 2^", d-slack)


def planted_checks(modulus):
    # Independent construction of the final 52 coefficients of G/J.
    # The reversed denominator is the characteristic polynomial of forward shifts.
    starting = modulus.inverse_series_trunc(2*WIDTH)
    forward = modulus.reverse()
    seed = [int(starting[i]) for i in range(2*WIDTH)]
    rng = Random(332192807)
    edge = (1, 2, 9, 425, COUNT-WIDTH-1, COUNT-WIDTH, COUNT-2, COUNT-1)
    cases = [[], *([t] for t in edge), *map(list, combinations(edge, 2))]
    cases.extend(sorted(rng.sample(range(1, COUNT), 2)) for _ in range(256))
    for supports in cases:
        window = [0]*WIDTH
        for t in supports:
            start = COUNT-WIDTH-t
            if start < 0:
                for j in range(-start, WIDTH):
                    window[j] ^= seed[start+j]
            else:
                offsets = X.pow_mod(start, forward)
                for k, bit in enumerate(offsets):
                    if bit:
                        for j in range(WIDTH):
                            window[j] ^= seed[j+k]
        assert decode(window, COUNT, modulus) == supports
    print("Full-length supplied-support checks", len(cases))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sieve", action="store_true", help="rebuild both trial masks")
    args = parser.parse_args()
    ctx.prec = 128
    bits = mask_check()
    special_multipliers()
    if args.sieve:
        replay_sieve(bits)
    probability()
    check_identities()
    modulus = generator()
    section_checks(modulus)
    planted_checks(modulus)
    merged_support()
    print("Section depth", DEPTH, "seconds per step if uniform", 27_022_998/DEPTH)


if __name__ == "__main__":
    main()
