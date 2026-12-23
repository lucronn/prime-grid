"""Extract packed ordinary character sums and check six prize-depth local witnesses."""

from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import isqrt, prod
from random import Random
from time import process_time

from flint import ctx, fmpz

from proth_eta import COUNT, EXPONENT, special_multipliers
from proth_eta_artin import artin_mask, clear, selected
from proth_eta_inverse import NEXT, small_primes
from proth_eta_lambert import direct, symbol
from proth_eta_shifted import factors, lambert, ordinary
from proth_eta_short import draw
from twist_all import bias_bound


STOP = NEXT + (1 << 19)
HITS = [(965_696, 17_180_267_969), (10_524_728, 17_180_324_243),
        (44_366_264, 17_180_396_921), (39_998_770, 17_180_493_691),
        (11_346_310, 17_180_611_913), (41_525_033, 17_180_757_029)]
MASK_SHA = "47ebeffb4822061efe1d6e7c6a34a7597ce3c393ffd49bd6e93b606fd73c826f"
LIVE = 4_798_662
ROWS = 41
TARGET = (1 << ROWS) - 1
MODULUS = 1 << 64


def shift_mask():
    """Replay the six exclusions independently of the interval enumeration."""
    mask = artin_mask()
    for t, q in HITS:
        assert selected(mask, t) and NEXT < q <= STOP and q % 2
        assert all(q % i for i in range(3, isqrt(q) + 1, 2))
        residue = (1 + (2 + 3 * t) * pow(2, EXPONENT, q * q)) % (q * q)
        assert residue and residue % q == 0
    result = clear(mask, HITS)
    assert sha256(result).hexdigest() == MASK_SHA
    assert int.from_bytes(result, "little").bit_count() == LIVE
    return result


def enumerate_window():
    start = process_time()
    length = STOP - NEXT
    available = bytearray([1]) * length
    for p in small_primes(isqrt(STOP)):
        first = (-NEXT - 1) % p
        available[first::p] = bytes((length - 1 - first) // p + 1)
    found = []
    for offset, present in enumerate(available):
        if present:
            q = NEXT + 1 + offset
            t = (-pow(2, -EXPONENT, q) - 2) * pow(3, -1, q) % q
            if t < COUNT:
                found.append((t, q))
    first_time = process_time() - start
    check = []
    count = 0
    for q in range(NEXT + 1, STOP + 1, 2):
        if fmpz(q).is_prime():
            count += 1
            h = -pow(pow(2, EXPONENT, q), -1, q) % q
            if h < 3 * COUNT and h % 3 == 2:
                check.append((h // 3, q))
    assert count == sum(available) == 22_108
    assert check == found and len(found) == 97
    special = special_multipliers()
    assert not any(t in special for t, _ in found)
    mask = shift_mask()
    # Restore only the six individually checked bits to test the old membership.
    for t, _ in HITS:
        mask[t // 8] |= 1 << (t % 8)
    assert [(t, q) for t, q in found if selected(mask, t)] == HITS
    print("Window primes, raw hits, eligible hits, special hits", count, len(found),
          len(HITS), 0, "first scan CPU seconds", round(first_time, 3))
    print("Remaining eligible", LIVE, "mask SHA-256", MASK_SHA)


def label_mask(t, m, primes):
    """Bit i selects the -3P_i branch through reciprocity at the short prime."""
    word = 0
    for i, p in enumerate(primes):
        r = (1 + (2 + 3 * t) * pow(2, m, p)) % p
        if r == 0:
            raise ValueError("nonunit twist")
        word |= int(symbol(r, p) < 0) << i
    return word


def prize_coefficients(primes):
    counts = []
    for t, q in HITS:
        mask = label_mask(t, EXPONENT, primes)
        assert min(primes) > q
        zeros = 0
        for i, p in enumerate(primes):
            d = -3 * p if mask >> i & 1 else -p
            # The selected full divisor sum has the local factor 1+(d/q).
            if symbol(d, q) == -1:
                assert pow(d, (q - 1) // 2, q) == q - 1
                zeros += 1
        assert zeros
        counts.append(zeros)
    assert counts == [19, 26, 17, 13, 16, 20]
    print("Exact zero rows at prize depth", counts, "total", sum(counts))


def packed_section(m, size, primes):
    """Use only small divisors and one packed mask per visited divisor and label."""
    maximum = 1 + ((2 + 3 * (size - 1)) << m)
    masks = [label_mask(t, m, primes) for t in range(size)]
    sums = [TARGET] * size  # The small divisor 1.
    masks_used = additions = 0
    for d in range(5, isqrt(maximum) + 1, 2):
        if d % 3 == 0:
            continue
        first = (-pow(2, -m, d) - 2) * pow(3, -1, d) % d
        word = None
        for t in range(first, size, d):
            if d * d >= 1 + ((2 + 3 * t) << m):
                continue
            if word is None:
                word = sum((symbol(-p, d) < 0) << i for i, p in enumerate(primes))
                masks_used += 1
            negatives = word if symbol(3, d) == 1 else word ^ masks[t]
            sums[t] = (sums[t] + TARGET - 2 * negatives) % MODULUS
            additions += 1
    return sums, masks_used, additions


def section_controls(primes):
    m, size = 13, 512
    values, masks, additions = packed_section(m, size, primes)
    hits = repeated = 0
    for t, value in enumerate(values):
        n = 1 + ((2 + 3 * t) << m)
        fs = factors(n)
        exact = sum(direct(fs, p, False) << i for i, p in enumerate(primes))
        assert value == exact % MODULUS
        assert (value == TARGET) == bool(fmpz(n).is_prime())
        hits += value == TARGET
        repeated += any(e > 1 for _, e in fs)
    print("Packed indices, primes, repeated factors", size, hits, repeated,
          "divisor masks, signed additions", masks, additions)


def parity_controls(primes):
    size = 24 * 512
    weights = [1 << i for i in range(ROWS)]
    values = lambert(size, primes, MODULUS, weights, masked=False)
    bits = bytearray(v & 1 for v in values)
    # Convolve in the Dirichlet variable by exponents 2, 4, ..., 2^23.
    for j in range(1, 24):
        if 1 << j >= size.bit_length():
            break
        updated = bits.copy()
        for b in range(2, size):
            power = b**(1 << j)
            if power >= size:
                break
            for n in range(power, size, power):
                updated[n] ^= bits[n // power]
        bits = updated
    raw_extra = corrected_extra = 0
    for n in range(17, size, 24):
        fs = factors(n)
        assert bits[n] == (len(fs) == 1)
        assert bits[n] == direct(fs, primes[0], True) % 2
        if not fmpz(n).is_prime():
            raw_extra += values[n] % 2
            corrected_extra += bits[n]
    print("Dense parity indices", size // 24, "extra before, after",
          raw_extra, corrected_extra)


def valuation(a):
    return (a & -a).bit_length() - 1


def sign_controls():
    cases = 0
    for h in range(1, 24):
        for even in ((1 << h,), (1 << h, 3 << h, 1 << (h + 1))):
            for odd in (1, 3, 1 + (1 << (h + 1))):
                es = (odd,) + even
                for tail in product((-1, 1), repeat=len(even)):
                    z = (-1,) + tail
                    for w in product((-1, 1), repeat=len(es)):
                        val = ordinary(es, z, w)
                        parity = 0
                        for e, zi, wi in zip(even, tail, w[1:]):
                            if valuation(e) == h:
                                v = wi if zi == 1 else wi * w[0]
                                parity ^= int(v == 1)
                        assert val % (1 << (h + 1)) == (
                            (odd + 1) // 2 * (1 + (parity << h))) % (1 << (h + 1))
                        cases += 1
    # With modulus 2^23 the last possible low bit disappears.
    e = (1, 1 << 23)
    assert {ordinary(e, (-1, 1), w) for w in product((-1, 1), repeat=2)} == {1, 1 + 2**23}
    print("Low-bit sign checks", cases)


def carry_controls():
    # With each set of high parts fixed, exactly one low-bit vector passes.
    checked = 0
    for h in (1, 5, 23):
        for carries in product(range(4), repeat=4):
            hits = 0
            for signs in product(range(2), repeat=4):
                packed = sum((bit + 2 * carry) << (i + h)
                             for i, (bit, carry) in enumerate(zip(signs, carries)))
                hits += packed % (1 << (4 + h)) == 0
            assert hits == 1
            checked += 1
    print("Four-row carry configurations", checked)


def bounds():
    assert EXPONENT + 28 < 34 * (1 << 24)
    assert ROWS + 23 == 64
    short = LIVE * ((1 + bias_bound(96)) / 2)**ROWS
    long = LIVE * ((1 + Fraction(1, 2**80)) / 2)**ROWS
    assert short < Fraction(2184, 10**9) and long < Fraction(2183, 10**9)
    print("Whole-list risks, 96-bit under quadratic GRH, long unconditional",
          float(short), float(long))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    rng = Random(4124096)
    primes = [draw(rng) for _ in range(ROWS)]
    assert len(set(primes)) == ROWS and (12 * prod(primes)).bit_length() == 3899
    bounds()
    sign_controls()
    carry_controls()
    section_controls(primes)
    parity_controls(primes)
    enumerate_window()
    prize_coefficients(primes)
    print("CPU seconds", round(process_time() - start, 3))
