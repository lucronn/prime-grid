"""A sufficient one-word test on the screened Proth mask, conditional on the norm words."""

from fractions import Fraction
from hashlib import sha256
from math import comb, factorial, gcd, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_parallel_pellnormread import (
    UNIT,
    WIDTH,
    M,
    certified,
    lift,
    positions,
    read,
    relative_norm,
    remove_phase,
    triangle,
    words,
)
from grid_radial_crowd_transfer import COUNT, ELIGIBLE, EXPONENT, STOP, remaining_mask
from grid_strip_holdout import small_primes

BINS = 128
SELECTED = 4_235_304
MASK_HASH = "ebe189d095964514709f70e58411152b86df773340e28427fe609ff011d3ce34"
PRIMES = tuple(p for p in small_primes(97) if p >= 5)
LIMIT = 1024
SCALE = 1 << 24
WHEELS = {
    m: np.gcd(np.arange(m), m) == 1
    for m in (
        3 * 5 * 7 * 11 * 13,
        17 * 19 * 23,
        29 * 31 * 37,
        41 * 43 * 47,
        53 * 59,
        61 * 67,
        71 * 73,
        79 * 83,
        89 * 97,
    )
}
SLACK = 11  # thousandths on each side, including the infinite tails and rounding


def weight(x, i, coeff):
    """Round up the weight for x/(4*BINS) at offset i."""
    denominator = (4 * BINS * i + x) ** 2
    return (SCALE * coeff * x * x + denominator - 1) // denominator


def noise(block):
    """Upper estimates for positive and negative sidebands before the two local sieves."""
    x = 3 * (block + 1)
    constant = [0, 0]
    for i in range(-LIMIT, LIMIT + 1):
        if i in (-2, 0, 1) or i % 3 == 2:
            continue
        constant[i % 2] += weight(x, i, 4 if i % 3 == 1 else 1)
    return constant, weight(x, -2, 1), weight(x, 1, 1)


def aliases(k):
    """Reject an alias if its value is zero modulo a trial prime."""
    assert np.all(k % 3 == 0)
    first = np.ones(len(k), dtype=bool)
    second = (k // 3) % 3 != 2
    for p in PRIMES:
        inv = pow(2, -M, p)
        residues = k % p
        first &= residues != p - inv
        second &= residues != (3 * inv) % p
    return first + 3 * second


def verify_aliases(k):
    """Check the four divisibility decisions independently by a wheel and positive powers."""
    first = np.ones(len(k), dtype=bool)
    second = np.ones(len(k), dtype=bool)
    for wheel, eligible in WHEELS.items():
        q = pow(2, M, wheel)
        first &= eligible[(1 + k * q) % wheel]
        second &= eligible[(1 - (k // 3) * q) % wheel]
    return first + 3 * second


def margin():
    assert M == EXPONENT == 332_192_807 and COUNT == WIDTH // 4 and STOP >= 1 << 34
    assert WIDTH == 1 << 28 and UNIT == 1 << 62 and M % 2 == 1
    assert prod(WHEELS) == 3 * prod(PRIMES)
    tail = Fraction(9, 4) * (Fraction(4, 4 * LIMIT - 3) + Fraction(4, 4 * LIMIT + 3))
    rounding = Fraction(2, 3) * Fraction(9 * WIDTH**2, 16 * UNIT)
    assert tail + rounding + Fraction(1, 10**8) < Fraction(SLACK, 1000)
    print("Tail and word error", float(tail), float(rounding))


def projected(mask):
    """Select positions where one signed word would suffice, preserving the original indices."""
    stride = WIDTH // (4 * BINS)
    assert len(mask) * 8 == COUNT and stride % 8 == 0
    result = bytearray()
    survived = 0
    for b in range(BINS):
        flag = np.unpackbits(
            np.frombuffer(mask, dtype=np.uint8, count=stride // 8, offset=b * (stride // 8)),
            bitorder="little",
        )
        ids = np.flatnonzero(flag)
        survived += len(ids)
        r = 2 + 3 * (b * stride + ids)
        (even, odd), left, right = noise(b)
        low = r - 2 * WIDTH
        high = r + WIDTH
        low_weight, high_weight = aliases(low), aliases(high)
        pos, neg = even + left * low_weight, odd + right * high_weight
        keep = 1000 * (pos + neg) < (1000 - 2 * SLACK) * SCALE
        # Re-evaluate using the actual maximum permissible sum and independent factor tests.
        low_check, high_check = verify_aliases(low), verify_aliases(high)
        assert np.array_equal(low_weight, low_check)
        assert np.array_equal(high_weight, high_check)
        check = left * low_check + right * high_check
        cap = ((1000 - 2 * SLACK) * SCALE - 1) // 1000 - even - odd
        assert np.array_equal(keep, check <= cap)
        flag[ids] = keep
        result.extend(np.packbits(flag, bitorder="little").tobytes())
    assert survived == ELIGIBLE
    return result


def forecast(count, low_billionths=164):
    """Bonferroni through degree 12 under the shared-residue assumptions at 34 bits."""
    low = arb(low_billionths) / 10**9
    high = arb(201) / 10**9
    x = count * high
    loss = x**13 / factorial(13)
    for k in range(3, 12, 2):
        loss += x**k * comb(k, 2) / (factorial(k) * ((1 << 34) - k - 1))
    return 1 - (1 - low) ** count - loss


def decision(r, word, even, odd):
    """Compare the signed table entry to the midpoint of two disjoint intervals."""
    if 1000 * (even + odd) >= (1000 - 2 * SLACK) * SCALE:
        raise ValueError("Overlapping error intervals require the longer decoder")
    return 8 * int(r) ** 2 * int(word) * SCALE > 3 * UNIT * (SCALE + int(even) - int(odd))


def reduced_weight(k, q):
    """Evaluate both small-divisor filters on actual reduced integers."""
    assert k % 3 == 0
    wheel = 3 * prod(PRIMES)
    first = gcd(1 + k * q, wheel) == 1
    second = gcd(1 - (k // 3) * q, wheel) == 1
    return first + 3 * second


def reduced_table(m, a):
    q = 1 << m
    n = q * a // 4
    norm = relative_norm(triangle(n), n, q // 4)
    return words(m, a, remove_phase(norm, a))


def reduced_decision(q, r, t, table):
    """Return None for positions outside the sufficient one-word condition."""
    a = len(table)
    block = (4 * BINS * r - 1) // (3 * a)
    (even, odd), left, right = noise(block)
    even += left * reduced_weight(r - 2 * a, q)
    odd += right * reduced_weight(r + a, q)
    if 1000 * (even + odd) >= (1000 - 2 * SLACK) * SCALE:
        return None
    idx = -t * r % (2 * a)
    word = table[idx % a] * (1 if idx < a else -1)
    return decision(r, word, even, odd)


def controls():
    total = chosen = hits = 0
    distinct = {}
    for m, widths in ((7, (16, 64)), (9, (16, 64, 256)), (11, (16, 64, 256)), (13, (16, 64))):
        q = 1 << m
        for a in widths:
            t = lift(m, a)
            table = reduced_table(m, a)
            for r in range(2, 3 * a // 4, 3):
                total += 1
                predicted = reduced_decision(q, r, t, table)
                if predicted is None:
                    continue
                chosen += 1
                target = r * q + 1
                prime = bool(fmpz(target).is_prime())
                hits += int(prime)
                assert predicted == prime, (m, a, r)
                distinct[target] = prime
    assert (total, chosen, hits) == (208, 181, 51)
    assert (len(distinct), sum(distinct.values())) == (112, 32)
    print("Reduced cases, selected cases, prime occurrences", total, chosen, hits)
    print("Distinct selected integers and primes", len(distinct), sum(distinct.values()))
    return distinct


def holdout(previous):
    """Check both decoders strictly above the range of all earlier small grids."""
    m, a = 13, 256
    q = 1 << m
    t = lift(m, a)
    table = reduced_table(m, a)
    cutoff = 192 * (1 << 11) + 1
    assert max(previous) <= cutoff
    tested = {}
    selected = {}
    for r in positions(a):
        target = abs(r * q + 1)
        if target <= cutoff:
            continue
        prime = bool(fmpz(target).is_prime())
        assert certified(q, r) == prime == round(read(table, t, r))
        tested[target] = prime
        if r > 0 and r % 3 == 2:
            predicted = reduced_decision(q, r, t, table)
            if predicted is not None:
                assert predicted == prime
                selected[target] = prime
    assert (len(tested), sum(tested.values())) == (121, 25)
    assert (len(selected), sum(selected.values())) == (38, 9)
    print("Additional distinct integers and primes", len(tested), sum(tested.values()))
    print("Additional one-word integers and primes", len(selected), sum(selected.values()))


def main():
    ctx.prec = 180
    ctx.threads = 1
    margin()
    previous = controls()
    holdout(previous)
    mask = remaining_mask()
    start = process_time()
    result = projected(mask)
    count = int.from_bytes(result, "little").bit_count()
    digest = sha256(result).hexdigest()
    assert count == SELECTED and digest == MASK_HASH
    print("One-word positions and mask digest", count, digest)
    print("Screen CPU seconds", process_time() - start)
    bound = forecast(count)
    assert arb("0.50072084603") < bound < arb("0.50072084604")
    assert forecast(count, 163) < arb("0.5")
    assert forecast(4_226_506) < arb("0.5") < forecast(4_226_507)
    print("Conditional supply bound", bound)
    print("Lower rate of 163 per billion", forecast(count, 163))
    print("Bytes and seconds per word in a 365-day year", 8 * count, 365 * 86400 / count)
    print("Ordinary density reference", arb.const_euler().exp() * 34 / M)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
