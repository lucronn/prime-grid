"""Mixed-bit extension of the even-spacing direct endpoint checks."""

from collections import Counter
from itertools import product
from math import gcd
from time import process_time

from gmpy2 import mpz, powmod

from gfn_bases import HIGH, L, SHIFT, archived_rates, mixed_stream
from mersenne_direct_checks import checks, plan
from mersenne_geometric_checks import counts


BLOCK = 2048
SPAN = 1 << 20


def corrected(samples, chunks, first, block, modulus):
    """Use separate corrections, so each check row can be verified in isolation."""
    initial = checks(samples, modulus, first, block)
    for k, (left, right) in enumerate(initial):
        exponent = 0
        for bits in chunks:
            exponent = (exponent << k) + bits
        yield left, right * pow(3, exponent, modulus) % modulus


def tiny():
    stats = Counter()
    for modulus in (5, 7, 8, 10, 11, 14, 25):
        for first, block in ((1, 2), (2, 4)):
            for chunks in ((1, 0, 0), (0, 1, 0), (1, 2, 3), (0, 0, 0)):
                expected = 3
                for width, word in zip((first, block, block), chunks, strict=True):
                    expected = pow(expected, 1 << width, modulus) * pow(3, word, modulus) % modulus
                for tail in product(range(modulus), repeat=3):
                    samples = (3, *tail)
                    errors = 0
                    for i, word in enumerate(chunks):
                        width = first if i == 0 else block
                        good = pow(samples[i], 1 << width, modulus) * pow(3, word, modulus)
                        errors += good % modulus != samples[i+1]
                    if errors > 2:
                        continue
                    rows = list(corrected(samples, chunks, first, block, modulus))
                    misses = sum(x != y for x, y in rows)
                    stats["tested"] += 1
                    if not errors:
                        assert not misses
                        stats["clean"] += 1
                    if any(gcd(x, modulus) != 1 for x in samples):
                        stats["nonunit"] += 1
                    if misses <= 1 and gcd(samples[-1], modulus) == 1:
                        assert expected == samples[-1] and all(gcd(x, modulus) == 1 for x in samples)
                        stats["accepted unit"] += 1
                    if expected != samples[-1] and gcd(samples[-1], modulus) == 1:
                        assert misses >= 2
                        stats["bad unit rejected"] += 1
    print("small spans", dict(stats))


def lengths(total, block=BLOCK):
    full, last = divmod(total, SPAN)
    if last and last <= block and full:
        full -= 1
        last += SPAN
    yield from [SPAN]*full
    if last > SPAN:
        yield last//2
        yield last-last//2
    elif last:
        yield last


def span_cost(size, has_mixed_bits, block=BLOCK, rows=3, direct_rows=2):
    """Count each base-three correction bit as a fused square with optional tripling."""
    if not 2 <= direct_rows <= rows or not 3 <= rows <= block:
        raise ValueError("invalid check rows")
    interiors, rem = divmod(size-1, block)
    first = rem+1
    assert 1 <= interiors
    # The original ordinary count includes an extra unit-test product.
    squares, products = counts(size, block)
    for k in range(3, rows):
        squares += k*interiors+max(block, first+k*interiors)
        products += interiors+1
    for k in range(direct_rows):
        shift = first + k*interiors
        _, direct_squares, direct_products = plan(block, k, shift)
        squares += direct_squares-max(block, shift)-k
        products += direct_products-2
    correction_bits = 0
    if has_mixed_bits:
        for k in range(rows):
            # E_k is less than T times 2^(block+k*(T-1)).
            correction_bits += block + k*interiors + interiors.bit_length()
            products += 1
    return squares + correction_bits, products, correction_bits


def physical():
    """Check every mixed bit of the widest stream at small independent prime moduli."""
    start = process_time()
    bits, data = mixed_stream(HIGH, L)
    odd = mpz.from_bytes(data, "big")
    main = bits-1 + SHIFT*L-1
    first_bit = bits-1
    stats = Counter()
    moduli = (65537, 1000000007)
    # Both reductions give a separate direct check on the entire trajectory.
    states = {p:3 for p in moduli}
    for length in lengths(main):
        interior, rem = divmod(length-1, BLOCK)
        first = rem+1
        squares, products, correction_bits = span_cost(length, first_bit > 0)
        stats["spans"] += 1
        stats["squares"] += squares
        stats["products"] += products
        stats["correction bits"] += correction_bits
        chunks = []
        for width in [first]+[BLOCK]*interior:
            low = first_bit-width
            if first_bit <= 0:
                chunk = 0
            else:
                piece = int(odd[max(0, low):first_bit])
                chunk = piece << max(0, -low)
                stats["mixed bits"] += min(first_bit, width)
                if low < 0:
                    stats["crossings"] += 1
            chunks.append(chunk)
            first_bit = low
        for prime in moduli:
            samples = [states[prime]]
            period = prime-1
            for j, chunk in enumerate(chunks):
                width = first if j == 0 else BLOCK
                x = pow(samples[-1], pow(2, width, period), prime)
                samples.append(x * pow(3, chunk % period, prime) % prime)
            # At these prime moduli all states are units, so we can cancel on row 2 too.
            for k in range(3):
                acc = samples[1]
                correction = chunks[0] % period
                for j in range(1, len(chunks)):
                    if j < len(chunks)-1:
                        acc = pow(acc, 1 << k, prime) * samples[j+1] % prime
                    correction = ((correction << k) + chunks[j]) % period
                exponent = pow(2, BLOCK, period) - (1 << k)
                shift = pow(2, first+k*interior, period)
                rhs = pow(acc, exponent % period, prime)*pow(samples[0], shift, prime)
                rhs = rhs*pow(3, correction, prime) % prime
                assert rhs == samples[-1]
                stats["row checks"] += 1
            states[prime] = samples[-1]
    assert first_bit == 1-SHIFT*L and stats["mixed bits"] == bits-1
    assert stats["crossings"] == 1 and sum(lengths(main)) == main
    for p in moduli:
        exponent = powmod(HIGH, L, p-1)*powmod(2, SHIFT*L-1, p-1)
        assert states[p] == pow(3, int(exponent % (p-1)), p)
    mixed, plain = map(float, archived_rates()["paired"])
    reference = (bits-1)*mixed + (SHIFT*L-1)*plain
    square_cost = 2*max(mixed, plain)
    seconds = (stats["squares"] + 4*stats["products"])*square_cost + 10*stats["spans"]
    unfused = seconds + 4*stats["correction bits"]*square_cost
    print("physical schedule", dict(stats), "CPU", round(process_time()-start, 4))
    print("checking seconds, % of primary, remaining seconds in allowance",
          seconds, 100*seconds/reference, reference*.1-seconds)
    print("unfused seconds and %", unfused, 100*unfused/reference)
    assert unfused < reference*.1


if __name__ == "__main__":
    tiny()
    physical()
