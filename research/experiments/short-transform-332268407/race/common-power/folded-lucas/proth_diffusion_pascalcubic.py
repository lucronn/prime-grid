"""Check one cubic coefficient, its prize-grid partial sum and its input weights."""

from math import isqrt
from time import process_time

from flint import ctx, fmpz, nmod_poly

from proth_diffusion_pascal import index
from proth_diffusion_pascalcode import CAPS, alphabet, archive_buckets, tags
from proth_diffusion_pascalrank import full_rank_at, packed, square_row
from proth_diffusion_pascalrays import directions, offsets
from proth_diffusion_pascalstrips import high_labels, sweep
from proth_diffusion_scalar import monomials, multiply, power
from proth_diffusion_slope import direct
from proth_eta import COUNT, DEPTH, EXPONENT, pentagonal, triangular


def normalize(field, k, depth, width, answer):
    """Remove the scale and undo the reversed order of the geometric weights."""
    raw = answer.frobenius((-2 * depth) % (2 * k))
    return (raw / field.gen() ** (width - 1)).frobenius(k)


def cubic_composition(size):
    """Direct formal substitution with the degree in alpha stored as a bit position."""
    # C(s)=1+s*C(s)^3. Separate the single factor from the square.
    coefficients = [1]
    for n in range(1, size):
        coefficients.append(
            sum(
                coefficients[j] * coefficients[n - 1 - 2 * j]
                for j in range((n + 1) // 2)
            )
            % 2
        )
    cube = power(packed(coefficients), 3, size)
    assert ((cube << 1) ^ 1) % (1 << size) == packed(coefficients)
    euler = nmod_poly(pentagonal(1, size), 2)
    eta = triangular(6, size).mul_low(euler.inverse_series_trunc(size), size)
    series = [0] * size
    multiplier = cube
    for j in range(size):
        if eta[j]:
            for h in monomials(multiplier):
                series[j + h] ^= 1 << h
        multiplier = multiply(multiplier, cube, size - j - 1)
    return series


def literal_controls():
    size = 2048
    start = process_time()
    series = cubic_composition(size)
    elapsed = process_time() - start
    row = square_row(size)
    for n, answer in enumerate(series):
        # Lucas's formula gives a polynomial in alpha without reducing in any field.
        weight = 3 * n + 2
        j = weight
        expected = 0
        while j:
            if j <= n and row[n - j]:
                expected |= 1 << j
            j = (j - 1) & weight
        assert answer == expected | row[n]
    print(
        "Exact coefficient polynomials, direct composition CPU", size, round(elapsed, 5)
    )
    count = 0
    for depth in range(1, 6):
        for width in (2, 4, 8, 16, 32, 64, 128, 256, 512):
            n = index(depth, width - 1)
            if n >= size:
                continue
            hits = []
            for t in range(width):
                number = 1 + ((2 + 3 * t) << (2 * depth + 3))
                if len(direct(number)) % 2:
                    hits.append(t)
                count += 1
            assert series[n] == sum(1 << ((width - 1 - t) << (2 * depth)) for t in hits)
            if (depth, width) in ((1, 4), (3, 8), (4, 8)):
                field = alphabet(20)
                answer = sum(
                    (field.gen() ** j for j in monomials(series[n])), field.zero()
                )
                word = normalize(field, 20, depth, width, answer)
                decoded = archive_buckets(field, 20, [word])[0]
                assert tuple(hits) == decoded
                proofs = []
                for t in decoded:
                    h = 2 + 3 * t
                    assert h < 1 << (2 * depth + 3)
                    number = 1 + (h << (2 * depth + 3))
                    proof = pow(3, (number - 1) // 2, number) == number - 1
                    assert proof == bool(fmpz(number).is_prime())
                    proofs.append((number, proof))
                print(
                    "Depth, width, decoded, proof checks", depth, width, decoded, proofs
                )
    print("Literal grid positions", count)


def weight_checks():
    """Form the single-query convolution vector, then eliminate by low index bits."""
    depth, width = 4, 256
    n = index(depth, width - 1)
    size = n + 1
    step = 4**depth
    row = square_row(size)
    seed = triangular(6, size)
    inverse = nmod_poly(pentagonal(1, size), 2).inverse_series_trunc(size)
    assert seed.mul_low(inverse, size) == nmod_poly(list(row), 2)
    bits = bytearray(int(inverse[j]) for j in range(size))
    for block in (8, 16, 32, 64, 128):
        print(
            "Partition width, first full and shifted full",
            block,
            full_rank_at(bits, block, 0),
            full_rank_at(bits, block, 1),
        )
    field = alphabet(20)
    codes = [packed((field.gen() ** j).to_list()) for j in range(width)]
    observed = 0
    maxima = {block: 0 for block in (16, 32, 64, 128)}
    true_row = row[index(depth, 0) :: step]
    for t, flag in enumerate(true_row):
        if flag:
            observed ^= codes[t]
    for bit in range(40):
        active = [t for t, code in enumerate(codes) if (code >> bit) & 1]
        last = max(active)
        assert last >= width - 40
        # Weight at input j is the reversed coefficient at N-j.
        polynomial = [0] * (step * last + 1)
        for t in active:
            polynomial[step * (last - t)] = 1
        end = index(depth, last)
        kernel = inverse.mul_low(nmod_poly(polynomial, 2), end + 1)
        weights = bytearray(int(kernel[j]) for j in range(end, -1, -1))
        answer = (
            sum(
                weights[3 * j * (j + 1)]
                for j in range(isqrt(end // 3) + 1)
                if 3 * j * (j + 1) <= end
            )
            % 2
        )
        assert answer == (observed >> bit) & 1
        for block, previous in maxima.items():
            zeros = (-len(weights)) % block
            reverse = bytearray(zeros) + weights[::-1]
            # Reversing within each column just permutes the low-index rows.
            maxima[block] = max(previous, full_rank_at(reverse, block, 0))
    print("40 projected kernel checks, maximum column counts", maxima)
    # Prove 2L+32L^4 <= N+1 by division by 4^DEPTH, without huge integers.
    d = 83_048_206
    assert 4 * d + 5 - 2 * DEPTH == 25 and d + 1 < 2 * DEPTH
    assert (1 << 25) + 1 <= COUNT - 52
    assert 4 * (d - 7) + 5 < 2 * DEPTH - 1


def benchmarks():
    field = alphabet(20)
    for m in (19, 25, 31, 37):
        width = 256
        start = process_time()
        raw, primitive, work = sweep(m, width)
        word = field.zero()
        for b in reversed(raw):
            word = field.gen() * word + int(b)
        elapsed = process_time() - start
        start = process_time()
        proofs = []
        for t in range(width):
            n = 1 + ((3 * t + 2) << m)
            proofs.append(pow(3, (n - 1) // 2, n) == n - 1)
        direct_time = process_time() - start
        assert list(primitive) == proofs
        assert all(not prime or bit for prime, bit in zip(proofs, raw, strict=True))
        hits = [t for t, bit in enumerate(raw) if bit]
        assert word == sum((field.gen() ** t for t in hits), field.zero())
        print(
            "m, pairs, raw hits, primes, sweep+code and direct CPU",
            m,
            work.pairs,
            len(hits),
            sum(proofs),
            round(elapsed, 6),
            round(direct_time, 6),
        )


def certified_sets():
    """Reconstruct only the certified high levels and disjoint rational rows."""
    limit = 3 * COUNT - 1
    high = {2 * (u * u - 1) // 3 for u in range(1, isqrt(limit // 2) + 1) if u % 3}
    for s in range(2, isqrt(isqrt(2 * limit)) + 1, 2):
        if s % 3:
            high.remove((s**4 // 2 - 2) // 3)
    assert len(high) == 6642 and high < high_labels()
    rays = set()
    for p, q in directions(1 << 17):
        for u in offsets(EXPONENT, COUNT, p, q):
            rays.symmetric_difference_update((2 * (u * u - 1) // 3,))
    assert len(rays) == 4198 and len(high ^ rays) == 2504
    return high, rays


def known_parts():
    high, rays = certified_sets()
    for k in CAPS:
        field = alphabet(k)
        alpha = field.gen()
        order = (1 << k) + 1

        # Compute the reversed coefficient independently in the original variable.
        scale = pow(4, DEPTH, order)
        coefficient = sum(
            (alpha ** ((COUNT - 1 - t) * scale % order) for t in high ^ rays),
            field.zero(),
        )
        word = normalize(field, k, DEPTH, COUNT, coefficient)
        direct_high = sum((alpha ** (t % order) for t in high), field.zero())
        direct_rays = sum((alpha ** (t % order) for t in rays), field.zero())
        assert word == direct_high + direct_rays
        if k == 24:
            aliases = archive_buckets(field, k, [word])[0]
            actual = {t % order for t in high ^ rays}
            assert len(aliases) == 2 and not set(aliases) & actual
            print("False pair in 48-bit partial sum", aliases)
        print(
            "Bits, partial coefficient, partial sum, returned tags",
            2 * k,
            hex(packed(coefficient.to_list())),
            hex(packed(word.to_list())),
            len(tags(field, k, word)),
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    ctx.threads = 1
    start = process_time()
    literal_controls()
    weight_checks()
    benchmarks()
    known_parts()
    print("Coefficient CPU seconds", round(process_time() - start, 5))
