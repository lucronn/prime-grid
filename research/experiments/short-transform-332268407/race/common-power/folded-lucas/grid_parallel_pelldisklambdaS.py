"""Check exact low-scale Lambert identities and collisions on reduced disk progressions."""

from math import isqrt
from time import process_time

from flint import ctx, fmpz

from grid_parallel_pelldiskfold import direct_count
from grid_parallel_pelldisklambdaR import generate
from grid_parallel_pelldisklambert import PRECISION, binary, lambert_family
from grid_parallel_pelldiskprune import measure, scale_bits, sieve


def projected_rows():
    """Extract Lambert rows on nonsquare indices 1 mod 8, ignoring Δ."""
    columns = generate(512)
    rows = [
        sum(((columns[k] >> n) & 1) << (k // 8 - 1) for k in range(9, 257, 8)) for n in range(274)
    ]
    for j, indices in enumerate(((18,), (34, 66), (68, 221, 258))):
        target = sum(1 << (4**i - 1) for i in range(j + 1))
        result = 0
        for n in indices:
            result ^= rows[n]
        assert result == target
        assert max(indices) == 2 * (1 + 8 * 4**j)
        print("Scales through", j, "X indices", indices)
    assert max(rows).bit_length() == 16
    return rows


def first_row(count, family=None):
    """Evaluate R₁₈ directly in z using the existing Lambert strips."""
    last = 17 + 240 * (count - 1)
    assert last < PRECISION
    if family is None:
        family = lambert_family()
    z = binary([0, 1])
    rows = [binary([])]
    for n in range(1, 19):
        row = z * family[n].derivative()
        for j in range(1, n):
            row += rows[j].mul_low(family[n - j], last + 1)
        rows.append(row.truncate(last + 1))
    return sum(int(rows[18][17 + 240 * i]) << i for i in range(count))


def first_scale(count):
    return next(scale_bits(16, 1, range(1, 15 * count, 15)))


def delta_features(labels):
    """Columns Δ^(1+8i), 1 ≤ i ≤ 64, in the residue coordinate (N-1)/8."""
    stop = (labels[-1] - 1) // 8 + 1
    mask = (1 << stop) - 1
    offsets = [(n - 1) // 8 for n in labels]
    triangular = [i * (i + 1) // 2 for i in range(isqrt(2 * stop) + 1)]
    # Δ=z ψ(z^8), so each step adds one shift and multiplies by ψ(q^8), q=z^8.
    value = sum(1 << t for t in triangular if t < stop)
    shifts = [1 + 8 * t for t in triangular if 1 + 8 * t < stop]
    for _ in range(64):
        product = 0
        for shift in shifts:
            product ^= value << shift
        value = product & mask
        yield sum(((value >> offset) & 1) << i for i, offset in enumerate(offsets))


def rank(vectors):
    basis = {}
    for vector in vectors:
        while vector and vector.bit_length() in basis:
            vector ^= basis[vector.bit_length()]
        if vector:
            basis[vector.bit_length()] = vector
    return len(basis)


def check_grid(step, shift, count, rows):
    labels = [shift + step * (1 + 15 * i) for i in range(count)]
    assert all(n % 240 == 17 for n in labels)
    vectors = list(delta_features(labels))
    marks = sum((direct_count(n) & 1) << i for i, n in enumerate(labels))
    primes, squarefree = sieve(step, shift, count)
    expected = [(marks >> i & 1) * squarefree[i] for i in range(count)]
    assert expected == primes == [int(fmpz(n).is_prime()) for n in labels]
    for j, part in enumerate(scale_bits(step, shift, range(1, 15 * count, 15))):
        if 4**j > len(vectors):
            break
        assert vectors[4**j - 1] == part

    ranks = rank(vectors), rank(vectors + [marks])
    assert ranks == (64, 65)
    print(
        "B, K, count, primes, marks, ranks",
        step,
        shift,
        count,
        sum(primes),
        marks.bit_count(),
        ranks,
    )

    if step == 16:
        for first, second in ((65537, 60977), (26177, 8897)):
            a, b = labels.index(first), labels.index(second)
            assert primes[a] and squarefree[b] and not primes[b]
            assert marks >> a & 1 and not (marks >> b & 1)
            width = 16 if first == 65537 else 8
            left = sum(((v >> a) & 1) << j for j, v in enumerate(vectors[:width]))
            right = sum(((v >> b) & 1) << j for j, v in enumerate(vectors[:width]))
            assert left == right
            assert left == (19520 if width == 16 else 0)
            limit = 2 * (1 + 8 * (width + 1))
            assert all(row.bit_length() <= width for row in rows[:limit])
            print(
                "Prime, composite, common word, last X index", first, second, hex(left), limit - 1
            )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this replay")
    ctx.threads = 1
    start = process_time()
    table = projected_rows()
    for args in ((16, 1, 512), (256, 1, 128), (256, 241, 128)):
        check_grid(*args, table)
    direct, direct_ms = measure(first_scale, 103)
    lambert, lambert_ms = measure(first_row, 103)
    cached, cached_ms = measure(first_row, 103, lambert_family())
    assert direct == lambert == cached
    print(
        "First scale, 103 labels, direct, Lambert and cached ms",
        round(direct_ms, 4),
        round(lambert_ms, 4),
        round(cached_ms, 4),
    )
    print("Replay CPU seconds", round(process_time() - start, 4))
