"""A shorter untrusted checkpoint for the quadratic midpoint family."""

from time import process_time

from flint import ctx, fmpz

from grid_parallel_pelldiskmidnine import SIZE, Q, label

ORDER_BITS = 92_818_597


def supported(q, j, r):
    """Check the descent inequalities by bit lengths, without constructing N."""
    if not all(isinstance(v, int) for v in (q, j, r)):
        return False
    if j < 0 or q % 8 != 6 or not q // 2 < r < q:
        return False
    ell = 1 + 10 * j
    d = 5 * ell * ell - 2
    c = d * d + 5
    a = r - q // 2
    b = 2 * a
    l_bits = 2 * q - 3 * r
    return (
        2 * b <= l_bits
        and (4 * ell).bit_length() <= a
        and (2 * d * (d * d + 15)).bit_length() <= 3 * b - l_bits
        and (2 * (1 + 4 * ell) * c * c).bit_length() <= 6 * b - 2 * l_bits - a
    )


def signed_schedule(q, j):
    """Squaring runs and signed base-two adjustments for 5(N-1)/2^q."""
    ell = 1 + 10 * j
    d = 5 * ell * ell - 2
    # The leading signed digits 10 are already represented by the residue 4.
    cursor = q - 1
    for bits, shift, direction in ((ell, q // 2 + 2, -1), (d, 0, 1)):
        while bits:
            high = bits.bit_length() - 1
            position = shift + high
            if position >= cursor:
                raise ValueError("Overlapping signed exponent blocks")
            yield cursor - position, direction
            cursor = position
            bits -= 1 << high
    assert cursor == 0  # d is odd.


def generate(q, j, r):
    """Return the saved residue and the final test residue for a supported label."""
    if not supported(q, j, r):
        raise ValueError("The checkpoint parameters do not meet the certificate bounds")
    n = label(fmpz(1) << (q // 2), j)
    value = fmpz(4)
    for run, direction in signed_schedule(q, j):
        for _ in range(run):
            value = value * value % n
        if direction < 0:
            if value % 2:
                value += n
            value >>= 1
        else:
            value <<= 1
            if value >= n:
                value -= n
    for _ in range(q - r - 1):
        value = value * value % n
    witness = value
    for _ in range(r - 1):
        value = value * value % n
    return witness, value


def verify(q, j, r, witness):
    """A true result proves primality of label(2^(q/2), j) from any residue."""
    if not supported(q, j, r):
        raise ValueError("The checkpoint parameters do not meet the certificate bounds")
    n = label(fmpz(1) << (q // 2), j)
    if not isinstance(witness, (int, fmpz)) or not 0 <= witness < n:
        raise ValueError("Expected a canonical residue")
    value = fmpz(witness)
    for _ in range(r - 1):
        value = value * value % n
    return value == n - 1


def reduced():
    """Compare a fixed set of smaller labels with FLINT and the full fourth power test."""
    total = certificates = accepted = 0
    for q in range(70, 519, 56):
        t = fmpz(1) << (q // 2)
        count = checks = primes = 0
        for j in range(64):
            ell = 1 + 10 * j
            d = 5 * ell * ell - 2
            c = d * d + 5
            n = label(t, j)
            prime = None
            for r in range(q // 2 + 1, 4 * q // 7 + 1):
                u = 1 << (r - q // 2)
                scale = u * u
                length = 1 << (2 * q - 3 * r)
                direct = (
                    length % (scale * scale) == 0
                    and 4 * ell < u
                    and 2 * d * (d * d + 15) * length < scale**3
                    and 2 * (1 + 4 * ell) * u * c * c * length**2 < scale**6
                )
                assert supported(q, j, r) == direct
                if not direct:
                    continue
                factor = 1 << r
                a = scale * length
                e = 4 * ell * u * length
                assert factor == scale**2 * length and t == u**3 * length
                assert d * a < factor and e + length < a
                assert (scale * e + 2) % 5 == 4
                assert 5 * (n - 1) == factor * (factor * (factor * length - e) + d * a)
                if prime is None:
                    schedule = list(signed_schedule(q, j))
                    assert sum(run for run, _ in schedule) == q - 1
                    prefix = 2
                    for run, direction in schedule:
                        prefix = (prefix << run) + direction
                    assert (prefix << q) == 5 * (n - 1)
                    prime = bool(n.is_prime())
                    assert prime == (pow(2, (n - 1) // 4, n) == n - 1)
                    final = pow(2, 5 * (int(n) - 1) // 4, int(n))
                    assert prime == (final == n - 1)
                    count += 1
                    primes += prime
                exponent, rem = divmod(5 * (n - 1), 2 * factor)
                assert not rem
                witness, residue = generate(q, j, r)
                assert witness == pow(2, int(exponent), int(n))
                assert residue == final
                result = verify(q, j, r, witness)
                assert result == prime
                assert not verify(q, j, r, 1)
                checks += 1
                accepted += result
        total += count
        certificates += checks
        print("q, labels, primes, checkpoints", q, count, primes, checks)
    assert (total, certificates, accepted) == (183, 317, 3)
    print(
        "Total labels, checkpoints, successful checkpoint checks",
        total,
        certificates,
        accepted,
    )


def prize():
    assert Q == 166_096_406 and SIZE == 1 << 27
    r = ORDER_BITS
    a = r - Q // 2
    b = 2 * a
    l_bits = 2 * Q - 3 * r
    assert (a, b, l_bits) == (9_770_394, 19_540_788, 53_737_021)
    assert (3 * b - l_bits, 6 * b - 2 * l_bits - a) == (4_885_343, 292)
    # All three left sides depending on j increase on this interval.
    assert supported(Q, SIZE - 1, r) and not supported(Q, SIZE - 1, r - 1)
    largest = 1 + 10 * (SIZE - 1)
    maximum = largest.bit_length() + (5 * largest**2 - 2).bit_length()
    assert maximum == 94
    for j in (0, 3, SIZE - 1):
        steps = list(signed_schedule(Q, j))
        assert sum(run for run, _ in steps) == Q - 1
        assert len(steps) <= maximum
    assert len(list(signed_schedule(Q, 3))) == 11
    before = (Q - 1) + (Q - r - 1)
    total = before + (r - 1)
    assert (before, total, total + r - 1) == (239_374_213, 332_192_809, 425_011_405)
    print("Squarings to save, to finish, with recheck", before, total, total + r - 1)
    print("Maximum signed adjustment bound", maximum)
    print("Order bits, verification squarings, saved from q-2", r, r - 1, Q - r - 1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    prize()
    reduced()
    print("CPU seconds", process_time() - start)
