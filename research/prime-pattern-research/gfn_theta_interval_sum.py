"""Small checks for the shifted ordinary coefficient on consecutive raw bases."""

from math import isqrt


def low(value):
    return value & -value


def order(word, length):
    """Order at one by folding into successively smaller dyadic rings."""
    if not word:
        return length
    result = 0
    while length > 1:
        length //= 2
        high = word >> length
        folded = (word & ((1 << length) - 1)) ^ high
        if folded:
            word = folded
        else:
            result += length
            word = high
    return result


def normalized(base, e, cycle):
    shift = e + 2
    value = pow(base, 1 << e, cycle << shift) - 1
    assert value % (1 << shift) == 0
    return value >> shift


def unweighted():
    # Rows encode (1+x)^j directly over the binary field.
    pascal = [1]
    for _ in range(255):
        pascal.append(pascal[-1] ^ (pascal[-1] << 1))
    for e in (1, 2, 3, 22):
        wrong = total = 0
        for start in range(1, 66, 2):
            word = 0
            for n in range(1, 33):
                word ^= pascal[normalized(start + 6 * (n - 1), e, 256)]
                predicted = (low(n) + low(start + 3 * n - 3)) // 2 - 1
                assert word and low(word).bit_length() - 1 == predicted
                wrong += predicted != low(n) - 1
                total += 1
        print("Interval", e, total, "center omitted", wrong)
        assert wrong


def field_powers():
    # Check the entire nonzero group, including distinct inverse orbit.
    powers = [1]
    for _ in range(4095):
        value = powers[-1] << 1
        if value >= 4096:
            value ^= 0x1053
        powers.append(value)
    assert powers[-1] == 1 and set(powers[:-1]) == set(range(1, 4096))
    assert all(pow(2, i, 4095) != 4094 for i in range(12))
    return powers[:-1]


def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            leading = row.bit_length()
            if leading not in pivots:
                pivots[leading] = row
                break
            row ^= pivots[leading]
    return len(pivots)


def check_projection(start, count, e, both, q, powers, step=1):
    # Fold by true modular powers, separately by the two reflected preimages.
    true_cells = [0] * (q // 2)
    phases = [0] * q
    inverse = pow(3, -1, q)
    gap = 4 if start % 6 == 1 else 2
    offset = (gap // 2) * inverse
    for i in range(count):
        index, arm = divmod(i, 2) if both else (i, 0)
        base = start + 6 * index + gap * arm
        weight = powers[(step * i) % len(powers)]
        true_cells[normalized(base, e, q // 2)] ^= weight
        phases[(index + offset * arm) % q] ^= weight
    for j, forward in enumerate(phases):
        opposite = phases[(-start * inverse - j) % q]
        cell = normalized(start + 6 * j, e, q // 2)
        assert true_cells[cell] == forward ^ opposite
    return rank(true_cells)


def projections():
    powers = field_powers()
    checks = 0
    for both, q, minimum in ((False, 128, 72), (True, 1024, 192)):
        for e in (2, 22):
            for start in (1, 5, 2_468_413_345, 2_468_413_349):
                for n in (minimum, minimum + 1, q - 1, q, q + 1,
                          2 * q - 1, 2 * q, 2 * q + 1, 4094):
                    assert check_projection(start, n, e, both, q, powers) == 12
                    checks += 1
    # Base order 35 still has degree 12 and a distinct reciprocal orbit.
    assert all(pow(2, i, 35) not in (1, 34) for i in range(1, 12))
    assert check_projection(1, 128 * 35, 22, False, 128, powers, 117) == 0
    assert check_projection(5, 256, 2, False, 128, powers, 0) == 0
    print("Full ranks", checks, "zero ranks", 2)


def square_order(t):
    if t <= 3:
        return (0, 1, 4, 16)[t]
    return (1 << (t + 2)) - 8


def circle_bit(x):
    result = 0
    for a in range(2, x + 1, 2):
        square = x * x + 1 - a * a
        result ^= isqrt(square) ** 2 == square
    return result


def products():
    total = lost = positive = 0
    for e, h, bases in ((1, 1, (1, 5, 7, 11, 13, 17)),
                        (1, 2, (5, 7, 11, 13, 17, 19)),
                        (1, 3, (1, 5, 7, 11)),
                        (1, 4, (5, 7, 11)),
                        (1, 5, (1, 5, 7)),
                        (1, 6, (1, 5)),
                        (1, 7, (1,)),
                        (2, 2, (1, 5, 7)),
                        (2, 3, (1, 5))):
        x_values = [(d ** (1 << (e - 1))) << h for d in bases]
        x = x_values[-1]
        cycle = 1 << (2 * x * x).bit_length()
        ring = (1 << cycle) - 1
        odd = sum(1 << (b * b) for b in range(1, x, 2))
        theta = 0
        for a in range(2, x + 1, 2):
            theta ^= odd << (a * a)
        theta_order = 8 * ((1 << (h - 1)) - 1) + 4 * square_order(h - 1)
        assert order(theta, cycle) == theta_order
        bits = [circle_bit(value) for value in x_values]
        for subset in range(1, 1 << len(bases)):
            combined = expected = mask = 0
            for i, value in enumerate(x_values):
                if subset & (1 << i):
                    combined ^= theta << (cycle - 1 - value * value)
                    expected ^= bits[i]
                    mask ^= 1 << normalized(bases[i], e, 256)
            combined = (combined & ring) ^ (combined >> cycle)
            assert combined & 1 == expected
            predicted = theta_order + (order(mask, 256) << (2 * h + e + 2))
            assert predicted < cycle and order(combined, cycle) == predicted
            if predicted > 0:
                short = 1 << (predicted.bit_length() - 1)
                size = cycle
                while size > short:
                    size //= 2
                    combined = (combined & ((1 << size) - 1)) ^ (combined >> size)
                assert not combined
                lost += expected
            total += 1
            positive += expected
    assert lost
    print("Guarded products", total, "nonzero", positive, "lost on short cycle", lost)


def multiply(a, b):
    product = 0
    while b:
        if b & 1:
            product ^= a
        b >>= 1
        a <<= 1
        if a >> 32:
            a ^= 0x100400007
    return product


def geometric(base, count):
    """Return base**count and the sum of preceding powers by doubling."""
    if not count:
        return 1, 0
    middle, prefix = geometric(base, count // 2)
    end = multiply(middle, middle)
    full = prefix ^ multiply(middle, prefix)
    if count % 2:
        return multiply(end, base), full ^ end
    return end, full


def projected_mask(start, n, q, direct=False):
    """Use q pairs of raw phases and q/2 normalized degree slots."""
    cells = [0] * (q // 2)
    parity = 0
    if direct:
        step = 1
        overlap = 0
        extra = n
    else:
        step, _ = geometric(2, 2 * q)
        overlap, extra = divmod(n, q)
    end, short = geometric(step, overlap)
    long = short ^ end
    for j in range(min(q, n) if not direct else n):
        for gap in (0, 4):
            index = normalized(start + 6 * j + gap, 22, q // 2)
            cells[index] ^= long if j < extra else short
            parity ^= ((overlap + (j < extra)) & 1) << index
            short = multiply(short, 2)
            long = multiply(long, 2)
    return cells, parity


def physical():
    low_d, high_d = 77_137_917 << 5, 90_999_999 << 5
    for residue in (1, 5):
        start = low_d + (residue - low_d) % 6
        n = (high_d - start) // 6 + 1
        center = start + 3 * n - 3
        print("Raw arm", start, n, center, (low(n) + low(center)) // 2 - 1)
    start = low_d + 1
    group = (1 << 32) - 1
    assert geometric(2, group)[0] == 1
    for divisor in (3, 5, 17, 257, 65537):
        assert geometric(2, group // divisor)[0] != 1
    assert projected_mask(start, 4571, 2048) == projected_mask(start, 4571, 2048, True)
    rows, parity = projected_mask(start, n, 2048)
    larger, extra = projected_mask(start, n, 4096)
    assert [a ^ b for a, b in zip(larger, larger[1024:])] == rows
    assert parity == ((extra & ((1 << 1024) - 1)) ^ (extra >> 1024))
    combined = order(parity, 1024)
    assert combined == 48
    # Coefficient j collects every residue whose bits include those of j.
    for bit in range(10):
        for i in range(1024):
            if not (i & (1 << bit)):
                rows[i] ^= rows[i | (1 << bit)]
    assert multiply(3, rows[0]) == 1 ^ geometric(2, 2 * n)[0]
    indices = []
    for i in range(1024):
        if rank(rows[:i + 1]) > len(indices):
            indices.append(i)
        if len(indices) == 32:
            break
    assert indices == list(range(32))
    print("Interleaved order", combined, "new rank at", indices)


def forced_zeros():
    prime = 167_772_161
    assert all(prime % d for d in range(2, isqrt(prime) + 1))
    assert prime % 5 == 1
    witnesses = {}
    probes = max_k = 0
    for j in range(4096):
        for k in range(1024):
            d = 2_468_413_345 + 12 * (j + 4096 * k)
            if d % 5 == 0:
                continue
            probes += 1
            if pow(d << 48, 1 << 22, prime) != prime - 1:
                continue
            remainder = pow(d << 48, 1 << 22, prime * prime) + 1
            assert remainder % prime == 0
            if remainder == prime * prime:
                continue
            assert (77_137_917 << 5) < d < (90_999_999 << 5) and d % 6 == 1
            assert pow(d << 48, 1 << 22, 5) == 1
            witnesses[normalized(d, 22, 4096)] = d
            max_k = max(max_k, k)
            break
    assert set(witnesses) == set(range(4096))
    print("Zero witnesses", len(witnesses), probes, max_k,
          min(witnesses.values()), max(witnesses.values()))


if __name__ == "__main__":
    unweighted()
    projections()
    products()
    physical()
    forced_zeros()
