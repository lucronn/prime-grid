"""Exact low-degree tagged bits, cyclic aliases and subset distinguishability."""

from time import process_time

from flint import ctx

from proth_diffusion_cartier import monomials, multiply
from proth_diffusion_ghost import binary_ah, factor, units, weighted
from proth_eta import EXPONENT


LABELS = (5, 21, 29)


def first_tag(m, u):
    """Return (weight, difference in exponents, S exponent index) or None."""
    weight, remainder = divmod(m + (u - 1).bit_count(), 4)
    level = 3 * (weight - 1)
    gap = m - 3 * weight
    if remainder or level % 2 == 0 or gap < 1:
        return None
    return weight, gap, level


def active(m):
    """Append one binary digit immediately before the final one."""
    yield 1
    stack = [3]
    while stack:
        d = stack.pop()
        if d * 8**(d.bit_count() - 1) <= 29 << (m - 3):
            yield d
            stack.extend((2 * d - 1, 2 * d + 1))


def first_tag_checks():
    tested = 0
    for m in range(19, 26):
        found = {u: [] for u in LABELS}
        for d in active(m):
            weight = d.bit_count()
            scale = 8 ** (weight - 1)
            for u in LABELS:
                rest = (u << (m - 3)) - d * scale
                if rest > 0 and rest.bit_count() == 1 and rest.bit_length() % 2 == 0:
                    found[u].append((weight, d, rest.bit_length() - 1))
        for u in LABELS:
            result = first_tag(m, u)
            if result:
                weight, gap, level = result
                assert found[u] == [(weight, (u << gap) - 1, level)]
            else:
                assert not found[u]
            tested += 1
    print("Direct single-copy checks", tested)
    assert [first_tag(EXPONENT, u) for u in LABELS] == [
        (83_048_202, 83_048_201, 249_144_603), None, None]
    terms = (EXPONENT + 2) // 2
    assert terms == 166_096_404 and terms % 6 == 0
    assert [pow(2, i, 7) for i in range(1, 13, 2)] == [2, 1, 4] * 2


def compressed_targets():
    depth = EXPONENT - 6
    count = 332_192_787
    for u, extra in zip(LABELS, (0, 7, 11)):
        offset = count + 3 + 8 * extra
        assert offset % 2 == 0 and offset < 1 << 29
        assert depth + (u - 1).bit_count() - (offset - 1).bit_count() == count
        assert (u - 1) % 2 == 0
    assert depth - ((1 << 28) - 1) + 4 == 63_757_350
    print("Target singleton count and precision for period seven", count, depth + 1)


def power_bound(numerator, denominator, exponent, upper):
    """Directed binary powering. Return mantissa / 2^64 times 2^scale."""
    unit = 1 << 64
    value = unit
    scale = 0
    for bit in bin(exponent)[2:]:
        scale *= 2
        value = (value * value + (unit - 1 if upper else 0)) // unit
        if bit == "1":
            value = (value * numerator + (denominator - 1 if upper else 0)) // denominator
        while value >= 2 * unit:
            value = (value + int(upper)) // 2
            scale += 1
    return value, scale


def count_bound():
    m = EXPONENT
    lower, upper, scale = 1_380_277_569, 1_380_277_570, 10**9
    assert lower**4 < lower**3 * scale + scale**4
    assert upper**4 > upper**3 * scale + scale**4
    assert upper**4 < 4 * scale**4
    counts = [1, 1, 1, 1]
    while len(counts) <= 26:
        counts.append(counts[-1] + counts[-4])
    for i in range(8, 12):
        assert counts[i] * scale**(i - 2) > upper**(i - 2)
    for i in range(2, 6):
        assert 3 * counts[i] * scale**i < 2 * lower**i
    low, shift = power_bound(lower, scale, m - 2, False)
    assert shift == 154_455_840 and low * 10 > 17 << 64
    high, shift = power_bound(upper, scale, m + 1, True)
    assert shift == 154_455_842 and high * 2 < 3 << 64
    assert m < 1 << 29
    for n in range(19, 26):
        exact = sum(d.bit_count() >= 3 for d in active(n))
        by_prefix = sum(counts[n - j] for j in (0, 4, 8, 13)) - (n - 1)
        assert exact == by_prefix
    print("Log2 of active weight >= 3 count lies strictly between", shift - 1, shift)


def atoms(m):
    """Compute S phi_1 and each active phi_d separately in X=x^8."""
    size = (29 << (m - 3)) + 1
    _, limit = units(max(16, size.bit_length()))
    ah = list(monomials(binary_ah(size)))
    base = weighted(factor(1, size, limit, ah), size)
    base = sum(1 << (i // 8) for i in monomials(base) if i % 8 == 0)
    parts = {}
    for d in range(3, size // 8 + 1, 2):
        scale = 8**(d.bit_count() - 1)
        if d * scale >= size:
            continue
        atom = factor(d, (size - 1) // scale + 1, limit, ah)
        parts[d] = sum(1 << (i * (scale // 8)) for i in monomials(atom))
    return base, parts, limit


def votes(m, series):
    return tuple((series >> (u << (m - 6))) & 1 for u in LABELS)


def concrete_collisions():
    for m in (10, 11, 13):
        base, parts, limit = atoms(m)
        size = (29 << (m - 6)) + 1

        def read(ids, nonconstant=False):
            result = base
            for d in ids:
                result = multiply(result, parts[d] ^ int(nonconstant), size)
            return votes(m, result)

        def weight(d, modulus):
            return limit(d) * pow(d, -1, modulus) % modulus

        if m in (10, 11):
            assert (weight(7, 8) + weight(21, 8)) % 8 == 0
            full = read(parts)
            omitted = read(set(parts) - {7, 21})
            assert full == (11 - m, 0, 1)
            assert omitted == (11 - m, 1, 1)
            print("Exponent, full and omitted triples", m, full, omitted)
        if m == 13:
            assert [weight(d, 512) for d in (17, 129)] == [169, 425]
            assert 17 % 7 == 129 % 7
            assert read([5, 17]) == (1, 1, 0)
            assert read([5, 129]) == (0, 0, 1)
            mask = (29 << 7) - (3 + 7 + 8 * 11)
            indices = [1 + (1 << i) for i in monomials(mask)]
            assert len(indices) == 7 and 17 in indices and 129 not in indices
            assert read([11] + indices, True) == (0, 0, 1)
            indices[indices.index(17)] = 129
            assert read([11] + indices, True) == (0, 0, 0)
            print("Period-seven swap and first-term construction verified at m", m)


def distinguishability():
    m = 10
    last = 29 << (m - 9)
    base, parts, _ = atoms(m)
    rows, columns = [1], [base]
    for d, atom in parts.items():
        if d.bit_count() == 2:
            columns += [multiply(c, atom, 8 * last + 1) for c in columns]
        else:
            reduced = sum(1 << (i // 8) for i in monomials(atom))
            rows += [multiply(r, reduced, last + 1) for r in rows]
    columns = [sum(1 << (i // 8) for i in monomials(c) if i % 8 == 0)
               for c in columns]
    signatures = set()
    for row in rows:
        functional = 0
        for u in LABELS:
            target = u << (m - 9)
            functional ^= sum(1 << (target - j) for j in monomials(row) if j <= target)
        signatures.add(sum(((functional & c).bit_count() % 2) << j
                           for j, c in enumerate(columns)))
    assert len(signatures) == len(rows) == 1024 and len(columns) == 256
    print("Distinct output signatures and common lower masks", len(signatures), len(columns))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    first_tag_checks()
    compressed_targets()
    count_bound()
    concrete_collisions()
    distinguishability()
    print("CPU seconds", round(process_time() - start, 4))
