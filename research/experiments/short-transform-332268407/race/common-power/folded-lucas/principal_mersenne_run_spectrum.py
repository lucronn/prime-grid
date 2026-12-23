"""Exhaustive binary orbit completions for the Mersenne run test at p=11."""

from math import gcd


P = 11
M = (1 << P) - 1
FACTORS = (23, 89)
S = (6 * P + 70) // 29
WORD_MASK = (1 << (S - 1)) - 1


def orbits():
    seen = set()
    result = []
    for a in range(M):
        if a in seen:
            continue
        orbit = []
        x = a
        while x not in seen:
            orbit.append(x)
            seen.add(x)
            x = 2 * x % M
        assert x == a and len(orbit) == (P if a else 1)
        result.append(orbit)
    return result


def root_powers():
    # Multiply by X modulo X^11 + X^2 + 1. The full cycle checks primitivity.
    powers = []
    value = 1
    for _ in range(M):
        powers.append(value)
        value <<= 1
        if value > M:
            value ^= (1 << P) | 5
    assert value == 1 and set(powers) == set(range(1, M + 1))
    return powers


def fourier_columns(cycles):
    """Each bit of a column is one binary frequency orbit."""
    powers = root_powers()
    columns = []
    for orbit in cycles:
        column = 0
        for index, frequency in enumerate(cycles):
            k = frequency[0]
            coefficient = 0
            for a in orbit:
                coefficient ^= powers[(-k * a) % M]
            assert coefficient in (0, 1)
            column |= coefficient << index
        columns.append(column)
    return columns


def direct_discrepancy(u, jacobi_bit):
    word = WORD_MASK if jacobi_bit else 0
    for x in range(1, (M + 1) // 2):
        y = x * x % M
        z = u * y % M
        for j in range(1, S):
            if (0 < (y << j) < M) != (0 < (z << j) < M):
                word ^= 1 << (j - 1)
    return word


def run_checks(cycles, columns):
    # Characters 0, 1, 2, 3 correspond to the empty set, 23, 89, and both.
    transforms = [0] * 4
    unit_transform = 0
    holes = [0]
    unit_count = 0
    for orbit, column in zip(cycles, columns):
        u = orbit[0]
        if gcd(u, M) != 1:
            holes += [mask ^ column for mask in holes]
            continue
        unit_count += 1
        unit_transform ^= column
        signs = 0
        expected = 0
        for index, q in enumerate(FACTORS):
            if pow(u, (q - 1) // 2, q) == q - 1:
                signs |= 1 << index
                expected ^= WORD_MASK ^ ((q >> 1) & WORD_MASK)
        assert direct_discrepancy(u, signs.bit_count() % 2) == expected
        for active in (1, 2, 3):
            if (active & signs).bit_count() % 2:
                transforms[active] ^= column

    assert unit_count == 176 and len(set(holes)) == len(holes) == 2048
    print(f"Direct words: {unit_count}. Binary completions per bit: {len(holes)}.")
    for active in (1, 2, 3):
        selected = [q for index, q in enumerate(FACTORS) if active & (1 << index)]
        predicted = sum((q - 1) // 2 for q in selected)
        for constant in (0, 1):
            initial = transforms[active] ^ (unit_transform if constant else 0)
            spectra = [initial ^ change for change in holes]
            # The zero frequency has size one. Every other orbit has size P.
            frequencies = min(P * (mask >> 1).bit_count() + (mask & 1) for mask in spectra)
            orbit_count = min(mask.bit_count() for mask in spectra)
            assert frequencies == predicted and orbit_count == predicted // P
            print(f"{selected}, c={constant}: {frequencies} frequencies, {orbit_count} orbits")


def check_prize_bound():
    r = 1_300_000
    s_min = (6 * 332_192_807 + 70) // 29
    assert 2 * 500_000_000 * r + 1 < 1 << 51
    assert 51 * r < s_min - 1
    print(f"Squarefree composite word: more than {r*r:,} orbits")


if __name__ == "__main__":
    cycles = orbits()
    run_checks(cycles, fourier_columns(cycles))
    check_prize_bound()
