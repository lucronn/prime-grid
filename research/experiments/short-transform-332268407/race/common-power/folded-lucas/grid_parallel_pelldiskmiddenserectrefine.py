"""Small controls for the projection, eight-lane coefficient and adaptive decoder."""

from bisect import bisect_left
from collections import Counter
from math import isqrt
from random import Random

from flint import fmpz

from grid_parallel_pelldiskmiddenserectpack import (
    ADDRESS,
    SIDE,
    WEIGHT,
    decode,
    element,
    extra_pairs,
    integer,
    tag,
)


def budget():
    count = 8_881_216
    depth = 22
    levels = 55_380_000
    assert 3 * 2 ** (depth - 1) < count <= 3 * 2**depth
    expected_false = count / 2**32
    error_units = (1 + expected_false) * (depth / 32 + 2**-32)
    assert error_units < 1
    print("possible overload levels", depth, "index bits", 32 * 332277505)
    print("coarse tape bits", levels + 31, "fine tape bits", levels + 159)
    print(
        "expected false upper bound",
        expected_false,
        "joint error in 2^-128 units",
        error_units,
    )
    print(
        "packed reads for 0-3 primes",
        [1 + depth * expected_false / (4 - p) for p in range(4)],
    )


def level(value, cap):
    return min((value & -value).bit_length() - 1, cap)


def project(parity, tape, width):
    word = 0
    while parity:
        bit = parity & -parity
        word ^= tape >> (bit.bit_length() - 1)
        parity ^= bit
    return word & ((1 << width) - 1)


def uniform_control():
    cap, width = 5, 3
    for parity in range(1, 1 << cap):
        counts = Counter(
            project(parity, tape, width) for tape in range(1 << (cap + width - 1))
        )
        assert len(counts) == 1 << width and set(counts.values()) == {1 << (cap - 1)}
    print("Toeplitz controls", (2**cap - 1) * 2 ** (cap + width - 1), "exactly uniform")


def fourth_power(series, limit):
    """Truncated binary series represented as a bit vector."""
    result = 0
    series &= (1 << (limit // 4 + 1)) - 1
    while series:
        bit = series & -series
        result |= 1 << (4 * (bit.bit_length() - 1))
        series ^= bit
    return result


def plane_products(tape, cap, width, limit):
    theta = [sum(1 << (v * v) for v in range(1, isqrt(limit) + 1))]
    for _ in range(cap):
        theta.append(fourth_power(theta[-1], limit))
    # The highest plane uses the long sum. Lower ones come from adjacent windows.
    window = 0
    for g in range(cap):
        if (tape >> (g + width - 1)) & 1:
            window ^= theta[g]
    products = [0] * width
    for j in reversed(range(width)):
        boundary = theta[cap] if (tape >> (cap + j - 1)) & 1 else 0
        shifted = fourth_power(window, limit) ^ boundary
        weighted = window ^ shifted
        product = 0
        for m in range(-isqrt(limit), isqrt(limit) + 1):
            exponent = m * (3 * m - 1)
            if 0 < exponent <= limit:
                product ^= weighted << exponent
        products[j] = product & ((1 << (limit + 1)) - 1)
        if j:
            window = shifted ^ (theta[0] if (tape >> (j - 1)) & 1 else 0)
    return products


def folded_control(rng):
    limit = 16384
    cap = 5
    for width in (32, 160):
        tape = rng.getrandbits(cap + width - 1)
        planes = plane_products(tape, cap, width, limit)
        reference = [0] * (limit + 1)
        for v in range(1, isqrt(limit) + 1):
            weight = project(1 << (level(2 * v, cap) - 1), tape, width)
            for m in range(-isqrt(limit), isqrt(limit) + 1):
                k = v * v + m * (3 * m - 1)
                if m and k <= limit:
                    reference[k] ^= weight
        # Transpose the direct reference into binary planes for comparison.
        bytes_per_plane = (limit + 8) // 8
        for j, plane in enumerate(planes):
            expected = bytearray(bytes_per_plane)
            for k, weight in enumerate(reference):
                expected[k // 8] |= ((weight >> j) & 1) << (k % 8)
            assert plane == int.from_bytes(expected, "little")
    print("folded series", limit + 1, "coefficients at both 32 and 160 bits")


def lane_word(address, coarse, rho):
    """Evaluate the diagonal norm in the address field and multiply eight lanes."""
    value = element(ADDRESS, coarse)
    norm = ADDRESS.one()
    for j in range(32):
        norm *= value.frobenius(j)
    assert norm == value ** (2**32 - 1)
    bits = tag(address, rho)
    word = 0
    for j in range(8):
        lane = element(ADDRESS, (bits >> (32 * j)) & 0xFFFFFFFF)
        word |= integer(lane * (1 + norm)) << (32 * j)
    assert word == (bits if coarse == 0 else 0)
    return word


def panel(start, width, height, cap):
    records = {}
    for j in range(height):
        for i in range(width):
            address = i + SIDE * j
            u = start * 4**i * 9**j
            n = 1 + 12 * u**2
            assert n % 5 == 3 and u % 6 == 0
            parity = 0
            for m in range(-u, u + 1):
                square = u**2 - m * (3 * m - 1)
                if m and square > 0 and isqrt(square) ** 2 == square:
                    parity ^= 1 << (level(2 * isqrt(square), cap) - 1)
            direct = 0
            for x in extra_pairs(u):
                y = isqrt((n - x**2) // 3)
                direct ^= 1 << (level(y, cap) - 1)
            assert direct == parity
            prime = bool(fmpz(n).is_prime())
            assert (parity == 0) == prime
            records[address] = (n, parity, prime)
    return records


def search(mask, read, probe, prove, rho, costs):
    """Read one child at each overload and derive the other by XOR."""

    def visit(lo, hi, word):
        candidates = decode(word, rho)
        if candidates is not None:
            for address in candidates:
                index = bisect_left(mask, address, lo, hi)
                if index == hi or mask[index] != address:
                    raise ValueError("decoded address outside active mask")
            for i, address in enumerate(candidates):
                coarse, fine = probe(address)
                costs["probes"] += 1
                if coarse:
                    raise ValueError("decoded address failed coarse membership")
                if not fine:
                    costs["proofs"] += 1
                    if prove(address):
                        return address
                word ^= tag(address, rho)
                assert decode(word, rho) == candidates[i + 1 :]
                costs["peeled"] += 1
            return None
        assert hi - lo > 3
        mid = (lo + hi) // 2
        left = read(lo, mid)
        costs["reads"] += 1
        winner = visit(lo, mid, left)
        if winner is not None:
            return winner
        costs["right"] += 1
        return visit(mid, hi, word ^ left)

    costs["reads"] += 1
    return visit(0, len(mask), read(0, len(mask)))


def trials(records, rho, coarse_tape, fine_tape, masks):
    raw = {}
    words = {}
    for address, (_, parity, _) in records.items():
        coarse = project(parity, coarse_tape, 32)
        raw[address] = (coarse, project(parity, fine_tape, 160))
        words[address] = lane_word(address, coarse, rho)

    def prove(address):
        n = records[address][0]
        z = pow(5, (n - 1) // 6, n)
        return (z**2 - z + 1) % n == 0

    costs = Counter()
    for mask in masks:
        prefix = [0]
        for address in mask:
            prefix.append(prefix[-1] ^ words[address])
        expected = next((a for a in mask if records[a][2]), None)
        result = search(
            mask,
            lambda lo, hi, sums=prefix: sums[lo] ^ sums[hi],
            raw.__getitem__,
            prove,
            rho,
            costs,
        )
        assert result == expected
    print("search masks", len(masks), dict(costs))
    return costs


def membership_controls(rho):
    for outside in (True, False):
        payload = tag(7 if outside else 0, rho)
        try:
            search(
                [0, 8],
                lambda lo, hi, word=payload: word,
                lambda address: (1, 0),
                None,
                rho,
                Counter(),
            )
        except ValueError as error:
            assert ("outside" if outside else "coarse") in str(error)
        else:
            raise AssertionError("corrupted proposal accepted")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    rng = Random(55380000)
    budget()
    uniform_control()
    folded_control(rng)
    rho = element(WEIGHT, rng.getrandbits(256))
    membership_controls(rho)
    cap = 5
    coarse_tape = rng.getrandbits(cap + 31)
    fine_tape = rng.getrandbits(cap + 159)
    for start, width, height in [(6, 5, 3), (36, 2, 3)]:
        records = panel(start, width, height, cap)
        addresses = sorted(records)
        composites = [a for a in addresses if not records[a][2]]
        print(
            "panel labels", len(records), "prime labels", len(records) - len(composites)
        )
        choices = (
            range(64)
            if len(records) == 6
            else [rng.getrandbits(len(records)) for _ in range(64)]
        )
        masks = [addresses, composites] + [
            [a for i, a in enumerate(addresses) if (choice >> i) & 1]
            for choice in choices
        ]
        ordinary = trials(records, rho, coarse_tape, fine_tape, masks)
        assert ordinary["peeled"] == 0
        correlated = trials(records, rho, 0, fine_tape, masks)
        assert (
            correlated["peeled"]
            and correlated["right"]
            and correlated["proofs"] == ordinary["proofs"]
        )
        both = trials(records, rho, 0, 0, [addresses, composites])
        assert both["proofs"] == both["probes"] and both["peeled"] >= len(composites)
