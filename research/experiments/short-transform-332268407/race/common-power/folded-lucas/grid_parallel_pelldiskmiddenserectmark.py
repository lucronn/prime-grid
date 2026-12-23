"""Group primality marker via simultaneous substitution of a random monic cubic."""

from math import gcd, prod
from random import Random
from statistics import median
from time import process_time

from flint import ctx, fmpz, fmpz_mod_ctx, fmpz_mod_mat, fmpz_mod_poly_ctx
from gmpy2 import primorial

TRIALS = 1728
READS = 64
POPULATION = 5_997_837


def budget():
    # Count all possible nonmatching label / residue characteristic pairs.
    assert POPULATION < 2**23
    assert POPULATION * 332277508 < 26 * 2**47
    assert 2**216 * 11**TRIALS < 12**TRIALS
    assert READS * 3 == 192
    bits = POPULATION * 332192809
    writes = 3 * bits * (166096406 + 104795165)
    years = writes / (8 * 320 * 10**9 * 365 * 86400)
    print(
        "Product bits lower bound, dense years for one and all ladders",
        bits,
        years,
        TRIALS * years,
    )


def panel(a, b, side):
    small = int(primorial(256))
    records = []
    for j in range(side):
        for i in range(side):
            n = (3 ** (b + 4 * j) << (a + 4 * i)) + 1
            if gcd(n, small) == 1:
                records.append((i, j, n))
    return records


def random_cubic(rng, modulus):
    return [rng.randrange(modulus) for _ in range(3)] + [1]


def shared(poly, records, coeffs):
    """Share the starting exponent and walk across each row."""
    h = poly(coeffs)
    x = poly.gen()
    i0, j0, n0 = records[0]
    min_i = min(i for i, _, _ in records)
    col = min_i
    exponent = (n0 - 1) >> (4 * (i0 - col))
    start = x.pow_mod(exponent, h)
    row = j0
    power = start
    result = []
    for i, j, _ in records:
        if row != j:
            start = start.pow_mod(81 ** (j - row), h)
            power = start
            row = j
            col = min_i
        if i > col:
            power = power.pow_mod(16 ** (i - col), h)
        col = i
        result.append(h.compose_mod(x * power % h, h))
    return result


def same_ring(poly, records, coeffs):
    h = poly(coeffs)
    x = poly.gen()
    return [h.compose_mod(x.pow_mod(n, h), h) for _, _, n in records]


def own_rings(polys, records, coeffs):
    result = []
    for poly, (_, _, n) in zip(polys, records):
        h = poly(coeffs)
        result.append(h.compose_mod(poly.gen().pow_mod(n, h), h))
    return result


def group_words(records, rng, trials, reads):
    modulus = prod(n for _, _, n in records)
    scalar = fmpz_mod_ctx(modulus)
    poly = fmpz_mod_poly_ctx(modulus)
    rows = []
    for _ in range(trials):
        results = shared(poly, records, random_cubic(rng, modulus))
        for k in range(3):
            rows.append([int(value[k]) for value in results])
    matrix = fmpz_mod_mat(rows, scalar)
    projections = fmpz_mod_mat(
        [[rng.randrange(modulus) for _ in rows] for _ in range(reads)], scalar
    )
    return modulus, (projections * matrix).tolist()


def all_masks(records, rng, trials, reads):
    start = process_time()
    modulus, words = group_words(records, rng, trials, reads)
    width = len(records)
    full = 1 << width
    print(
        "Labels, trials, reads, setup CPU", width, trials, reads, process_time() - start
    )
    outcomes = [bool(fmpz(n).is_prime()) for _, _, n in records]
    truth = sum(1 << i for i, hit in enumerate(outcomes) if hit)
    marked = expected = 0
    for mask in range(full):
        selected = [i for i in range(width) if (mask >> i) & 1]
        signals = [prod(int(values[i]) for i in selected) % modulus for values in words]
        present = gcd(modulus, *signals) > 1
        assert present == bool(mask & truth)
        marked += int(present)
        expected += int(bool(mask & truth))
    assert marked == expected
    print(
        "Primes, masks, present, elapsed CPU",
        sum(outcomes),
        full,
        marked,
        process_time() - start,
    )


def early_controls(records, rng):
    """A unit product proves absence immediately. Other outcomes require more work."""
    empty = [entry for entry in records if not fmpz(entry[2]).is_prime()]
    modulus = prod(n for _, _, n in empty)
    poly = fmpz_mod_poly_ctx(modulus)
    attempts = []
    durations = []
    reference = []
    for _ in range(32):
        start = process_time()
        for trial in range(1, 17):
            defects = shared(poly, empty, random_cubic(rng, modulus))
            vector = [rng.randrange(modulus) for _ in range(3)]
            marker = (
                prod(
                    sum(weight * int(defect[k]) for k, weight in enumerate(vector))
                    for defect in defects
                )
                % modulus
            )
            if gcd(modulus, marker) == 1:
                attempts.append(trial)
                break
        durations.append(process_time() - start)
        start = process_time()
        assert not any(fmpz(n).is_probable_prime() for _, _, n in empty)
        reference.append(process_time() - start)
    print(
        "Empty labels, certified, first try, median us early/FLINT",
        len(empty),
        len(attempts),
        attempts.count(1),
        round(1e6 * median(durations), 2),
        round(1e6 * median(reference), 2),
    )


def timing(records, rng):
    modulus = prod(n for _, _, n in records)
    poly = fmpz_mod_poly_ctx(modulus)
    polys = [fmpz_mod_poly_ctx(n) for _, _, n in records]
    times = [[], [], [], []]
    for _ in range(5):
        coeffs = random_cubic(rng, modulus)
        start = process_time()
        common = shared(poly, records, coeffs)
        times[0].append(process_time() - start)
        start = process_time()
        independent = same_ring(poly, records, coeffs)
        times[1].append(process_time() - start)
        start = process_time()
        separate = own_rings(polys, records, coeffs)
        times[2].append(process_time() - start)
        assert common == independent
        start = process_time()
        primes = [bool(fmpz(n).is_probable_prime()) for _, _, n in records]
        times[3].append(process_time() - start)
        for u, v, (_, _, n), prime in zip(common, separate, records, primes):
            assert all(int(u[k]) % n == int(v[k]) for k in range(3))
            if prime:
                assert v.is_zero()
    print(
        "Width, product bits, median CPU us shared/same/separate/FLINT",
        len(records),
        modulus.bit_length(),
        [round(median(t) * 1e6, 2) for t in times],
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    ctx.threads = 1
    rng = Random(332192809)
    start = process_time()
    budget()
    all_masks(panel(6, 5, 4), rng, TRIALS, READS)
    all_masks(panel(6, 5, 6), rng, 32, 8)
    for a, b in [(6, 5), (22, 13), (74, 45)]:
        timing(panel(a, b, 6), rng)
    for a, b in [(6, 5), (22, 13), (74, 45)]:
        early_controls(panel(a, b, 6), rng)
    print("Total CPU", process_time() - start)
