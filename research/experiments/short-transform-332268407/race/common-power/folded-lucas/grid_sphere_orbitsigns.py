"""Prime Grid seed tests for shifted Lucas characters on the signed strip."""
from collections import Counter
from hashlib import sha256
from math import isqrt
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_record_level7_predict import pixels, WIDTH, LAST
from grid_sphere_cross import FINAL_MASKS, read_records, remaining_labels as before
from grid_sphere_rational import J, R, RESIDUES, RECORDS, retained, screened_mask
from grid_strip_holdout import small_primes

B = 27
LIMITS = ((1 << 18)-1, (1 << 17)-1)

# Depth, prime pixel seed, signed label, prime divisor.
EXCLUSIONS = (
    (0, 47777, 119470355, 2282641727),
    (0, 56611, -6307825, 3204805319),
    (0, 61487, -76419727, 3780651167),
    (0, 70183, 6953621, 4925653487),
    (0, 83063, 48661257, 6899461967),
    (0, 86951, -158761437, 1080068057),
    (0, 110921, -71209065, 12303468239),
    (0, 118907, -44223763, 14138874647),
    (0, 131617, -69319287, 2474719241),
    (0, 169823, -135346081, 4119978761),
    (0, 198971, 94849373, 5655636977),
    (0, 206177, 87549975, 1848215449),
    (0, 209179, 144933839, 2573873767),
    (0, 215351, 112718735, 6625150457),
    (0, 239689, -41347063, 3379459807),
    (1, 12343, 26180729, 878814913),
    (1, 17609, 32706503, 10000233073),
    (1, 38567, -5295505, 6238762031),
    (1, 42323, 143208791, 1641710753),
    (1, 62653, -39873763, 3085755793),
    (1, 92401, 37601271, 2316550001),
    (1, 119027, 120835139, 2291564239),
    (1, 125497, 39178311, 1514270033),
)


def remaining_labels():
    """Current signed trial survivors in ascending order in each residue."""
    for residue, labels in before():
        remove = [j for _, _, j, _ in EXCLUSIONS if j % 12 == residue]
        ix = np.searchsorted(labels, remove)
        assert np.array_equal(labels[ix], remove)
        yield residue, np.delete(labels, ix)


def clear(rows, labels):
    index = (labels+J)//12
    group = np.searchsorted(RESIDUES, labels % 12)
    bits = np.array(1 << (index % 8), dtype=np.uint8)
    np.bitwise_and.at(rows, (group, index//8), ~bits)


def cross_mask():
    rows = screened_mask()
    removed = [int(line.split()[1]) for line in RECORDS.read_text().splitlines()[1:]]
    clear(rows, np.array(removed))
    clear(rows, read_records()["j"])
    assert sha256(rows).hexdigest() == FINAL_MASKS[0]
    return rows


def small_sign(a, j, r=R, b=B):
    """Jacobi(a, N_j) for positive a by signed reciprocity."""
    odd = a//(a & -a)
    u = pow(2, r, odd)
    return int(fmpz((1+u*j)**2 - (u*u << (2*b+1))).jacobi(odd))


def shifted_sign(x, sign, j, r=R, b=B):
    """Jacobi(x + sign*sqrt(2), N_j) from the short norm."""
    m = x*x-2
    m //= m & -m
    z = 1+pow(2, r, m)*(j+sign*(x << b))
    return int(fmpz(z).jacobi(m))


def companion_sign(i, j, r=R, b=B):
    """Jacobi(N_i, N_j) on distinct odd labels using at most 2b+1 bits."""
    assert (i-j) % 2 == 0 and i != j
    u, v = (i-j)//2, (i+j)//2
    m = (2 << (2*b))-u*u
    assert m > 0
    m //= m & -m
    second = int(fmpz(1+pow(2, r, m)*v).jacobi(m))
    return (-1 if u > 0 else 1)*small_sign(abs(u), j, r, b)*second


def companion_controls():
    count = 0
    for b in range(1, 6):
        q = 2 << (2*b)
        bound = isqrt(q)
        for r in (4, 6, 14):
            values = {j: (q << (2*r))-(1+(j << r))**2 for j in range(-bound | 1, bound+1, 2)}
            for i, numerator in values.items():
                for j, denominator in values.items():
                    if i != j:
                        assert companion_sign(i, j, r, b) == fmpz(numerator).jacobi(denominator)
                        count += 1
    assert count == 8088
    print("Direct companion signs", count)


def controls(seeds):
    for j, prime in ((-9, True), (-7, False)):
        r, b = 23, 3
        n = (1 << (2*r+2*b+1))-(1+(j << r))**2
        assert bool(fmpz(n).is_prime()) == prime
        s = (1+(j << r))*pow(2, -r-b, n) % n
        assert s*s % n == 2
        seen = Counter()
        for a in seeds:
            if a > LIMITS[1]:
                break
            seed_signs = [small_sign(a+i, j, r, b) for i in (-2, 2)]
            assert seed_signs == [fmpz(a+i).jacobi(n) for i in (-2, 2)]
            if seed_signs != [1, -1]:
                continue
            x = a
            pattern = []
            for _ in range(4):
                for sign in (-1, 1):
                    bit = shifted_sign(x, sign, j, r, b)
                    assert bit == fmpz(x+sign*s).jacobi(n) and bit
                    pattern.append(bit)
                x = x*x-2
            seen[tuple(pattern)] += 1
        assert len(seen) == 256
        print("Small control N, prime, qualified, patterns, minimum",
              n, prime, sum(seen.values()), len(seen), min(seen.values()))


def search(seeds, rows):
    for depth, limit in enumerate(LIMITS):
        for a in seeds:
            if a > limit:
                break
            x = a if depth == 0 else a*a-2
            for factor, _ in fmpz(x*x-2).factor():
                p = int(factor)
                if p <= 4*J:
                    continue
                for sign in (-1, 1):
                    j = (-pow(2, -R, p)-sign*(x << B)+J) % p-J
                    if retained(rows, j):
                        assert shifted_sign(x, sign, j) == 0
                        yield depth, a, j, p


def verify(rows):
    # Recheck primality by trial division, then substitute into N modulo p^2.
    trial = list(small_primes(isqrt(max(p for _, _, _, p in EXCLUSIONS))))
    qualified = []
    for depth, seed, j, p in EXCLUSIONS:
        assert retained(rows, j) and 4*J < p < 1 << 53
        assert all(p % q for q in trial if q*q <= p)
        modulus = p*p
        z = 1+pow(2, R, modulus)*j
        residue = (pow(2, 2*R+2*B+1, modulus)-z*z) % modulus
        assert residue and residue % p == 0
        s = z*pow(2, -R-B, p) % p
        x = seed
        for _ in range(depth):
            x = (x*x-2) % p
        assert x in (s, p-s) and s*s % p == 2
        if (small_sign(seed-2, j), small_sign(seed+2, j)) == (1, -1):
            qualified.append(seed)
            print("Qualified depth, pixel seed, column, row, j, p, remainder/p",
                  depth, seed, (LAST-seed) % WIDTH, (LAST-seed)//WIDTH, j, p, residue//p)
    assert len(qualified) == 7
    labels = np.array([j for _, _, j, _ in EXCLUSIONS])
    assert len(np.unique(labels)) == len(EXCLUSIONS)
    clear(rows, labels)
    count = 0
    for a, labels in remaining_labels():
        row = rows[RESIDUES.index(a)]
        first = -J+(J+a) % 12
        assert np.array_equal(labels, first+12*np.flatnonzero(np.unpackbits(row, bitorder="little")))
        count += len(labels)
    assert count == 12_266_645
    print("Remaining candidates, mask SHA-256", count, sha256(rows).hexdigest())


def main():
    rows = cross_mask()
    flags = pixels(range(3, LIMITS[0]+1, 2))
    seeds = [p for p, value in flags.items() if value]
    assert seeds == list(small_primes(LIMITS[0]))[1:]
    print("Seed counts", [sum(a <= limit for a in seeds) for limit in LIMITS])
    start = process_time()
    assert tuple(search(seeds, rows)) == EXCLUSIONS
    print("Search CPU seconds", round(process_time()-start, 3))
    verify(rows)
    companion_controls()
    controls(seeds)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    main()
    print("CPU seconds excluding Node", round(process_time()-start, 3))
