"""Fourier, coding and size controls for finite-field power tables."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, gcd, prod, sqrt

import numpy as np

from jacobi import modular_rank
from overlap_check import factor
from probe import HI, LO, M, YEAR
from structure import primes_through


MODULI = (41, 65, 85, 221, 241)


def size_bounds():
    q_bits = 8_200_000
    first, last, loss = 310_000, 320_000, 740_000
    # Count signed sums, and large prime divisors per sum.
    assert 4*3*M < 2**13*last and last+1 < 2**19
    assert 2*M < 41*q_bits and q_bits < M
    assert 19+13*last+8-q_bits < -4_000_000
    assert 10*(1+M*HI) < 2**31
    assert 2*Q((loss//2-last)**2, loss) > 9740*HI
    alpha_bits = 32*200
    mask_bits = 1+last+loss+2+alpha_bits
    # The conditional Fourier multiplier is bounded by 2^mask_bits.
    assert mask_bits+22-q_bits//4 < -960_000-32
    assert 100_000*2**31 < 2**48
    assert 200_000*Q(22, 7)/LO < 907_000
    assert mask_bits+907_000+50-q_bits//4 < -76_000
    assert mask_bits+22-q_bits//4 < -31*31_000
    base = 480_000*(first-alpha_bits-2-19)
    per_prime = 50_000*(first-alpha_bits-2-47)
    assert 480_000 < 2**19 and base > 8*16*2**30 and per_prime > 15_170_000_000
    cuts = last-first+1
    for field in (3, 13, 37, 53):
        bits = max(base, field*per_prime)
        seconds = Q(bits*cuts, 8*320*10**9)
        years = seconds*4_972_340/(86400*YEAR)
        print("field, bits per dense state, cuts, write seconds, median write years",
              field, bits, cuts, float(seconds), float(years))


def character_controls():
    tested = 0
    for q in (5, 13, 17, 29, 41):
        g = next(x for x in range(2, q) if pow(x, (q-1)//2, q) == q-1)
        phases = {pow(g, j*(q-1)//4, q): 1j**j for j in range(4)}
        chi = np.array([0]+[phases[pow(x, (q-1)//4, q)] for x in range(1, q)])
        for h in (1, 2, 3):
            for shifts in combinations(range(4), h):
                for powers in product((1, 2, 3), repeat=h):
                    values = np.ones(q, dtype=complex)
                    for u, e in zip(shifts, powers):
                        values *= np.roll(chi, -u)**e
                    assert abs(values.sum()) <= (h-1)*sqrt(q)+1e-8
                    corr = [abs(np.vdot(values, np.roll(values, j))) for j in range(q)]
                    assert max(corr[1:]) <= (2*h-1)*sqrt(q)+1e-8
                    maximum = max(abs(np.fft.fft(values)))
                    assert maximum**2 <= sum(corr)+1e-8
                    assert maximum <= sqrt(2*h)*q**.75+1e-8
                    tested += 1
    print("character products", tested)


def code_check(rows):
    """Check all ternary linear combinations and the packing bound."""
    field = 3
    rank = modular_rank(rows.T, len(rows), field)
    coefficients = np.array(list(product(range(field), repeat=len(rows))))
    vectors = coefficients @ rows % field
    assert len({tuple(v) for v in vectors}) == field**rank
    weights = np.count_nonzero(coefficients, axis=1)
    dependencies = weights[(weights > 0) & ~np.any(vectors, axis=1)]
    distance = min(dependencies, default=len(rows)+1)
    k = (distance-1)//2
    sums = [tuple(rows[list(idx)].sum(axis=0) % field) for idx in combinations(range(len(rows)), k)]
    assert len(set(sums)) == comb(len(rows), k) <= field**rank


def test_pair(q, exponent, u, v, columns, mask_norm, p, counts):
    # The column class fixes a unit power at the cofactor for the anchor row.
    y = np.arange(q)
    powers = {pow(x, exponent, q) for x in range(1, q)}
    squares = {x*x % q for x in range(q)}
    first = np.isin((y+u) % q, list(powers))
    second = np.isin((y+v) % q, list(powers))
    isolated = first & ~np.isin((y+v) % q, list(squares))
    degree = gcd(exponent, q-1)
    mean = 1/(2*degree)
    error = max(abs(np.fft.fft(isolated-mean)))/q
    assert error <= sqrt(4)*q**(-.25)+2/q+1e-8
    cofactor = {pow(x, exponent, p) for x in range(1, p)} if p > 1 else {0}
    for a in set(columns % p):
        if (u+a) % p not in cofactor:
            continue
        selected = columns[columns % p == a] % q
        discrepancy = abs(isolated[selected].sum()-mean*len(selected))/len(columns)
        assert discrepancy <= mask_norm*error/p+1e-8
        counts["classes"] += 1
        counts["isolation"] += int(isolated[selected].any())
        if (v+a) % p not in cofactor:
            continue
        for field in (3, 13, 53):
            phase = np.exp(2j*np.pi/field)
            direct = phase**(first.astype(int)-second.astype(int))
            expanded = (1+(phase-1)*first)*(1+(phase.conjugate()-1)*second)
            independent = abs(1+(phase-1)/degree)**2
            assert abs(direct[selected].sum()-expanded[selected].sum()) < 1e-8
            assert independent <= 1-4/(degree*field**2)+1e-8
            spectral = max(abs(np.fft.fft(expanded-independent)))/q
            deviation = abs(direct[selected].sum()-independent*len(selected))/len(columns)
            assert deviation <= mask_norm*spectral/p+1e-8
            counts["phase pairs"] += 1


def cut_controls():
    counts = Counter()
    for n in MODULI:
        primes = [p for p, e in factor(n, primes_through(16))]
        assert prod(primes) == n
        q = primes[-1]
        width = n.bit_length()-1
        for exponent in (2, 4):
            fibers = Counter(pow(x, exponent, n) for x in range(n))
            local = [Counter(pow(x, exponent, p) for x in range(p)) for p in primes]
            for x in range(n):
                assert fibers[x] == prod(c[x % p] for p, c in zip(primes, local))
                counts["CRT entries"] += 1
            for i, j in combinations(range(width), 2):
                mask = 2**i+2**j
                rows = [0, 2**i, 2**j, mask]
                columns = np.array([x for x in range(2**width) if not x & mask])
                weights = np.bincount(columns, minlength=n)/len(columns)
                norm = sum(abs(np.fft.fft(weights)))
                for u, v in permutations(rows, 2):
                    if (u-v) % q:
                        test_pair(q, exponent, u, v, columns, norm, n//q, counts)
                matrix = np.array([[fibers[u+y] for y in columns] for u in rows])
                code_check(matrix % 3)
                code_check((matrix > 0).astype(int))
                counts["matrices"] += 2
    print("cut controls", dict(counts))


def transform(n, root, field, exponent, indicator):
    fibers = Counter(pow(x, exponent, n) for x in range(n))
    coeffs = np.array([int(y in fibers) if indicator else fibers[y] for y in range(n)])
    phases = np.array([pow(root, k, field) for k in range(n)])
    assert len(set(phases)) == n and n*n*field < 2**63
    indices = np.arange(n)
    return phases[np.outer(indices, indices) % n] @ coeffs % field


def spectral_checks():
    fields = primes_through(2**16)
    counts = Counter()
    for n in MODULI+(9, 27, 81, 125, 243, 405):
        parts = factor(n, fields)
        field = next(t for t in fields if (t-1) % n == 0)
        roots = (pow(x, (field-1)//n, field) for x in range(2, field))
        root = next(w for w in roots if all(pow(w, n//p, field) != 1 for p, _ in parts))
        for exponent, indicator in product((2, 4), (True, False)):
            direct = transform(n, root, field, exponent, indicator)
            combined = np.ones(n, dtype=np.int64)
            for p, e in parts:
                size = p**e
                local_root = pow(root, n//size, field)
                values = transform(size, local_root, field, exponent, indicator)
                slope = pow(n//size, -1, size)
                combined = combined*values[np.arange(n)*slope % size] % field
                units = [i for i in range(size) if i % p]
                assert any(values[units])
                if e == 1:
                    assert len(set(values[units])) >= 2
                elif e <= exponent:
                    assert all(values[units] == (1 if indicator else p**(e-1) % field))
                else:
                    reduced = p**(e-exponent)
                    reduced_root = pow(local_root, p**exponent, field)
                    small = transform(reduced, reduced_root, field, exponent, indicator)
                    scale = 1 if indicator else p**(exponent-1)
                    assert np.array_equal(values[units], scale*small[np.array(units) % reduced] % field)
                for a in units:
                    assert values[a] == values[a % p]
                for b in range(1, p):
                    assert np.array_equal(values[units], values[np.array(units)*pow(b, exponent, size) % size])
                counts["local unit frequencies"] += len(units)
            assert np.array_equal(direct, combined)
            counts["CRT frequencies"] += n
            for ell in (3, 13, 53):
                if gcd(ell, n) == 1:
                    assert np.array_equal(direct, direct[np.arange(n)*pow(ell, exponent, n) % n])
                    counts["frequency invariances"] += n
    print("Fourier tables", dict(counts))


def sparse_sums():
    for m in (6, 7, 9):
        d = 2**m
        primes = primes_through(d)
        sums = {abs(sum(sign*2**j for sign, j in zip(signs, bits)))
                for size in (1, 2) for bits in combinations(range(2*m), size)
                for signs in product((-1, 1), repeat=size)}
        inputs = [1+k*d for k in range(d//2+1, d, 2)]
        large = {p for value in sums for p, _ in factor(value, primes) if p > d//4}
        active = [n for n in inputs if any(n % q == 0 for q in large)]
        direct = [n for n in inputs if any(q > d//4 and any(u % q == 0 for u in sums)
                                          for q, _ in factor(n, primes))]
        assert active == direct
        upper = sum(Q(1, p)+Q(4, d) for p in large)
        assert len(active) <= len(inputs)*upper
        assert len(large)*(m-2) <= 2*m*len(sums)
        print("m, signed magnitudes, primes, inputs hit", m, len(sums), len(large), len(active))


if __name__ == "__main__":
    size_bounds()
    sparse_sums()
    character_controls()
    cut_controls()
    spectral_checks()
