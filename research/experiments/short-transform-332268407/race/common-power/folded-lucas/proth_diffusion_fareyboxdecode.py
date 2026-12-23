"""Certified large gcds from one reduced lattice on a shared norm."""

from math import comb, gcd, prod
from random import Random
from time import process_time

from flint import ctx, fmpz, fmpz_mat, fmpz_poly

from proth_diffusion_fareyboxsign import (
    FIRST, SIZE, U, SAMPLES, collect, combine, parameters,
)


def certificate(c, m, size, dimension, power):
    """Return H with gcd(m,c+i)^power dividing H(i-radius) for every i."""
    assert m > 1 and size >= 2 and 1 <= power < dimension
    radius = size // 2
    center = (c+radius) % m
    scales = [radius**j for j in range(dimension)]
    rows = []
    for degree in range(dimension):
        k = min(degree, power)
        row = [0]*dimension
        for j in range(k+1):
            column = degree-k+j
            row[column] = scales[column]*comb(k, j)*center**(k-j)*m**(power-k)
        rows.append(row)
    basis = fmpz_mat(rows)
    reduced = basis.lll(gram="exact").tolist()
    shortest = min(reduced, key=lambda row: sum(map(abs, row)))
    assert all(x % y == 0 for x, y in zip(shortest, scales, strict=True))
    coeff = [int(x//y) for x, y in zip(shortest, scales, strict=True)]
    polynomial = fmpz_poly(coeff)
    # Check membership independently by Taylor expansion about -center.
    translated = polynomial(fmpz_poly([-center, 1]))
    for j in range(power):
        assert translated[j] % m**(power-j) == 0
    bound = int(sum(map(abs, shortest)))
    assert bound > 0
    return polynomial, bound


def recover(c, m, size, dimension, power):
    polynomial, bound = certificate(c, m, size, dimension, power)
    hits = []
    for x, _ in polynomial.roots():
        i = int(x)+size//2
        if 0 <= i < size:
            divisor = gcd(m, c+i)
            if divisor**power > bound:
                hits.append((i, divisor))
    return sorted(hits), bound, polynomial.degree()


def controls():
    rng = Random(2026121834)
    count = strong = weak = repeated = 0
    for case in range(384):
        size = rng.randrange(16, 512)
        p, q = rng.sample((101, 127, 139, 277, 883, 997, 1291, 8191), 2)
        m = p**rng.randrange(1, 8)*q**rng.randrange(1, 6)
        if case % 3:
            c = rng.randrange(m)
        else:
            c = rng.randrange(q)*(m//q)-rng.randrange(size)
        k = 1+case % 2
        found, bound, _ = recover(c, m, size, k+rng.randrange(1, 6), k)
        direct = [(i, gcd(m, c+i)) for i in range(size)]
        want = [(i, g) for i, g in direct if g**k > bound]
        assert want == found
        count += size
        strong += len(want)
        weak += sum(1 < g and g**k <= bound for _, g in direct)
        repeated += any(g % (p*p) == 0 or g % (q*q) == 0 for _, g in found)
    print("Control intervals, positions, above bound, below or equal, repeated groups",
          case+1, count, strong, weak, repeated)


def planted():
    """Choose proper divisors by dividing the quadratic integer by 1-sqrt(-58)."""
    u = 90
    samples, oracle = [], []
    for i in (52, 33554945, 66811062):
        s = (FIRST+6*i) << u
        assert s % 59 == 1
        a, b = (1-s)//59, (1+58*s)//59
        q = b*b+58*a*a
        assert 59*q == 1+58*s*s and fmpz(q).is_prime()
        samples.append((a, b))
        oracle.append((i, q))
    return samples, oracle


def noisy_products():
    """Carry unknown planted divisors through multiplication by an extra probe."""
    rng = Random(2026121835)
    u = 90
    samples, oracle = planted()
    a, b = combine(samples)
    _, _, m0 = parameters(a, b, u, FIRST)
    for bits in (16, 40, 56, 64, 72, 96):
        found_count = wider = protected = additive = covered = whole = 0
        trials = 32
        begin = process_time()
        for _ in range(trials):
            while True:
                v, w = rng.getrandbits(bits), rng.getrandbits(bits) | 1
                r = 58*v*v+w*w
                if gcd(v, w) == gcd(r, 29*m0) == 1:
                    break
            mixed = combine([(a, b), (v, w)])
            _, c, m = parameters(*mixed, u, FIRST)
            assert m == r*m0 and m < 1 << 874
            found, bound, _ = recover(c, m, SIZE, 4, 1)
            improved, new_bound, _ = recover(c, m, SIZE, 8, 1)
            assert new_bound < 1 << 203
            explicit = r*prod(SIZE//2+abs(i-SIZE//2) for i, _ in oracle)
            for i, q in oracle:
                assert (c+i) % q == 0
                protected += 1
                covered += 8*explicit < q
                found_count += any(j == i and g % q == 0 for j, g in found)
                shift = (FIRST+6*i) << u
                direct = gcd(mixed[0]+mixed[1]*shift, 59*q)
                assert direct in (q, 59*q)
                whole += direct == 59*q
                wider += (i, direct) in improved
                assert q <= new_bound or (i, gcd(c+i, m)) in improved
                assert q <= bound or (i, gcd(c+i, m)) in found
                # Additive control. Every nonzero primitive noise
                # pair with norm smaller than q destroys the old congruence.
                assert r < q
                additive += (a+v+(b+w)*shift) % q == 0
            # Only rational prime factors of r can give extra positions.
            for j, g in found+improved:
                assert gcd(m, c+j) == g and (j in dict(oracle) or r % g == 0)
        print("Noise bits, preserved, 8x certificate, d4, d8, whole, additive, CPU",
              bits, protected, covered, found_count, wider, whole, additive, process_time()-begin)
        assert additive == 0 and found_count >= covered
        assert wider == protected


def benchmark():
    start = process_time()
    samples, oracle = planted()
    print("Generating planted probes and checking primes CPU", process_time()-start)
    for u, pairs, dim in [(90, samples, 8), (U, SAMPLES, 4)]:
        a, b = combine(pairs)
        _, c, m = parameters(a, b, u, FIRST)
        print("Exponent, modulus bits", u, m.bit_length())
        begin = process_time()
        _, all_hits, _ = collect(a, b, u, FIRST, SIZE, 16384)
        print("Product scan CPU and all hits", process_time()-begin, len(all_hits))
        if u == 90:
            assert m == prod(p for i, p in oracle)
            assert all_hits == oracle
        else:
            assert len(all_hits) == 12
        for k, d in [(1, dim), (2, 2*dim)]:
            begin = process_time()
            _, c, m = parameters(a, b, u, FIRST)
            found, bound, degree = recover(c, m, SIZE, d, k)
            elapsed = process_time()-begin
            cutoff = int(fmpz(bound).root(k))
            assert cutoff**k <= bound < (cutoff+1)**k
            assert found == [(i, g) for i, g in all_hits if g > cutoff]
            print("Power, dimension, degree, cutoff bits, hits, CPU",
                  k, d, degree, cutoff.bit_length(),
                  [(i, g.bit_length()) for i, g in found], elapsed)
    for a, b in sorted(set(SAMPLES)):
        _, c, m = parameters(a, b, U, FIRST)
        assert fmpz(m).is_prime()
        hits, bound, _ = recover(c, m, SIZE, 2, 1)
        direct = list(range(-c % m, SIZE, m))
        assert [i for i, g in hits] == (direct if m > bound else [])
        print("Single norm, direct count, certified count", m, len(direct), len(hits))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    controls()
    benchmark()
    noisy_products()
    print("Internal CPU", process_time()-start)
