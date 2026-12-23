"""Witness producers, sparse signed ratios and squaring-orbit controls."""

from math import comb
from time import process_time

from flint import ctx, fmpz, fmpz_mod_ctx, fmpz_mod_mat

from construction_short import fixed_point


S = 136_279_841
K = 195_912_967
TOTAL = S + K
MERSENNE = (17, 19, 31, 61, 89, 107, 127)


def orbit_limit(degree):
    return degree + (2 * degree**2 + degree) * (degree**2).bit_length()


def bounds():
    assert TOTAL == 332_192_808
    # P=2^S-1, so P-1+2^78 < 1.01 * 2^S.
    assert S > 86 and 100 * 2**78 < 2**86
    assert 5 * 99 > 4 * 101
    assert 4 * 34_069_960 < S <= 4 * 34_069_961
    assert orbit_limit(1759) < S <= orbit_limit(1760)
    assert 1759 < 2**11 and 12 + S // 2 < S - 1
    print("Producer, verifier, combined gate floors with up to 2^78 tests",
          K + 2, S - 78, TOTAL - 76)
    print("Orbit rational, general polynomial degree thresholds", (S - 1) // 4, 1759)
    print("Verifier projected seconds", S * 2_256_001 / TOTAL)


def producer_controls():
    checked = successful = 0
    for s, multiplier in ((3, 2), (3, 5), (3, 6), (5, 6), (5, 8)):
        p = 2**s - 1
        cofactor = (p + 1) * multiplier
        n = 1 + p * cofactor
        assert fmpz(n).is_prime()
        depth = (cofactor & -cofactor).bit_length() - 1
        for t in range(depth + 1):
            hits = 0
            for seed in range(n):
                candidate = pow(seed, 1 << t, n)
                fixed, idem = fixed_point(candidate, s, n)
                hits += fixed and not idem
            assert hits == (p - 1) << t
            successful += hits
            checked += n
    print("Uniform seed tests and hits", checked, successful)


def small_proth():
    for s in MERSENNE:
        p = 2**s - 1
        assert fmpz(p).is_prime()
        for gap in range(4, 13, 2):
            for v in range(5, 1 << min(gap, 10), 6):
                if v << gap >= p:
                    break
                n = 1 + (p * v << (s + gap))
                if fmpz(n).is_prime():
                    assert n % 24 == 17 and pow(3, (n - 1) // 2, n) == n - 1
                    yield s, n


def signed_powers(s, n):
    """Map each signed one- or two-bit class to its P-th power, up to sign."""
    p = 2**s - 1
    width = n.bit_length()
    step = pow(2, p, n)
    values = {}
    # Each two-bit positive magnitude is 2^a times (2^gap +/- 1).
    for gap in range(width):
        for sign in ((1,) if gap == 0 else (-1, 1)):
            base = 1 if gap == 0 else (1 << gap) + sign
            residue = pow(base, p, n)
            for _ in range(width - gap):
                # Orient the input so its P-th power has the smaller sign.
                if residue > n // 2:
                    representative, image = (-base) % n, n - residue
                else:
                    representative, image = base % n, residue
                if representative:
                    values[representative] = image
                base <<= 1
                residue = residue * step % n
    return values


def sparse_ratios(s, n):
    values = signed_powers(s, n)
    buckets = {}
    witness = None
    collisions = 0
    for a, value in values.items():
        count, first = buckets.get(value, (0, a))
        if count and witness is None:
            witness = a * pow(first, -1, n) % n
            fixed, idem = fixed_point(witness, s, n)
            assert fixed and not idem
        collisions += count
        buckets[value] = count + 1, first
    return len(values), collisions, witness


def sparse_controls(primes):
    positives = 0
    for s, multiplier in ((3, 2), (3, 5), (3, 6), (5, 6), (7, 5), (13, 5)):
        p = 2**s - 1
        n = 1 + p * (p + 1) * multiplier
        assert fmpz(n).is_prime()
        values = signed_powers(s, n)
        assert all(pow(a, p, n) == image for a, image in values.items())
        count, collisions, witness = sparse_ratios(s, n)
        assert count == len(values)
        if n <= 337:
            direct = sum(pow(a * pow(b, -1, n) % n, p, n) == 1
                         for a in values for b in values if a < b)
            assert collisions == direct
        positives += witness is not None
    assert positives == 6
    print("Small positive controls with sparse witnesses", positives, "of 6")
    classes = pairs = 0
    for s in MERSENNE:
        rows = [sparse_ratios(s, n) for depth, n in primes if depth == s]
        classes += sum(count for count, _, _ in rows)
        pairs += sum(comb(count, 2) for count, _, _ in rows)
        assert not any(hits or y is not None for _, hits, y in rows)
        print("s, primes, classes, class pairs, colliding pairs, primes with hits",
              s, len(rows), sum(count for count, _, _ in rows),
              sum(comb(count, 2) for count, _, _ in rows),
              sum(hits for _, hits, _ in rows), sum(y is not None for _, _, y in rows))
    assert (len(primes), classes, pairs) == (72, 1_495_199, 33_750_431_638)
    print("Total primes, classes, pairs", len(primes), classes, pairs)


def rank(monomials, points, jump, n):
    length = len(points)
    rows = []
    for i, x in enumerate(points):
        y = points[(i + jump) % length]
        rows.append([pow(x, a, n) * pow(y, b, n) % n for a, b in monomials])
    return fmpz_mod_mat(rows, fmpz_mod_ctx(n)).rank()


def orbit_controls(primes):
    rational = implicit = 0
    for s in MERSENNE:
        n = next(n for depth, n in primes if depth == s)
        cofactor = (n - 1) // (2**s - 1)
        witness = next(y for z in range(2, 100) if (y := pow(z, cofactor, n)) != 1)
        points = [witness]
        for _ in range(1, s):
            points.append(points[-1]**2 % n)
        assert len(set(points)) == s and points[-1]**2 % n == witness
        for jump in (1, 2, 3, 4, s // 2, s - 1):
            for d in (1, 2, 4, 8):
                if 4 * d >= s:
                    continue
                terms = [(a, b) for a in range(d + 1) for b in (0, 1)]
                deficient = rank(terms, points, jump, n) < len(terms)
                assert deficient == (2**jump <= d)
                rational += 1
            for d in (1, 2, 3):
                if orbit_limit(d) >= s:
                    continue
                terms = [(a, b) for a in range(d + 1) for b in range(d - a + 1)]
                deficient = rank(terms, points, jump, n) < len(terms)
                assert deficient == (2**min(jump, s - jump) <= d)
                implicit += 1
    print("Rational and implicit orbit rank tests", rational, implicit)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    bounds()
    producer_controls()
    sample = list(small_proth())
    sparse_controls(sample)
    orbit_controls(sample)
    print("CPU seconds", round(process_time() - start, 3))
