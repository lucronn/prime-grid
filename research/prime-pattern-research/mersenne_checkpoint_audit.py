"""Prime-preserving negative screen using frozen, uncompressed Mersenne proof points."""

from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from itertools import pairwise, product
from math import gcd, prod
from random import Random
from secrets import token_bytes

from mersenne_proof_power import lucas_lehmer, proof_points


BITS = 22
ROWS = 3
BENCHMARK = 389_151_821


def prime_powers(bits):
    """Pairwise coprime factors of lcm(1,...,2^bits)."""
    size = 1 << bits
    composite = bytearray(size+1)
    for prime in range(2, size+1):
        if composite[prime]:
            continue
        power = prime
        while power <= size//prime:
            power *= prime
        yield power
        if prime*prime <= size:
            composite[prime*prime::prime] = bytes([1])*(size//prime-prime+1)


@lru_cache(maxsize=32)
def gate_exponent(p, bits=BITS):
    # The factors are coprime. Avoid modular powering with a multi-megabit LCM.
    return prod(gcd(q, pow(2, p, q)-2) for q in prime_powers(min(bits, p)))


def gaps(p, power):
    return tuple(y-x for x, y in pairwise([0]+proof_points(p, power)))


def compare(samples, lengths, weights, modulus):
    """Evaluate all rows in one point pass. Share powers of each X across rows."""
    count = len(lengths)
    shortest = min(lengths)
    if len(samples) != count+1 or shortest < 1 or not weights:
        raise ValueError("incomplete checkpoint schedule")
    if any(len(row) != count or min(row) < 1 for row in weights):
        raise ValueError("wrong challenge dimensions or sign")
    left = [1]*len(weights)
    right = [1]*len(weights)
    for i, value in enumerate(samples):
        ends = [row[i-1] if i else 0 for row in weights]
        starts = [row[i] << (lengths[i]-shortest) if i < count else 0 for row in weights]
        bits = max(max(ends), max(starts)).bit_length()
        for j in range(bits):
            for k in range(len(weights)):
                if ends[k] & (1 << j):
                    left[k] = left[k]*value % modulus
                if starts[k] & (1 << j):
                    right[k] = right[k]*value % modulus
            if j+1 < bits:
                value = value*value % modulus
    return tuple((a, pow(b, 1 << shortest, modulus)) for a, b in zip(left, right, strict=True))


def challenge_rows(count):
    # Positive consecutive multipliers catch every isolated error beyond the gate.
    size = (BITS+7)//8
    rows = []
    for _ in range(ROWS):
        source = token_bytes(size*count)
        rows.append(tuple(1+int.from_bytes(source[i:i+size], "big") % (1 << BITS)
                          for i in range(0, len(source), size)))
    return rows


def negative(p, power, points):
    """True permits a provisional negative. False always routes to trusted work.

    CPU reference, with Python integers for all residues. Supply canonical raw
    residues at exactly proof_points(p,power), excluding the trusted seed.
    """
    if p < 5 or p % 2 == 0:
        raise ValueError("expected an odd exponent of at least 5")
    lengths = gaps(p, power)
    modulus = (1 << p)-1
    samples = (3, *points)
    if len(samples) != len(lengths)+1 or any(type(x) is not int or not 0 < x < modulus
                                            for x in samples):
        return False
    gate = gate_exponent(p)
    if pow(samples[-1], gate, modulus) == pow(9, gate, modulus):
        return False
    # Draw only after freezing the entire tuple. Do not retry failed tests
    # with new draws. An exception must also go to trusted work.
    checks = compare(samples, lengths, challenge_rows(len(lengths)), modulus)
    return all(a == b for a, b in checks)


def controls():
    """Exhaust errors on small prime moduli and check exact rejection counts."""
    from math import lcm

    for bits in range(1, 11):
        multiple = lcm(*range(1, (1 << bits)+1))
        assert prod(prime_powers(bits)) == multiple
        for p in (5, 7, 11, 31, 521):
            assert gate_exponent(p, bits) == gcd(multiple, (1 << p)-2)
    for p, lengths in ((5, (1, 2, 2)), (7, (4, 3))):
        modulus = (1 << p)-1
        gate = gate_exponent(p, 2)
        assert sum(lengths) == p and lucas_lehmer(p) == 0
        stats = Counter()
        tests = tuple(product(range(1, 5), repeat=len(lengths)))
        for points in product(range(1, modulus), repeat=len(lengths)):
            samples = (3, *points)
            if pow(points[-1], gate, modulus) == pow(9, gate, modulus):
                stats["routed"] += 1
                continue
            errors = [y*pow(x, -(1 << gap), modulus) % modulus
                      for x, y, gap in zip(samples[:-1], points, lengths, strict=True)]
            # Distribution of the product, independent of the batched formula.
            distribution = Counter({1: 1})
            for error in errors:
                updated = Counter()
                for x, multiplicity in distribution.items():
                    for a in range(1, 5):
                        updated[x*pow(error, a, modulus) % modulus] += multiplicity
                distribution = updated
            passing = distribution[1]
            assert 4*passing <= len(tests)
            if sum(x != 1 for x in errors) == 1:
                assert passing == 0
            stats["passing rows"] += passing
            stats["tested"] += 1
            stats["sharp"] += 4*passing == len(tests)
            stats["multiple errors"] += sum(x != 1 for x in errors) > 1
            if stats["tested"] % 127 == 1:
                actual = compare(samples, lengths, tests, modulus)
                for (left, right), row in zip(actual, tests, strict=True):
                    expected = prod(pow(e, a, modulus) for e, a in zip(errors, row, strict=True))
                    assert left == expected*right % modulus
                stats["direct rows"] += len(tests)
        assert stats["sharp"] and stats["multiple errors"]
        print("exhaustive", p, "G", gate, dict(stats))

    # Without the small-order gate an erroneous final sign alone survives
    # half the possible per-row coefficients, including many nonzero ones.
    m = 127
    wrong = (3, pow(3, 16, m), m-9)
    cases = compare(wrong, (4, 3), tuple(product(range(1, 5), repeat=2)), m)
    assert sum(a == b for a, b in cases) == 8
    assert pow(wrong[-1], gate_exponent(7, 2), m) == pow(9, gate_exponent(7, 2), m)
    print("gate removal control: 8 of 16 rows accept the wrong sign")


def exact_controls():
    """Check actual small Mersenne trajectories, including safe fallback cases."""
    results = Counter()
    for p in (5, 7, 13, 17, 19, 31, 61, 89, 127, 521, 11, 23, 29, 37, 67, 101, 137):
        power = max(1, min(5, p.bit_length()-3))
        modulus = (1 << p)-1
        lengths = gaps(p, power)
        x = 3
        points = []
        for length in lengths:
            x = pow(x, 1 << length, modulus)
            points.append(x)
        assert x == pow(3, 1 << p, modulus)
        if lucas_lehmer(p) == 0:
            assert x == 9 and not negative(p, power, points)
            results["primes routed"] += 1
            points[-1] = modulus-9
            assert not negative(p, power, points)
            results["sign errors routed"] += 1
        elif negative(p, power, points):
            results["clean negatives"] += 1
        else:
            results["composite fallbacks"] += 1
        for bad in (0, -1, modulus, modulus+9, None):
            assert not negative(p, power, [bad, *points[1:]])
        assert not negative(p, power, points[:-1])
        results["invalid inputs routed"] += 6
    print("true trajectories", dict(results))


def geometry():
    """Use actual proof schedules on a small field with a separate direct oracle."""
    rng = Random(20261220)
    modulus = 1_000_003
    for p in (332268407, 371326717, BENCHMARK, 408944629):
        lengths = gaps(p, 10)
        assert len(lengths) == 1024 and sum(lengths) == p
        powers = [pow(2, length, modulus-1) for length in lengths]
        rows = tuple(tuple(1+rng.getrandbits(BITS) for _ in lengths) for _ in range(ROWS))
        results = []
        for stride in (0, 1024, 31, 1):
            samples = [3]
            errors = []
            for i, exponent in enumerate(powers, start=1):
                error = rng.randrange(2, modulus) if stride and i % stride == 0 else 1
                errors.append(error)
                samples.append(pow(samples[-1], exponent, modulus)*error % modulus)
            checks = compare(samples, lengths, rows, modulus)
            for row, (a, b) in zip(rows, checks, strict=True):
                expected = 1
                for e, w in zip(errors, row, strict=True):
                    expected = expected*pow(e, w, modulus) % modulus
                assert a == expected*b % modulus
            results.append(sum(a == b for a, b in checks))
        assert results == [ROWS, 0, 0, 0]
        print("schedule", p, min(lengths), max(lengths), "gate bits", gate_exponent(p).bit_length(),
              "passing rows for 0,1,33,1024 errors", results)


def proof_controls():
    """Independently verify the same captured points as the published v2 controls."""
    from pathlib import Path
    import sys
    from tempfile import TemporaryDirectory

    import gmpy2 as g
    from mersenne_proof_power import NATIVE_PROOFS, captured_points, proof_from_points

    sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "eff-prime-search"))
    from verify_prp_proof import verify

    with TemporaryDirectory() as tmp:
        for p, references in NATIVE_PROOFS.items():
            saved = captured_points(p, 10)
            modulus = (g.mpz(1) << p)-1
            gate = gate_exponent(p)
            fallback = pow(saved[p], gate, modulus) == pow(9, gate, modulus)
            for power, expected in references.items():
                path = Path(tmp)/f"{p}-{power}.proof"
                path.write_bytes(proof_from_points(p, power, saved))
                result = verify(path, p)
                assert result["proof_verified"] and result["sha256"] == expected
                assert fallback == result["base3_fermat_test_passed"] == (p == 9689)
                samples = (g.mpz(3), *(saved[t] for t in proof_points(p, power)))
                lengths = gaps(p, power)
                rows = challenge_rows(len(lengths))
                checks = compare(samples, lengths, rows, modulus)
                assert all(a == b for a, b in checks)
                print("native digest, independent proof and all rows PASS", p, power,
                      "terminal routed", fallback)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("checks require assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--proofs", action="store_true", help="also replay the native v2 controls")
    args = parser.parse_args()
    controls()
    exact_controls()
    geometry()
    if args.proofs:
        proof_controls()
