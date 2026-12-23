"""Scaled whole-block class controls and direct primitive square-pair comparisons."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt, prod
from time import process_time

from flint import fmpz

from quadratic_class_product import factor, norm_cases
from quadratic_theta_block import theta


def scaled_counts(d, norms):
    """Odd tags coprime to A, Z and the slopes, on the horizontal shell."""
    tag_primes = {p for p, _ in factor(d)}
    assert tag_primes and d % 2
    if any(p % 8 in (5, 7) for p in tag_primes) or d % 8 != 1:
        return [0]*len(norms)
    counts = []
    for n in norms:
        value = 1 << (len(tag_primes)-1)
        for p, e in factor(n):
            if p % 8 == 7 and e % 2:
                value = 0
            if p % 8 == 1 and p not in tag_primes:
                value *= e+1
        counts.append(value)
    return counts


def literal_rows(a, spacing, slots, d):
    """No prime factors of the tag are used in this row enumeration."""
    target = d*a
    level = d*spacing//2
    odd = level//(level & -level)
    output = [0]*len(slots)
    pairs = {}
    for x in range(1, isqrt(target)+1, 2):
        radius = isqrt(target-x*x)//2*2
        for y in range(-radius, radius+1, 2):
            pairs.setdefault(x*x+y*y, []).append((x, y))
    for b in range(1, target//2+1, 4):
        first = target-2*b
        for x, y in pairs.get(first, ()):
            for u, v in pairs.get(b, ()):
                dot = x*u+y*v
                det = y*u-x*v
                if (det-level*dot) % (4*level):
                    continue
                # A shared line through two zero rows at p requires extra p in det.
                content = gcd(x, y, u, v, odd)
                if det % (odd*content):
                    continue
                assert content == 1
                if gcd(first, b, odd) != 1:
                    continue  # Isotropic line at some prime.
                index = abs(det)//level
                assert index in slots and gcd(first, d) == gcd(b, d) == 1
                output[index//2] += 1
    return output


def square_counts(a, spacing, slots, d):
    counts = []
    for s in slots:
        units = [u for x, u in theta(d*d*(a*a-2*(spacing*s)**2)) if gcd(x, d) == 1]
        assert all((u % 2 == 1) == (d % 8 == 1) for u in units)
        counts.append(sum(u % 2 for u in units))
    return counts


def singleton_checks(records, norms, expected, counts):
    """Compare indexed witness recovery and a second pass in stream order."""
    index = [None]*len(norms)
    for position, (j, _, _) in enumerate(records):
        index[j] = position if index[j] is None else -1
    singles = {j: pos for j, pos in enumerate(index) if pos is not None and pos >= 0}
    recovered = set()
    for j, pos in singles.items():
        label, x, u = records[pos]
        assert label == j
        if gcd(x, norms[j]) == 1:
            recovered.add(j)
        else:
            content = gcd(x, u)
            assert content > 1 and all(p % 8 == 7 for p, _ in factor(content))
            assert fmpz(norms[j]//content**2).is_prime()
    assert recovered == expected
    counts["order checks"] += 1
    counts["indexed reads for all"] += len(singles)
    for j, x, u in records:
        counts["replayed records"] += 1
        if j in singles:
            counts["discovery gcds"] += 1
            if gcd(x, u) == 1:
                assert j in expected
                break
    else:
        assert not expected


def smaller_controls():
    counts = Counter()
    for a, spacing, slots in norm_cases():
        norms = [a*a-2*(spacing*s)**2 for s in slots]
        records = []
        primes = set()
        for j, n in enumerate(norms):
            reps = theta(n)
            records.extend((j, x, u) for x, u in reps)
            primitive = sum(gcd(x, u) == 1 for x, u in reps)
            prime = bool(fmpz(n).is_prime())
            if prime:
                primes.add(j)
            counts["original labels"] += 1
            counts["primes"] += prime
            counts["singletons"] += len(reps) == 1
            counts["all gcds"] += len(reps)
            counts["ordinary false"] += (len(reps) % 2) and not prime
            counts["primitive false"] += (primitive % 2) and not prime
            assert bool(primitive % 2) == (len(factor(n)) == 1 and factor(n)[0][0] % 8 == 1)
            assert bool(primitive % 2) == prime
        saturated = [0]*len(norms)
        for j, _, _ in records:
            saturated[j] = min(2, saturated[j]+1)
        assert all(saturated[j] == 1 for j in primes)
        if 1 in saturated:
            first = saturated.index(1)
            counts["first proofs"] += 1
            counts["first composite"] += first not in primes
            counts["lost blocks"] += first not in primes and bool(primes)
        records.sort(key=lambda row: row[1:])
        singleton_checks(records, norms, primes, counts)
        singleton_checks(records[::-1], norms, primes, counts)
        if a > 511:
            continue
        if a <= 127:
            for d in (3, 5, 7, 9, 11, 17, 25, 33, 41, 49, 81, 289):
                if d*a > 4095 or gcd(d, a*spacing*prod(slots)) != 1:
                    continue
                expected = scaled_counts(d, norms)
                assert literal_rows(a, spacing, slots, d) == expected
                assert square_counts(a, spacing, slots, d) == expected
                counts["fixed tags"] += 1
                counts["fixed label counts"] += len(slots)
                counts["fixed nonempty"] += sum(value > 0 for value in expected)
                counts["fixed odd"] += sum(value % 2 for value in expected)
                counts["fixed tags", d] += 1
        if any(p <= slots[-1] for n in norms for p, _ in factor(n)):
            continue
        counts["accepted blocks"] += 1
        for index, d in enumerate(norms):
            predicted = scaled_counts(d, norms)
            reps = theta(d)
            primitive = [(x, u) for x, u in reps if gcd(x, u) == 1]
            assert predicted[index] == len(primitive)
            assert all(value % 2 == 0 for j, value in enumerate(predicted) if j != index)
            assert sum(predicted) % 2 == len(primitive) % 2
            counts["single tags"] += 1
            counts["odd tags"] += sum(predicted) % 2
            counts["prime tags"] += int(fmpz(d).is_prime())
            assert sum(predicted) % 2 == int(fmpz(d).is_prime())
            counts["background nonzero"] += sum(value != 0 for j, value in enumerate(predicted) if j != index)
            for x, u in primitive:
                real = x*(x*x-24*u*u)
                imag = u*(3*x*x-8*u*u)
                assert real*real+8*imag*imag == d**3 and gcd(real, imag) == 1
                counts["primitive cubes"] += 1
            if d*a <= 32767:
                assert literal_rows(a, spacing, slots, d) == predicted
                assert square_counts(a, spacing, slots, d) == predicted
                counts["direct single tags"] += 1
                counts["direct single odd"] += sum(predicted) % 2
        for first, second in combinations(norms, 2):
            assert gcd(first, second) == 1
            predicted = scaled_counts(first*second, norms)
            assert all(value % 2 == 0 for value in predicted)
            counts["double tags"] += 1
            counts["double nonempty"] += any(predicted)
    assert counts["original labels"] == 526
    print("Scaled counts", dict(counts))


def power_controls():
    # Generate small coprime pairs directly, including examples outside the screened blocks.
    counts = Counter()
    hits = []
    for a in range(7, 2048, 8):
        for z in range(16, isqrt((a*a-1)//2)+1, 16):
            if gcd(a, z) != 1:
                continue
            n = a*a-2*z*z
            factors = factor(n)
            if len(factors) != 1 or factors[0][1] == 1:
                continue
            p, e = factors[0]
            assert e % 2 and p % 8 == 1
            reps = theta(n)
            primitive = [(x, u) for x, u in reps if gcd(x, u) == 1]
            assert len(primitive) == 1
            counts["higher powers"] += 1
            if len(hits) < 4:
                hits.append((a, z, p, e, primitive))
    for a in range(7, 128, 8):
        for b in range(16, isqrt((a*a-1)//2)+1, 16):
            p = a*a-2*b*b
            if p >= 257 or not fmpz(p).is_prime():
                continue
            large = a*(a*a+6*b*b)
            spacing = b*(3*a*a+2*b*b)
            assert large % 8 == 7 and spacing % 16 == 0 and gcd(large, spacing) == 1
            assert large*large-2*spacing*spacing == p**3
            primitive = [(x, u) for x, u in theta(p**3) if gcd(x, u) == 1]
            assert len(primitive) == 1
            trailing = (p**3-1) & -(p**3-1)
            assert trailing == ((p-1) & -(p-1)) and p**3 > trailing**3
            counts["planted cubes"] += 1
            hits.append((large, spacing, p, 3, primitive))
    assert any(w[:3] == (47_495, 33_584, 17) for w in hits)
    print("Power controls", dict(counts), hits)


def prices():
    n = 166_096_422
    m = 2*n//3+2
    assert 3*(m+1) > 2*n
    slots = 13_332_059
    seconds = 233.276105*86400
    # Retain the previous sieve and CRT bounds, restricting w to one progression.
    bound = 2**25
    mass = Fraction(2, bound**2-1)+Fraction(1, 4*(bound-1))
    conditioning = Fraction(5, 4)/(1-Fraction(1, 2**100))
    omitted = Fraction(bound, bound-1)**8
    survival = Fraction(693828, 10**9)
    small = slots*conditioning*(omitted*survival+Fraction(1, 2**89))*mass/(1-mass)
    middle = 21*slots*(Fraction(5, 2**96)+Fraction(1, 2**150))
    false_bound = Fraction(8615, 10**8)
    assert small+middle+Fraction(1, 2**150) < false_bound
    print("Small singleton bound", float(small))
    expected = slots*Fraction(100004, 100000)*(1+Fraction(1, 2**80))/Fraction(6875931, 100)+false_bound
    assert expected < 194
    print("Expected singleton upper bound, packed index bytes", float(expected), (28*slots+7)//8)
    for cap in (153_000_000, 160_000_000, 2**28):
        chance = 47/80-1.00004*slots/cap-2**-100
        print("Cap, conditional full and first-only bounds, ms per record per pass",
              cap, chance, chance-false_bound, 1000*seconds/cap, 500*seconds/cap)
    print("Scaled Q and determinant lower log bounds", 3*n-28, 3*n-54)


if __name__ == "__main__":
    start = process_time()
    smaller_controls()
    checked = process_time()
    power_controls()
    print("Class and power comparison CPU", checked-start, process_time()-checked)
    prices()

