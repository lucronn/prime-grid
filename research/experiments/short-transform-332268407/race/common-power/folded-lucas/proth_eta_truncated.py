"""Direct and local checks of the staged binomial and logarithm filters."""

from fractions import Fraction
from hashlib import sha256
from math import comb, gcd, prod
from pathlib import Path
from random import Random
from struct import Struct

from proth_eta_gates import EXPONENT, N, depths


def probe(n, y, weight):
    # Reference evaluation only. Binomial recurrence is over the integers.
    value = 0
    c = 1
    power = 1
    for i in range(1, y+1):
        c = c*(n+1-i)//i
        power = power*weight % n
        value = (value+c*power) % n
    return value


def local(n, y, p, e, weight):
    """One finite-field test given p. The screen itself receives no factors."""
    assert n % p**e == 0 and n % p**(e+1) and y < p*p
    first = n//(p**e)
    value = sum(comb(n//p-1, j-1)*pow(weight, j, p)*pow(j, -1, p)
                for j in range(1, y//p+1))
    return first*value % p


def log_sum(y, weight):
    return sum(Fraction(weight**i, i) for i in range(1, y+1))


def controls():
    counts = repeated = roots = 0
    for p in (3, 5, 7, 11, 13, 17, 19):
        for e in (1, 2, 3):
            n = p**e*23
            for y in sorted({p-1, p, p+1, 2*p, 3*p-1, p*p-1}):
                if y >= p*p:
                    continue
                misses = 0
                for weight in range(p):
                    residue = probe(n, y, weight)
                    assert residue % p**(e-1) == 0
                    assert residue//p**(e-1) % p == local(n, y, p, e, weight)
                    misses += residue % p**e == 0
                    counts += 1
                    repeated += e > 1
                if p > y:
                    assert misses == p
                else:
                    assert misses <= y//p
                    roots += misses
    assert [probe(49, 42, r) for r in range(7)] == [0, 28, 0, 35, 0, 28, 0]
    print("Local evaluations, repeated powers, polynomial roots", counts, repeated, roots)


def logarithm():
    checked = 0
    for y in (4, 7, 9, 12, 16, 24):
        for r in (-2, -1, 0, 1, 2, 5):
            f = log_sum(y, r)
            for n in (25, 49, 35, 125, 65, 77, 121, 175):
                t = n*n*f
                assert gcd(t.denominator, n) == 1
                lifted = -probe(n*n, y, -r) % (n*n)
                assert t.numerator*pow(t.denominator, -1, n*n) % (n*n) == lifted
                assert (lifted == 0) == (gcd(n, f.denominator) == 1)
                checked += 1
    print("Squared-modulus log checks", checked)


def centered():
    cases = 0
    for p in (5, 7, 11, 13, 17, 19):
        for e in (1, 2):
            n = p**e*23
            for x in range(1, (p*p+1)//2):
                qualifies = x % p == 0 or 2*(x % p) > p
                failures = 0
                for r in range(1, min(p, 6)):
                    upper = r*n+x
                    hit = comb(upper, 2*x) % (p**e) != 0
                    accidental = e == 1 and upper//(p*p) != (upper-2*x)//(p*p)
                    assert hit == (qualifies and not accidental)
                    failures += not hit
                    cases += 1
                if qualifies:
                    assert failures <= 2*x//p
                if 2*x < p:
                    assert not qualifies
    assert Fraction(1, 1 << 84) + (1-Fraction(2**14-1, 3*2**14))**137 < Fraction(1, 1 << 80)
    print("Centered single-coefficient comparisons", cases)


def batches():
    # Distinct odd prime powers, composites with different prime factors, and primes.
    labels = [5**3, 7*11, 13**2, 17*19, 23, 29*31, 37, 41**2, 43, 47, 53*59]
    stages = (8, 16, 32)
    rng = Random(237)
    counts = []
    for frozen in (False, True):
        current = labels.copy()
        for y in stages:
            n = prod(labels if frozen else current)
            # Identical inputs within a call. The product may retain prior labels.
            weights = [rng.randrange(y//2) for _ in range(15)]
            residues = [probe(n, y, r) for r in weights]
            survivors = [v for v in current if all(z % v == 0 for z in residues)]
            exact = [v for v in current if all(v % d for d in range(2, y+1))]
            assert survivors == exact
            current = survivors
            counts.append(len(current))
    print("Rebuilt and frozen batch survivor counts", counts)


def price():
    a = 31
    settings = []
    for b in depths():
        delta = 2*a-b
        assert delta > 0
        bits = min(a, b-a+80)
        gain = bits-(b-a)
        reps = (80+gain-1)//gain
        assert bits <= a and reps*gain >= 80
        settings.append((a, b, bits, reps))
        a = b
    words = [max(bits for _, _, bits, r in settings if r >= i)
             for i in range(1, max(r for _, _, _, r in settings)+1)]
    probes = sum(r for _, _, _, r in settings)
    assert probes == 511 and sum(r == 1 for _, _, _, r in settings) == 498
    for a, b, bits, reps in settings:
        # A single longer first word can also be reused without masking.
        first = Fraction(1, 1 << min(85, 2*a-b)) + Fraction(1, 1 << 81)
        assert first < Fraction(1, 1 << 80) or reps > 1
        assert first * Fraction(1, 1 << ((reps-1)*(bits-b+a))) <= Fraction(1, 1 << 80)
    risk = Fraction(N, 1 << 80)
    assert risk < Fraction(4354, 10**21)
    print("First five (a, b, bits, probes)", settings[:5])
    print("Stages, probes per path, seed words, bytes, error",
          len(settings), probes, words, (sum(words)+7)//8, float(risk))


def archived():
    # The 31-bit archive already verified primality and valuation of every factor.
    data = Path(__file__).with_name("proth_eta_band31.u32le").read_bytes()
    assert sha256(data).hexdigest() == "96fcf9418ff6b61d89be68f4c4ee4952b04f109f0fcd45c2ef1f5594bf83cabc"
    pair = Struct("<II")
    hits = 0
    values = sha256()
    weight = 104729
    y = 1 << 32
    for t, p in pair.iter_unpack(data):
        assert 2**30 < p < 2**31
        rem = (1+(2+3*t)*pow(2, EXPONENT, p*p)) % (p*p)
        unit, leftover = divmod(rem, p)
        assert not leftover and unit
        # Lucas with upper index n_t reduces the surviving terms to the second digit.
        v = sum(comb(unit, j)*weight**j for j in range(1, y//p+1)) % p
        assert v == local(rem, y, p, 1, weight)
        values.update(pair.pack(p, v))
        hits += v != 0
    assert hits == len(data)//8 == 178_659
    assert values.hexdigest() == "99cfc7c71d03a95c58f32a9bee8222926c5497ad1347925d1a492c4648da37eb"
    print("Predicted local rejections, factor records, digest", hits, len(data)//8, values.hexdigest())


if __name__ == "__main__":
    controls()
    logarithm()
    centered()
    batches()
    price()
    archived()
