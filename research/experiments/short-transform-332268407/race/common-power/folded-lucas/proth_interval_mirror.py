"""Use one common ternary substitution and read indices from its unweighted coefficients."""
from fractions import Fraction
from itertools import combinations
from math import comb, prod
from random import Random
from time import process_time

from flint import fmpz, nmod_poly
import numpy as np

from proth_binary_interval import COUNT, LIMIT, offset
from proth_interval_archive import survivors
from proth_interval_nodes import interval

PRECISION = 28
Q = 3**PRECISION
DEPTH = 332_192_813
P = 2**159 + 299
U = 314159265358979323846264338327950288419716939937
TAG = 3**16


def seed_mod(p, u, modulus):
    """Reduce 1+3 floor(2^DEPTH U/P) without expanding its long numerator."""
    return (1 + 3*((pow(2, DEPTH, p*modulus)*u % (p*modulus))//p)) % modulus


def lucas(top, index):
    result = 1
    while index:
        top, a = divmod(top, 3)
        index, b = divmod(index, 3)
        if b > a:
            return 0
        result = result * comb(a, b) % 3
    return result


def invert(tag, y, t):
    residue = (-tag*y*pow(t+tag, -1, TAG) - 5) % TAG
    assert residue % 3 == 0
    return residue//3 * pow(2, -1, TAG//3) % (TAG//3)


def split_three(read, y, t):
    """Separate zero from three, then use a trit occurring just once as a selector."""
    for i in range(1, 16):
        place = 3**i
        total = read(place)
        twos = read(2*place)
        ones = (total - 2*twos) % 3
        if not (ones or twos):
            continue
        counts = (3-ones-twos, ones, twos)
        pick = 2 if twos == 1 else counts.index(1)
        tag = 1 + pick*place
        for k in range(1, 16):
            if k == i:
                continue
            low = 3**k
            if pick == 2:
                digit = read(low + 2*place)
            else:
                # Earlier columns are constant across all three, so sum to zero.
                other = counts.index(2)
                moment = 0 if low < place else read(low)
                mixed = read(low + place) - other*moment
                digit = mixed*(pick-other) % 3
            tag += digit*low
        return [invert(tag, y, t)]
    return []


def locate(read, y, t):
    """Recover both hits if there are two, or one of three, via ordinary coefficients."""
    count = read(0)
    if not count:
        return split_three(read, y, t)
    tags = [1] * count
    anchor = 0
    for i in range(1, 16):
        place = 3**i
        total = read(place)
        if count == 1:
            digits = [total]
        elif anchor:
            left, right = [(v // anchor) % 3 for v in tags]
            cross = read(place + anchor)
            first = (cross - right*total)*pow(left - right, -1, 3) % 3
            digits = [first, (total - first) % 3]
        else:
            twos = read(2*place)
            ones = (total - 2*twos) % 3
            assert ones + twos <= 2
            digits = [0]*(2 - ones - twos) + [1]*ones + [2]*twos
            if digits[0] != digits[1]:
                anchor = place
        tags = [a + place*d for a, d in zip(tags, digits)]
    return sorted(invert(a, y, t) for a in tags)


def seed_bound(value, live):
    """Bias of the short description versus uniform w in [0,2^DEPTH)."""
    population = (Fraction(2**160*1000, 160*694)
                  - Fraction(125506*2**159*1000, 100000*159*693))
    assert population > 3*10**45
    max_factors = (DEPTH+161)//159
    error = Fraction(115**2 * max_factors, 3*10**45) + Fraction(32, 2**159)
    assert error < Fraction(1, 10**35)
    assert (6*LIMIT << DEPTH) < value < (366_000_000 << DEPTH)
    mass = 0
    for start in range(0, COUNT, 1 << 16):
        labels = start + np.flatnonzero(live[start:start+(1 << 16)])
        mass += int(((1 << 60)//(6*labels+5) + 1).sum())
    assert Fraction(mass, 1 << 60) < Fraction(2485, 1000)
    ratio = 366_000_000 * Fraction(2485, 1000) + Fraction(COUNT, 2**256)
    for length in (28, 54):
        bound = ratio / 3**length + COUNT*(3+332_192_842)*error
        print("Shared multiplier, trits, batch false hit bound", length, float(bound))
        assert bound < (Fraction(398, 10**7) if length == 28 else Fraction(157, 10**19))


def triple_control():
    """Materialize the complete radix for a smaller four-candidate, three-prime batch."""
    y = 176_168_960
    ns = [1+y//offset(j) for j in range(4)]
    assert y == (5*11*17*23) << 13 and y % 3 == 2
    b = fmpz(3)**(y//2)
    modulus = Q*b
    phases = []
    for n in ns:
        # Compute -(B+1)/n mod Bq by a single exact division.
        r = int((b+1) % n)*pow(int(modulus % n), -1, n) % n
        value = ((r or n)*modulus - (b+1)) // n
        assert value*n + (b+1) == (r or n)*modulus
        phases.append((int(value//b), int(value % TAG)))
    calls = []
    def read(i):
        calls.append(i)
        return sum(lucas(low, i)*lucas(high, Q-1) for high, low in phases) % 3

    result = locate(read, y, 1)
    truth = [j for j, n in enumerate(ns) if fmpz(n).is_prime()]
    assert truth == [1, 2, 3] == [j for j, n in enumerate(ns) if pow(3, (n-1)//2, n) == n-1]
    assert truth == [j for j, (high, _) in enumerate(phases) if high == Q-1]
    assert result == [1] and len(calls) == 17
    print("Three-prime control, radix bits, selected label, prime, reads",
          b.bit_length(), result, ns[result[0]], len(calls))


def substitution_control():
    """Check the diagonal formula on a complete monomial basis by actual substitution."""
    x = nmod_poly([0, 1], 3)
    checked = 0
    for b, q in [(3, 3), (9, 3), (9, 9), (27, 9)]:
        j = (q-1)*b
        substitution = (1+x)**(b+1)-1
        value = nmod_poly([1], 3)
        for i in range(j+1):
            step, residue = divmod(j-i, b-1)
            # When q=B the infinite geometric factor would add the constant term.
            assert value[j] == int(residue == 0 and step < q)
            value = (value*substitution).truncate(j+1)
            checked += 1
    print("Polynomial substitution controls", checked)


def direct_controls():
    """Read unweighted coefficients of the literal composite series in scaled models."""
    cases = hits = primes = false = 0
    # Include both a complete two-prime batch and two-composite controls.
    for y, size in [(320, 1), (800, 1), (1280, 1), (7040, 2), (17600, 2), (28160, 2)]:
        k = y//2
        b = 3**k
        ns = [1+y//offset(j) for j in range(size)]
        assert y % 3 == 2 and all(y % offset(j) == 0 for j in range(size))
        truth = [j for j, n in enumerate(ns) if fmpz(n).is_prime()]
        assert truth == [j for j, n in enumerate(ns) if pow(3, (n-1)//2, n) == n-1]
        for digits in (2, 9):
            q = 3**digits
            modulus = b*q
            index = (q-1)*b
            inverses = [pow(n, -1, modulus) for n in ns]
            for t in range(1, min(min(ns), 150), 3):
                exponents = [(-t*r) % modulus for r in inverses]
                composed = [(b+1)*v % modulus for v in exponents]
                # In the first controls sum the whole diagonal directly.
                if digits == 2:
                    for v, a in zip(exponents, composed):
                        diagonal = sum(lucas(v % q, i) * lucas(v//b, q-1-i) for i in range(q))
                        assert diagonal % 3 == lucas(a//b, q-1)
                matches = [j for j, a in enumerate(composed) if a//b == q-1]
                expected = []
                for j, n in enumerate(ns):
                    h = t * pow(3, -k, n) % n
                    assert (h == n-t) == (j in truth)
                    if (h + t - n) % q == 0:
                        expected.append(j)
                assert matches == expected and set(truth) <= set(matches)
                if digits == 9:
                    assert truth == matches
                # Lucas on the ordinary index J+i, J=(q-1)B. Avoid storing J digits.
                def coefficient(i):
                    return sum(lucas(a//b, q-1)*lucas(a % TAG, i) for a in composed) % 3

                assert locate(coefficient, y, t) == matches
                cases += len(ns)
                hits += len(matches)
                primes += len(truth)
                false += len(matches) - len(truth)
    print("Direct labels, primes, hits, false", cases, primes, hits, false)


def fraction_digits(y, t, labels):
    """Four base-3^14 digits of -T A/(Y+A), using signed 64-bit arithmetic."""
    base = 3**14
    a = labels*6 + 5
    d = [y % base + a] + [(y//base**i) % base for i in range(1, 4)]
    # Invert d[0]=1 mod 3. Each Newton step doubles precision.
    inv = np.ones_like(a)
    for _ in range(4):
        inv = inv*(2 - inv*d[0] % base) % base
    assert np.all(inv*d[0] % base == 1)
    carry = 0
    words = []
    for i in range(4):
        lead = carry - ((t//base**i) % base)*a
        for k in range(i):
            lead -= d[i-k]*words[k]
        digit = (lead % base)*inv % base
        carry = (lead - d[0]*digit) // base
        words.append(digit)
    return words[0] + base*words[1], words[2] + base*words[3]


def early(y, t, live):
    """Measure the first 28+28 trits of the full surviving progression."""
    started = process_time()
    counts = np.zeros(PRECISION + 1, dtype=np.int64)
    matched = []
    # Each trit a allows a+1 nonzero binomial indices.
    weights = np.array([prod(1 + (n//3**k) % 3 for k in range(7)) for n in range(3**7)])
    maximum = 0
    rows = []
    for start in range(0, COUNT, 1 << 16):
        j = start + np.flatnonzero(live[start:start+(1 << 16)])
        lo, hi = fraction_digits(y, t, j)
        population = np.ones_like(lo)
        for k in range(4):
            population *= weights[(lo//3**(7*k)) % 3**7]
        biggest = int(population.max())
        if biggest > maximum:
            maximum = biggest
            rows.clear()
        if biggest == maximum:
            rows.extend((int(j[i]), int(lo[i])) for i in np.flatnonzero(population == maximum))
        for i in (0, len(j)-1):
            a = offset(int(j[i]))
            assert int(lo[i]) + Q*int(hi[i]) == -t*a*pow(y+a, -1, Q**2) % Q**2
        diff = (lo + hi + 1) % Q
        for i in range(10):
            counts[i] += len(diff)
            keep = diff % 3 == 0
            diff, j, lo = diff[keep]//3, j[keep], lo[keep]
        matched.extend(zip(j.tolist(), lo.tolist(), diff.tolist()))
    for i in range(10, PRECISION + 1):
        tags = [(j, low % TAG) for j, low, tail in matched if tail % 3**(i-10) == 0]
        counts[i] = len(tags)
        if len(tags) in (1, 2, 3):
            calls = []
            def coefficient(k):
                calls.append(k)
                return sum(lucas(word, k) for _, word in tags) % 3

            decoded = locate(coefficient, y, t)
            assert len(calls) <= 44
            assert set(decoded) <= {j for j, _ in tags} and decoded
            print("Early depth, labels, decoded, reads", i, [j for j, _ in tags], decoded, len(calls))
    print("Full mask early passes by length", counts.tolist(), "CPU s", round(process_time()-started, 3))
    assert counts.tolist() == [7398429, 2468338, 822382, 274235, 91407, 30522, 10156,
                               3390, 1105, 379, 118, 39, 13, 4, 3] + [0]*14
    assert maximum == 669_462_604_992 and len(rows) == 3
    digits = []
    for j, word in rows:
        assert word == -t*offset(j)*pow(y+offset(j), -1, Q) % Q
        digits.append([(word//3**k) % 3 for k in range(PRECISION)])
    union = 0
    for size in range(1, len(rows)+1):
        for group in combinations(digits, size):
            common = prod(1+min(column) for column in zip(*group))
            union += (-1)**(size+1)*common
    assert union == 1_860_638_713_920
    print("Largest row supports, union, (index, word)", maximum, union, rows)


def decoder_checks(y, t, live):
    rng = Random(20261218)
    j = np.flatnonzero(live)
    groups = [[], [int(j[0])], [int(j[-1])], j[:2].tolist(), j[[0, -1]].tolist()]
    # Three labels with the same first 13 free trits exercise the longest search.
    step = 3**13
    first = int(np.flatnonzero(live[:-2*step] & live[step:-step] & live[2*step:])[0])
    groups.append([first, first + step, first + 2*step])
    groups += [j[rng.sample(range(len(j)), size)].tolist() for size in (2, 3) for _ in range(1000)]
    for labels in groups:
        tags = [-t*offset(i)*pow(y+offset(i), -1, TAG) % TAG for i in labels]
        indices = []
        def read(k):
            indices.append(k)
            return sum(lucas(v, k) for v in tags) % 3

        result = locate(read, y, t)
        assert len(indices) <= (44 if len(labels) == 3 else 31)
        if len(labels) == 3:
            assert len(result) == 1 and result[0] in labels
        else:
            assert result == sorted(labels)
    print("Synthetic decodes", len(groups))


def modeled_target():
    """Use the marginal and dependence bounds of proth_interval_budget.py."""
    count = 7_398_429
    upper = Fraction(137276, 10**12)
    four = comb(count, 4)*upper**4
    success = Fraction(6334, 10000) - four - Fraction(398, 10**7)
    assert success > Fraction(589, 1000)
    print("Conditional coverage with one proof, if coefficients available", float(success))
    print("Direct binary jump squares", count*332_192_840)


if __name__ == "__main__":
    substitution_control()
    direct_controls()
    triple_control()
    assert fmpz(P).is_prime() and 0 < U < P
    live = survivors()
    assert live.sum() == 7_398_429
    value = interval()[1]
    assert value.bit_length() == 332_192_842
    seed_bound(value, live)
    y = int(value % Q**2)
    t = seed_mod(P, U, Q**2)
    print("Y and T mod 3^56", y, t)
    decoder_checks(y, t, live)
    early(y, t, live)
    modeled_target()
