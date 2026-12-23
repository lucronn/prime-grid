"""Integer-size certificates and small exact collisions for absorption_moments.md."""

from fractions import Fraction as F
from itertools import combinations
from math import factorial, gcd, lcm

from cubic_orientation import crt
from structure import primes_through


POPULATION = 13_876_596
M = 332_192_807
SCALE = 166_096_400
FIELD = 67_108_879
MOD = 1 << 143


def weight(i):
    return 1+(sum(pow(i, j+1, FIELD) << (29*j) for j in range(4)) << 27)


def counts():
    assert FIELD > 2**26 and FIELD < 2**27
    assert POPULATION < 2**24
    assert 1+sum((FIELD-1) << (27+29*j) for j in range(4)) < MOD
    # Keep a common zero available when both answers must be positive.
    labels = POPULATION-2
    for width in (256, 4096, 1_048_576):
        bits = width+24
        assert SCALE-bits > 51_353 and M-SCALE > 1
        assert 2*SCALE < M
        used = 0
        degree = 0
        while used+167+bits*(degree+1) < width*labels:
            degree += 1
            used += 167+bits*degree
        spare = width*labels-used
        assert 0 < spare <= 167+bits*(degree+1)
        # On 0 <= R <= 2^odds, R*f is at most 2^-120.
        odds = SCALE-bits-120
        hidden = 120*(degree+1)-167
        print("width, matching degree, spare bits, odds log2, hidden bits",
              width, degree, spare, odds, hidden)
        if width == 4096:
            absolute = (SCALE-bits)*(degree+1)-168
            relative = absolute-51_353*(degree+1)
            print("indistinguishable rounded fractional bits, significant bits", absolute, relative)
    size_bits = POPULATION*(SCALE-143-2*24)
    print("lower bound on reduced denominator bits, decimal TB", size_bits,
          size_bits/(8*10**12))
    assert (POPULATION-1).bit_length() == 24


def shifts():
    # Positive and negative coefficient sets for a product of (1-X^a).
    frontier = [((), 1, 0)]
    while frontier:
        following = []
        for previous, pos, neg in frontier:
            start = previous[-1]+1 if previous else 1
            for a in range(start, 91-sum(previous)):
                if (pos & (neg << a)) or (neg & (pos << a)):
                    continue
                new_pos = (pos & ~(pos << a)) | ((neg << a) & ~neg)
                new_neg = (neg & ~(neg << a)) | ((pos << a) & ~pos)
                following.append((previous+(a,), new_pos, new_neg))
        best = frontier[0]
        frontier = sorted(following, key=lambda item: sum(item[0]))[:256]
    return best


def readout(total):
    assert total.denominator % 2 == 1
    return total.numerator*pow(total.denominator, -1, MOD) % MOD


def explicit():
    steps, pos, neg = shifts()
    assert len(steps) >= 6 and sum(steps) <= 90 and 90**4 < FIELD
    # Independently multiply using subset enumeration.
    poly = [0]*(sum(steps)+1)
    for k in range(len(steps)+1):
        for subset in combinations(steps, k):
            poly[sum(subset)] += (-1)**k
    assert all(v == ((pos >> i) & 1)-((neg >> i) & 1) for i, v in enumerate(poly))
    rows = [(weight(i), i, i+1) if sign > 0 else (weight(i), i+1, i)
            for i, sign in enumerate(poly) if sign]
    assert sum(w for w, a, b in rows if not a) == 1
    assert all(b for w, a, b in rows)
    degree = len(steps)-4
    for j in range(degree+2):
        gap = sum(w*(a**j-b**j) for w, a, b in rows)
        assert (gap == 0) == (j <= degree)
    # The reduced scale supports the same 143-bit readout at odd odds.
    scale = 1 << 192
    for odds in (1, 3, scale*MOD*256-1):
        first = sum(w*F(scale, scale+odds*a) for w, a, b in rows)
        second = sum(w*F(scale, scale+odds*b) for w, a, b in rows)
        assert readout(first) == 1 and readout(second) == 0
        if odds == 1:
            assert 0 < abs(first-second) < F(1, 2**(185*(degree+1)-167))
        if odds > scale:
            assert round(first) == 1 and round(second) == 0
    print("shift product, nonzero terms, matching positive moments", steps, len(rows), degree)
    print("first mismatch bit length", abs(gap).bit_length())


def denominator_checks():
    cases = 0
    for bits in (8, 16, 48, 96, 192):
        scale = 1 << bits
        total = F(0)
        common = 1
        weights = 1
        for j in range(32):
            odd = scale+2*j+1
            w = weight(j)
            total += F(w*scale, odd)
            common *= odd
            weights *= w
            assert total.denominator*weights*factorial(j)**2 >= common
            cases += 1
    print("denominator checks", cases)


def private_residue():
    # The exact first moment can sometimes recover individual residues.
    labels = range(32)
    slopes = [3073+6*i for i in labels]
    failures = [2*(i+1)**3 if i % 7 else 0 for i in labels]
    scaled = sum(F(weight(i)*failures[i], slopes[i]**2) for i in labels)
    checks = 0
    for p in primes_through(max(slopes)):
        owners = [i for i in labels if slopes[i] % p == 0]
        if len(owners) != 1:
            continue
        i = owners[0]
        if gcd(p, weight(i)) != 1:
            continue
        power = 1
        while slopes[i] % (power*p) == 0:
            power *= p
        local = scaled*slopes[i]**2
        recovered = local.numerator*pow(weight(i)*local.denominator, -1, power**2)
        assert (recovered-failures[i]) % power**2 == 0
        checks += 1
    print("private odd residue checks", checks)


def fields():
    """Three reproducible Proth primes for the finite controls."""
    result = []
    for k in range((1 << 21)+1, (1 << 21)+4096, 2):
        p = 1+(k << 40)
        if pow(3, (p-1)//2, p) == p-1:
            assert k < 2**40 and 2**61 < p < 2**64
            result.append(p)
            if len(result) == 3:
                return result
    raise AssertionError("Missing field certificate")


def compact_weight(i):
    return 1+((weight(i) >> 27) << 3)


def high_moment(rows, moduli, common, encode=weight):
    combined, period = 0, 1
    for p in moduli:
        degree = lcm(*(q-1 for q in moduli)) if common else p-1
        total = sum(encode(i)*(1-pow(d*pow(length, -1, p), degree, p))
                    for i, length, d in rows)
        combined = crt(combined, period, total, p)
        period *= p
    return combined


def reduced_rows():
    batches = []
    for i in [73, 89, 167, 168, 173]:
        length = (29*(3073+6*i)**2) << 295
        assert pow(3, length//2, length+1) == length
        batches.append((i, length, 0))
    # Earlier FLINT-verified semiprimes at M=295 in proth_cm58renew.py.
    for i, p in ((773, 37), (789, 61), (17819131, 16788067)):
        length = (29*(3073+6*i)**2) << 295
        q, remainder = divmod(length+1, p)
        assert not remainder and p != q
        batches.append((i, length, p+q-2))
    return batches


def sparse(decode=None):
    moduli = fields()
    batches = reduced_rows()
    checked = overfull = 0
    assert 4*(FIELD-1) < 2**29 and moduli[0]*moduli[1] > 2**119
    for size in range(1, len(batches)+1):
        for subset in combinations(batches, size):
            answer = sum(weight(i) for i, length, d in subset if not d)
            assert high_moment(subset, moduli, False) == answer
            assert high_moment(subset, moduli, True) == answer
            compact = high_moment(subset, moduli[:2], False, compact_weight)
            count = compact % 8
            labels = sorted(i for i, length, d in subset if not d)
            if len(labels) <= 4:
                restored = count+((compact >> 3) << 27)
                assert compact < 2**119 and restored == answer
                if decode is not None:
                    assert decode(restored) == (count, labels)
            else:
                assert count > 4
                overfull += 1
            checked += 1
    small = []
    for i, n in enumerate((233, 14849, 17*233*127, 59393, 237569)):
        missing = sum(gcd(j, n) > 1 for j in range(1, n))
        small.append((i, n-1, missing))
    assert [n-d for i, n, d in small] == [232, 14340, 467712, 59392, 236544]
    assert high_moment(small, moduli, False) == sum(weight(i) for i in (0, 3))
    # A false zero in one field spoils CRT. Simultaneous zeros mimic a prime.
    joint = moduli[0]*moduli[1]*moduli[2]
    assert 2**183 < joint < 2**192
    for defect in (moduli[0], joint):
        injected = high_moment([(1, 1 << 300, 2*defect)], moduli, False)
        assert (injected == weight(1)) == (defect == joint)
        assert injected != 0
    print("control primes, subsets, overfull, small unit counts, planted", moduli,
          checked, overfull, len(small), 2)
    if decode is not None:
        print("external decoder comparisons", checked-overfull)


def price():
    # Theta(2^64)-theta(2^61), in base two, via the central binomial coefficient.
    lower = 2**64-65-64*2**32-2**62
    assert lower > 64*2**57 and 29*(3073+6*(2**26-1))**2 < 2**63
    assert M+63 == 332_192_870
    # At most two used primes when drawing the third, with at least 2^57 left.
    assert lower > 64*(2**57+2)
    # There are 2^63 odd words in [0, 2^64). Reject all below 2^61.
    assert (1 << 63)//(1 << 57) == 64
    assert (1 << 57)*8192 >= 128*(1 << 63)
    for count in (2, 3):
        miss = F(count, 2**128)
        collision = F(count*POPULATION*(332_192_870//61), 2**57)
        chance = F(869, 1500)-collision-miss
        assert chance > F(57, 100)
        print("fields, false-residue union, conditional lower, seconds per label",
              count, float(collision), float(chance), 26_935_000/POPULATION)


if __name__ == "__main__":
    counts()
    explicit()
    denominator_checks()
    private_residue()
    sparse()
    price()

