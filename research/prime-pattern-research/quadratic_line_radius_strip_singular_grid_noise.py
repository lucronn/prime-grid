"""Deterministic prefix errors and coded affine masks on a common Euler grid."""

from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt


# Conservative outward rounding of the k=20 grid bounds.
LOW = F(".000000134040779629058857")
HIGH = F(".000000134040801726111786")
FALSE = F("2.569e-15")
EPS = F(1, 2**120)
ORIGINAL = [2**j for j in range(22, 14, -1)]


def schedule(widths):
    hit = cumulative = F(0)
    cap = F(1)
    for n in widths:
        mean = n*HIGH
        singleton = n*LOW-n*(n-1)*(HIGH**2+EPS)
        var = mean/2**20 + n*n*(HIGH**2/2**25+2*HIGH*(HIGH-LOW)+EPS)
        sigma = F(isqrt(var.numerator*10**48//var.denominator)+1, 10**24)
        hit = hit*(1-mean)+singleton-sigma*min(F(1, 2), (1-cap)/2+cumulative)
        cumulative += sigma
        cap *= 1-mean
    return hit-sum(widths)*FALSE


def roots(m, dimension):
    length = 2**m-1
    chosen = set()
    for t in range(1, length//2+1):
        extended = chosen.copy()
        for a in (2*t-1, 2*t):
            extended.update((a << i) % length for i in range(m))
        if length-len(extended) < dimension:
            return t-1, chosen
        chosen = extended
    raise ValueError("message too short")


def remaining_seconds(visits):
    prefix, tail = 332_192_850-117_510_945-1, 117_510_945-2
    fused = 2*(2*prefix+tail)*F(".0066899224")
    separate = fused+F(8*prefix+3*tail, 1000)
    return [int(290*86400-F(visits, 1000)-price) for price in (separate, fused)]


def budgets():
    total = sum(ORIGINAL)
    wrong = 2*(HIGH+FALSE)
    success = total//2*(HIGH**2+EPS)+total*FALSE
    assert wrong < F("2.69e-7") and success < F("1e-7")
    print("fixed-prefix error, adaptive success caps", float(wrong), float(success))
    for m, widths in ((9, ORIGINAL), (9, [2**21]*8), (10, [2**20]*8),
                      (10, [2**20]*12), (10, [2**20]*14)):
        length = 2**m-1
        dimension = sum(n.bit_length() for n in widths)
        radius, zeros = roots(m, dimension)
        hit = schedule(widths)
        tolerance = (hit-F(1, 2))*(radius+1)/length
        visits = length*sum(widths)
        left = remaining_seconds(visits)
        assert min(left) > 0
        if (m, len(widths), max(widths)) in ((9, 8, 2**21), (10, 12, 2**20)):
            assert tolerance > F(".01")
        print("m, rows, max width, bits, dimension, radius", m, len(widths), max(widths),
              dimension, length-len(zeros), radius)
        print("hit, tolerance, at 1%, visits, seconds, per answer", float(hit),
              float(tolerance), float(hit-F(length, 100*(radius+1))), visits,
              left, [x//length for x in left])


def swapped_marks():
    count = odd = moved = 0
    for n in (2, 4, 8):
        for word in range(1 << n):
            count += 1
            flipped = sum(1 << (j ^ 1) for j in range(n) if word >> j & 1)
            for stop in range(1, n+1):
                diff = ((word ^ flipped) & ((1 << stop)-1)).bit_count() % 2
                assert diff == (stop % 2 and ((word >> (stop-1) ^ word >> stop) & 1))
            if word.bit_count() % 2:
                odd += 1
                paths = []
                for marks in (word, flipped):
                    lo, hi = 0, n
                    steps = []
                    while hi-lo > 1:
                        mid = (hi+lo)//2
                        decision = (marks & ((1 << mid)-1)).bit_count() % 2
                        steps.append(decision)
                        if decision:
                            hi = mid
                        else:
                            lo = mid
                    assert marks >> lo & 1
                    paths.append((lo, steps))
                (a, first), (b, last) = paths
                assert first[:-1] == last[:-1] and a//2 == b//2
                moved += a != b
                assert a != b and not (word >> b & 1)
    assert moved == odd
    print("swap supports, odd, changed", count, odd, moved)


def grid_checks():
    checked = 0
    for cols in product(range(16), repeat=2):
        law = F(0)
        for n in (4, 2, 1):
            counts = [(c & ((1 << n)-1)).bit_count() for c in cols]
            law *= 1-F(sum(k % 2 for k in counts), 2)
            law += F(counts.count(1), 2)
        good = 0
        for draws in product(range(2), repeat=3):
            odd = [k for a, n in zip(draws, (4, 2, 1))
                   if (k := (cols[a] & ((1 << n)-1)).bit_count()) % 2]
            good += bool(odd) and odd[-1] == 1
        assert law == F(good, 8)
        checked += 1
    print("last odd conditional grids", checked)


class Field:
    def __init__(self, m):
        poly = {3: 0xB, 4: 0x13, 5: 0x25, 6: 0x43, 9: 0x211, 10: 0x409}[m]
        self.length = (1 << m)-1
        self.log = [0]*(self.length+1)
        self.exp = []
        x = 1
        for i in range(self.length):
            self.exp.append(x)
            self.log[x] = i
            x <<= 1
            if x > self.length:
                x ^= poly
        assert x == 1 and len(set(self.exp)) == self.length
        self.exp *= 2

    def mul(self, a, b):
        return self.exp[self.log[a]+self.log[b]] if a and b else 0

    def generator(self, zeros):
        coeffs = [1]
        for z in sorted(zeros):
            shifted = [0]+coeffs
            for i, a in enumerate(coeffs):
                shifted[i] ^= self.mul(a, self.exp[z])
            coeffs = shifted
        assert set(coeffs) == {0, 1}
        return sum(a << i for i, a in enumerate(coeffs))

    def locate(self, received, t):
        positions = [j for j in range(self.length) if received >> j & 1]
        syndromes = []
        for i in range(1, 2*t+1):
            value = 0
            for j in positions:
                value ^= self.exp[(i*j) % self.length]
            syndromes.append(value)
        # Berlekamp–Massey on the power sums of the corrupted positions.
        locator = [1]+[0]*(2*t)
        reference = [1]
        length, delay, previous = 0, 1, 1
        for i, value in enumerate(syndromes):
            for j in range(1, length+1):
                value ^= self.mul(locator[j], syndromes[i-j])
            if not value:
                delay += 1
                continue
            scale = self.exp[(self.log[value]-self.log[previous]) % self.length]
            old = locator[:length+1]
            for j, a in enumerate(reference):
                locator[j+delay] ^= self.mul(scale, a)
            if 2*length <= i:
                length = i+1-length
                reference, delay, previous = old, 1, value
            else:
                delay += 1
        errors = 0
        for j in range(self.length):
            value = 0
            for a in reversed(locator[:length+1]):
                value = self.mul(value, self.exp[self.length-j]) ^ a
            if not value:
                errors |= 1 << j
        return errors


def encode(message, generator):
    word = 0
    for i in range(message.bit_length()):
        if message >> i & 1:
            word ^= generator << i
    return word


def production_check():
    Field(9)
    field = Field(10)
    t, zeros = roots(10, 252)
    g = field.generator(zeros)
    message = sum(1 << i for i in range(252) if (i*i+1) % 7 < 4)
    word = encode(message, g)
    flips = sum(1 << ((19+73*i) % 1023) for i in range(t))
    assert word.bit_length() <= 1023 and flips.bit_count() == t
    assert field.locate(word ^ flips, t) == flips
    print("field periods, primary generator degree, errors located", 511, 1023,
          g.bit_length()-1, t)


def toy_word(rows, generator):
    message = 0
    for r, marks in enumerate(rows):
        for i in range(4):
            if marks >> i & 1:
                message ^= (1+2*i) << (3*r)
    coded = encode(message, generator)
    # Literal numerator masks on the projected one-deletion series.
    for j in range(15):
        value = 0
        for r, marks in enumerate(rows):
            a, b, c = [(generator << (3*r+i)) >> j & 1 for i in range(3)]
            numerator = a ^ (0b1111*b) ^ (0b0101*c)
            for offset in range(4):
                if numerator >> offset & 1:
                    value ^= (marks & ((1 << (4-offset))-1)).bit_count() % 2
        assert value == (coded >> j & 1)
    return coded


def remainder(x, g):
    while x.bit_length() >= g.bit_length():
        x ^= g << (x.bit_length()-g.bit_length())
    return x


def toys():
    t, zeros = roots(4, 6)
    g = Field(4).generator(zeros)
    recovery = {}
    for weight in range(t+1):
        for support in combinations(range(15), weight):
            error = sum(1 << i for i in support)
            key = remainder(error, g)
            assert key not in recovery
            recovery[key] = error
    for rows in product(range(16), repeat=2):
        word = toy_word(rows, g)
        for error in recovery.values():
            noisy = word ^ error
            assert noisy ^ recovery[remainder(noisy, g)] == word
    print("toy supports, errors, decodes", 256, len(recovery), 256*len(recovery))
    for a in (8, 9, 11, 13):
        d = 2**a
        m = 15*d
        base = 9*m+d*(2*pow(d, -1, 15) % 15)-1
        masks = [0]*4
        for i in range(16):
            label = base+17*m*i
            assert label % 24 == 7 and label % 5 == 1 and label < d**3//4
            half_tau = sum(label % j == 0 for j in range(1, isqrt(label)+1))
            masks[i % 4] |= (half_tau % 2) << (i//4)
        for rows in product(masks, repeat=2):
            toy_word(rows, g)
        print("height, wheel marks, ordered draws", a, masks, 16)


def short_replay():
    # A low-degree message leaves the highest coordinates identically zero.
    for m, r in product((5, 6), (12, 14)):
        field = Field(m)
        lengths = []
        radii = []
        for width in (r, 20):
            t, zeros = roots(m, width)
            g = field.generator(zeros)
            q = width+len(zeros)
            word = encode((1 << width)-1, g)
            flips = (1 << t)-1
            assert word.bit_length() == q <= field.length
            assert field.locate(word ^ flips, t) == flips
            lengths.append(q)
            radii.append(t)
        hit = schedule([2**20]*r)
        limit = min(radii)+1
        path = (hit-F(1, 2))*limit/sum(lengths)
        catalog = (hit-F(1, 2))*limit/(lengths[0]+r*lengths[1])
        visits = (lengths[0]*r+lengths[1])*2**20
        free = remaining_seconds(visits)
        assert path > F(".01") and min(free) > 0
        print("short m, rows, lengths, radii", m, r, lengths, radii)
        print("path, catalog, at 1%, visits, seconds, per answer",
              float(path), float(catalog), float(hit-F(sum(lengths), 100*limit)),
              visits, free, [x//sum(lengths) for x in free])
    field = Field(3)
    t, zeros = roots(3, 2)
    g = field.generator(zeros)
    q = 2+len(zeros)
    errors = [0]+[1 << i for i in range(q)]
    lookup = {}
    for message, error in product(range(4), errors):
        received = encode(message, g) ^ error
        assert received not in lookup and field.locate(received, t) == error
        lookup[received] = message
    checks = 0
    for rows in product(range(16), repeat=2):
        flags = sum((a.bit_count() % 2) << j for j, a in enumerate(rows))
        for err1, err2 in product(errors, repeat=2):
            reported = lookup[encode(flags, g) ^ err1]
            assert reported == flags
            j = int(reported >= 2)
            address = 0
            for i in range(4):
                if rows[j] >> i & 1:
                    address ^= i
            pick = lookup[encode(address, g) ^ err2]
            assert pick == address
            if reported and rows[j].bit_count() == 1:
                assert rows[j] >> pick & 1
            checks += 1
    print("short paired decodes", checks)


if __name__ == "__main__":
    budgets()
    swapped_marks()
    grid_checks()
    production_check()
    toys()
    short_replay()
