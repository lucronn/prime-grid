"""Check a binary transducer, two nullities and a scalar pole at z = 1."""

from math import isqrt
from random import Random

from flint import ctx, fq_default_ctx, fq_default_poly_ctx, nmod_poly


EXPONENT = 332_192_808
UPPER = 6 * 2**27 + 1
FIELD = fq_default_ctx(2, 30, "a")
POLYNOMIALS = fq_default_poly_ctx(FIELD)
ODD_POWERS = (1, 3, 5, 7)


def paths(m, lower, upper, source, target):
    """Read the bits of (h,x) and (h',y) in parallel, low bits first."""
    h, x = source
    other, y = target
    count = 0
    for quotient in range(3):
        carry = residue = 0
        x_borrow = y_borrow = low_borrow = high_borrow = 0
        seen_x = seen_y = False
        for i in range(m + upper.bit_length()):
            a = (x >> i) & 1
            b = (y >> i) & 1
            seen_x |= bool(a)
            seen_y |= bool(b)
            if i < m:
                bit = int(i == 0)
            else:
                j = i - m
                bit = (h >> j) & 1
                if bit != ((other >> j) & 1):
                    return 0
                low_borrow = int(bit < ((lower >> j) & 1) + low_borrow)
                high_borrow = int(((upper >> j) & 1) < bit + high_borrow)
                residue = (residue + bit * pow(2, j, 6)) % 6
            x_borrow = int(a < bit + x_borrow)
            y_borrow = int(b < bit + y_borrow)
            delta = carry + 3*a - quotient*bit - b
            if delta % 2:
                break
            carry = delta // 2
            assert -3 <= carry <= 3
        else:
            valid = seen_x and seen_y and x_borrow and y_borrow
            valid = valid and not low_borrow and not high_borrow
            count += int(valid and residue == 1 and carry == 0)
    return count


def check_paths():
    checked = 0
    for lower in (1, 7):
        for h in range(8):
            n = 1 + (h << 4)
            for x in range(128):
                for y in range(128):
                    expected = lower <= h <= 7 and h % 6 == 1 and 0 < x < n and y == 3*x % n
                    assert paths(4, lower, 7, (h, x), (h, y)) == expected
                    checked += 1
    assert paths(4, 1, 7, (1, 1), (7, 3)) == 0
    print("bitwise entries checked", checked + 1)


def cycles(n):
    """Start at 1 so the first cycle length is the multiplicative order."""
    seen = bytearray(n)
    lengths = []
    for start in range(1, n):
        if seen[start]:
            continue
        x = start
        length = 0
        while not seen[x]:
            seen[x] = 1
            length += 1
            x = 3*x % n
        assert x == start
        lengths.append(length)
    return lengths


def square(columns):
    result = []
    for image in columns:
        value = 0
        while image:
            bit = image & -image
            value ^= columns[bit.bit_length()-1]
            image -= bit
        result.append(value)
    return result


def nullity(columns):
    pivots = {}
    for image in columns:
        while image:
            top = image.bit_length()
            if top not in pivots:
                pivots[top] = image
                break
            image ^= pivots[top]
    return len(columns) - len(pivots)


def gap(m, n):
    # Explicit binary linear algebra, independent of the cycle enumeration.
    matrix = [(1 << (x-1)) ^ (1 << ((3*x % n)-1)) for x in range(1, n)]
    for _ in range(m-1):
        matrix = square(matrix)
    return nullity(square(matrix)) - nullity(matrix)


def label(h):
    return FIELD([(h >> i) & 1 for i in range(30)])


def moments(labels):
    # Degree stays below four so any quartic extension uses the same coordinates.
    beta = POLYNOMIALS.gen()
    packed = POLYNOMIALS.zero()
    for h in labels:
        b = label(h)
        packed += (POLYNOMIALS.one() + beta*b.square())**3 * b
    coords = [packed[i] for i in range(4)]
    assert coords == [sum((label(h)**power for h in labels), FIELD.zero()) for power in ODD_POWERS]
    return coords


def solve(rows):
    """Solve a square augmented system, returning None when singular."""
    for col in range(len(rows)):
        pivot = next((i for i in range(col, len(rows)) if not rows[i][col].is_zero()), None)
        if pivot is None:
            return None
        rows[col], rows[pivot] = rows[pivot], rows[col]
        rows[col] = [a / rows[col][col] for a in rows[col]]
        for i, row in enumerate(rows):
            if i != col:
                rows[i] = [a + row[col]*b for a, b in zip(row, rows[col], strict=True)]
    return [row[-1] for row in rows]


def decode(odd):
    """Decode under the promise of at most four distinct nonzero labels."""
    sums = [None]
    for j in range(1, 9):
        sums.append(odd[j//2] if j % 2 else sums[j//2].square())
    for r in range(4, 0, -1):
        coeff = solve([sums[i+1:i+r+2] for i in range(r)])
        if coeff is None:
            continue
        roots = POLYNOMIALS(coeff + [FIELD.one()]).roots()
        assert len(roots) == r
        return sorted(sum(int(bit) << i for i, bit in enumerate(a.to_list())) for a, _ in roots)
    return []


def check_small():
    cases = 0
    one_plus_t = nmod_poly([1, 1], 2)
    for m, last in ((4, 13), (6, 49), (8, 13), (10, 1)):
        B = 1 << m
        truth = []
        detected = []
        for h in range(1, last+1, 6):
            n = 1 + B*h
            prime = all(n % q for q in range(2, isqrt(n)+1))
            lengths = cycles(n)
            weight = sum(d % B == 0 for d in lengths)
            assert gap(m, n) == (B//2)*weight
            assert weight == (B*h//lengths[0] if prime else 0)
            denominator = one_plus_t**lengths[0] + 1
            pole = next(i for i, c in enumerate(denominator) if int(c))
            assert pole <= B
            if pole == B:
                detected.append(h)
            if prime:
                truth.append(h)
            cases += 1
        assert detected == truth
        for start in range(0, len(truth)+1, 4):
            assert decode(moments(detected[start:start+4])) == truth[start:start+4]
    print("nullity, cycle, Laurent and trial-division controls", cases)
    # One prime with 193 cycles tests the distinction between the two readings.
    n = 1 + (193 << 12)
    assert all(n % q for q in range(2, isqrt(n)+1))
    assert cycles(n) == [4096]*193
    print("nonprimitive prime, cycles, order", n, 193, 4096)


def check_flattening():
    L = 1024
    n = 1 + 7*L*L
    for d in range(1, 6):
        a = 3**d
        for t in range(a):
            x = ((t*L + a-1)//a) | 1
            low = a*x - t*L
            assert x < L and 0 <= low < L
            for j in range(d+1):
                image = x*3**j % n
                for high in range(a):
                    assert (image == low + high*L) == (j == d and high == t)
        print("identity minor at exponent, width", d, a)
    assert 2**405 < 3**256 < 2**406 and 406 < EXPONENT//2 - 1


def check_bisection(labels, rng):
    """Reproduce just the weighted outputs for planted sets of arbitrary size."""
    field = fq_default_ctx(2, 128, "b")
    calls = 0

    def positive(subrange, chosen):
        nonlocal calls
        calls += 1
        factors = [field([rng.getrandbits(1) for _ in range(128)]) for _ in range(30)]
        total = field.zero()
        for h in chosen:
            if h in subrange:
                term = field.one()
                for i in range(30):
                    if (h >> i) & 1:
                        term *= factors[i]
                total += term
        return not total.is_zero()

    for size in (0, 1, 2, 4, 9, 33):
        chosen = rng.sample(labels, size)
        interval = labels
        if not positive(interval, chosen):
            assert size == 0
            continue
        while len(interval) > 1:
            mid = len(interval)//2
            left = interval[:mid]
            interval = left if positive(left, chosen) else interval[mid:]
        assert interval[0] in chosen
    print("weighted outputs checked by bisection", calls)


def check_planted():
    rng = Random(6373)
    labels = range(7, UPPER+1, 6)
    assert len(labels) == 1 << 27 and UPPER.bit_length() == 30
    assert 28 * 30 < 2**10
    count = 0
    for size in range(5):
        for _ in range(12):
            chosen = sorted(rng.sample(labels, size))
            assert decode(moments(chosen)) == chosen
            count += 1
    print("full-range planted sets recovered", count)
    check_bisection(labels, rng)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    ctx.threads = 1
    check_paths()
    check_small()
    check_flattening()
    check_planted()
