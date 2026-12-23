"""Integer controls for cubic isolation and character bias in a six-state window."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import prod

from flint import fmpz_mpoly_ctx, fmpz_poly

from gfn_quartic_triples import SIGNS
from gfn_shift_four import LOW


L = 1 << 23
J = 1 << 13
X = fmpz_poly([0, 1])


def cubics(bits, start):
    """Remove z_start from each signed sum and express the result in z_0."""
    z = X
    for bit in bits[:start]:
        z = (3**bit)*z*z
    a, b = bits[start:start+2]
    return [1+s*3**a*z+t*3**(2*a+b)*z**3 for s, t in SIGNS]


def local_resultants():
    """Reanchor at the first start. Exhaust all suffixes of a five-bit word."""
    checks = defaultdict(list)

    def record(name, left, right):
        value = abs(int(left.resultant(right)))
        assert value
        for r in (2, 3):
            while value % r == 0:
                value //= r
        checks[name].append(value)

    for bits in product((0, 1), repeat=5):
        forms = cubics(bits, 0)
        for form in forms:
            record("derivative", form, form.derivative())
        for left, right in combinations(forms, 2):
            record("same", left, right)
        for gap in range(1, 4):
            for left, right in product(forms, cubics(bits, gap)):
                record(gap, left, right)
    values = set().union(*checks.values())
    limit = max(values)
    # Composite progression entries can share small factors with a resultant.
    possible = range(2*L+1, limit+1, 2*L)
    assert all(v % q for v in values for q in possible)
    summary = [(key, len(rows), max(rows)) for key, rows in checks.items()]
    print("Signed local resultants, distinct, count and maximum", len(values), summary)
    assert len(values) == 285
    assert [row[2] for row in summary] == [85, 1, 31, 16571, 959655077]


def scaled_resultants():
    """Check the 3-adic content bound, including the one-step boundary."""
    maxima = Counter()
    checked = broken = 0
    for gap in range(1, 7):
        t = 1 << gap
        for bits in product((0, 1), repeat=gap+2):
            h = sum(bit << (gap-1-i) for i, bit in enumerate(bits[:gap]))
            a, b = bits[:2]
            power = 9*h+3*min(0, t*a-h, t*(2*a+b)-3*h)
            assert power >= 0
            for left, right in product(cubics(bits, 0), cubics(bits, gap)):
                value = abs(int(left.resultant(right)))
                scaled, remainder = divmod(value, 3**power)
                assert scaled and not remainder
                if gap >= 2:
                    assert scaled**2 * 4**(3*t) < 739**3 * 37**(3*t)
                maxima[gap] = max(maxima[gap], scaled.bit_length())
                checked += 1
                broken += scaled % 3 != 0
    print("Scaled resultant checks, failed extra divisions, maximum bits", checked, broken, dict(maxima))
    assert (checked, broken) == (8064, 3860)


def full_rotations():
    """Keep all four phases formal. Check the resultant at every sign choice."""
    ring = fmpz_mpoly_ctx.get(("x", "a", "b", "u", "v"))
    x, a, b, u, v = ring.gens()
    bounds = []
    for gap in (1, 2, 3):
        t = 1 << gap
        polynomial = (1+a*x+b*x**3).resultant(1+u*x**t+v*x**(3*t), 0)
        terms = polynomial.to_dict()
        peak = 0
        for bits in product((0, 1), repeat=gap+2):
            h = sum(bit << (gap-1-i) for i, bit in enumerate(bits[:gap]))
            weights = (bits[0], 2*bits[0]+bits[1], h+bits[-2], 3*h+2*bits[-2]+bits[-1])
            values = {}
            for powers, coefficient in terms.items():
                assert powers[0] == 0
                exponent = sum(w*k for w, k in zip(weights, powers[1:], strict=True))
                values[powers[1:]] = (int(coefficient), exponent)
            common = min(e for _, e in values.values())
            peak = max(peak, sum(abs(c)*3**(e-common) for c, e in values.values()))
            for first, left in zip(SIGNS, cubics(bits, 0), strict=True):
                for last, right in zip(SIGNS, cubics(bits, gap), strict=True):
                    signs = first+last
                    value = sum(c*3**e*prod(s**k for s, k in zip(signs, powers, strict=True))
                                for powers, (c, e) in values.items())
                    assert value == left.resultant(right)
        print("Gap, terms, phase bound", gap, len(terms), peak)
        bounds.append(peak)
    assert bounds == [400, 143260, 7691389192] and max(bounds) < 2**39


def physical():
    # Hadamard bounds for the one-step case, longer gaps and same-start rotations.
    assert 739 < 32**2 and 1+9**2+729**2 < 1024**2
    assert 739**3 < 2**29 and 22599 < 2**15
    assert 37**48 < 4**48 * 2**155
    assert (15*32+155*2**14)*(J//2) < 32*39*L
    assert 16*LOW > 1 << 39
    assert 60*(J//2) < 39*L and 29*L < 39*L

    # Alternate proof counting predecessors instead of comparing two roots.
    tail = sum(Fraction(J, 2**gap) for gap in range(15, 25))
    tail += 14*Fraction(J, 2*L)+Fraction(3*J**2, 2**38)
    assert tail < Fraction(51, 100)
    print("Preimage fraction upper bound", float(tail))

    # G=FW*gcd(prefix,H), gcd < 2^((18.5-s)L). Count distinct zeros, not degrees
    # inflated by the Fourier coefficients used in the character expansion.
    steps = 1_000_000
    requested = 4_000_000
    slack = L-369-steps-(3*requested).bit_length()-requested-3
    assert slack > 3_000_000
    print("Extra support margin, bits", slack)

    minimum = 332_192_804-480-10*L
    for stage, percent in ((4, 82), (2, 64)):
        assert 100*(minimum//stage-1) > (100-percent)*333_192_839

    # One odd-multiplicity local component suffices on regular responses.
    # Use sqrt(2^83)>1.4142*2^41 in the rational calculation.
    q = 1 << 83
    lower_root = Fraction(14142, 10000)*2**41
    assert lower_root**2 < q
    bias = (720/lower_root+Fraction(721, q))/(1-Fraction(721, q))
    zeros = (333_192_839//83)*Fraction(720, q-1)
    tv = 2**15*bias + zeros
    assert tv < Fraction(759, 100_000_000)
    yield_cap = 1/(1-2*Fraction(82, 100)*tv)
    print("TV, zero mass, quarter-stage yield ceiling", float(tv), float(zeros), float(yield_cap))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    local_resultants()
    scaled_resultants()
    full_rotations()
    physical()
