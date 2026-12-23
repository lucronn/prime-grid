"""Joint CM square-class limits and signed CRT readout for the pending LL cases."""

from itertools import combinations
from math import gcd, isqrt, lcm, prod
import sys

from flint import ctx

from cm_coverage import ARCHIVE, analyze, archive_factors, class_number, require

sys.path.insert(0, str(ARCHIVE))
import ll_radicals as ll


def square(value):
    return value >= 0 and isqrt(value)**2 == value


def field_limit(row, factors):
    """Test all products of the independent quadratic generators."""
    p, f, target = row["p"], int(row["f"]), row["D"]
    record = analyze(p, factors)
    fields = record["witnesses"]
    require(fields and record["f"] == row["f"] and
            record["c_mod_24"] == row["c_mod_24"], "inconsistent CM inputs")
    generators = [2, p if p % 4 == 1 else -p]
    for d, (a, b) in fields.items():
        require(a*a+d*b*b == 4*f, "norm witness")
        require(max(f, abs(a), abs(b), p, d) < 1 << 160, "input size")
        # sqrt(-2) is redundant when i and sqrt(2) are already present.
        if d != 2 or 1 not in fields:
            generators.append(-d)
    require(not square(target), "unexpected rational square")
    for length in range(1, len(generators)+1):
        for subset in combinations(generators, length):
            value = prod(subset)
            require(not square(value), "dependent generators")
            require(not square(value*target), "target quadratic subfield")
    degree = 1 << len(generators)
    higher = fields.keys() & {23, 31}
    if higher:
        require(len(higher) == 1 and class_number(next(iter(higher))) == 3,
                "unexpected Hilbert class extension")
        degree *= 3
    lower = p-1-f.bit_length()
    limit = lower//degree-1
    require(lower == row["log2_C_lower_bound"] and
            degree*(2*limit+2) <= 2*lower < degree*(2*limit+4), "height limit")
    return degree, limit


def slice_offset(p, f, h, start, width):
    """Bits [start,start+width) of h C, using just the small divisor f."""
    require(0 <= start < p and width > 0 and 0 <= h < f, "invalid slice")
    modulus = f << width
    return (h*pow(2, p-start, modulus) % modulus)//f


def opposite_words(p, f, known_residue, word):
    """Return the two possible low words of the lift for the opposite sign."""
    cmod, rem = divmod(pow(2, p, f*f)-1, f)
    require(rem == 0 and gcd(cmod, f) == 1, "non-coprime CRT components")
    h = 2*known_residue*pow(cmod, -1, f) % f
    low = slice_offset(p, f, h, 0, 64)
    return tuple((low-word+carry*(pow(2, p, ll.WORD)-1)) % ll.WORD
                 for carry in (0, 1))


def archive():
    factors = archive_factors()
    limits = []
    for row in ll.archive_cases():
        p, f = row["p"], int(row["f"])
        degree, limit = field_limit(row, factors[p])
        limits.append((limit, p, degree))
        period = lcm(*(q-1 if q % 12 in (1, 11) else q+1 for q in factors[p]))
        require(ll.traces(period, f) == (2, 4), "invalid period")
        known = ll.traces(pow(2, p-2, period), f)[0]
        word = int(row["published_low"], 16)
        opposite = opposite_words(p, f, known, word)
        require(word not in opposite, "both signs could match this word")
        print(p, degree, limit, *(f"{value:016X}" for value in opposite))
    require(len(limits) == 16 and min(limits) == (2_626_317, 336_168_817, 128)
            and max(degree for _, _, degree in limits) == 128, "archive limits")
    print("largest uniformly excluded polynomial degree", (min(limits)[0]-128)//160)


def signed_pair(p, f, multiplier, root, known):
    """Use one full-size product and correct each sign with small offset slices."""
    modulus = (1 << p)-1
    c_inverse = pow((pow(2, p, f*f)-1)//f, -1, f)
    local = (multiplier % f)*(root % f) % f
    value = multiplier*root % modulus
    for sign in (1, -1):
        h = (known-sign*local)*c_inverse % f
        # The carry is a comparison against a multiple of C.
        threshold = f-h if sign > 0 else h
        wrap = 0
        if threshold < f:
            width = min(8, p)
            while True:
                first = value >> (p-width)
                second = slice_offset(p, f, threshold, p-width, width)
                if first != second or width == p:
                    break
                width = min(2*width, p)
            if sign > 0:
                wrap = int(first >= second)
            else:
                wrap = -int(first > second)
        low = sign*(value % ll.WORD)+slice_offset(p, f, h, 0, 64)
        yield (low-wrap*(modulus % ll.WORD)) % ll.WORD, h


def small_controls():
    cases = products = slices = 0
    for p in range(5, 1000, 2):
        if not ll.prime(p):
            continue
        m = (1 << p)-1
        for c in range(2*p+1, min(m, 500_000), 2*p):
            if c % 24 not in ll.CLASSES or m % c or not ll.prime(c):
                continue
            control = ll.check_control(p, c)
            f = m//c
            state = 4
            for _ in range(p-2):
                state = (state*state-2) % m
            known = state % f
            scale = 2 if c % 24 == 7 else 1 << ((p+1)//2)
            multiplier = scale*control["U_mod_C"] % m
            for shift in (0, 1, 5):
                root = (control["R"]+shift*c) % m
                words = []
                for sign, (word, h) in zip((1, -1), signed_pair(
                        p, f, multiplier, root, known), strict=True):
                    # Independent CRT starting from the residue modulo C.
                    start = sign*multiplier*root % c
                    lift = start+c*((known-start)*pow(c, -1, f) % f)
                    require(word == lift % ll.WORD, "signed word")
                    words.append(word)
                    for j in (0, 1, p//2, p-1):
                        for b in (3, 12, 64):
                            require(slice_offset(p, f, h, j, b) ==
                                    (h*c >> j) % (1 << b), "offset slice")
                            slices += 1
                index = 0 if control["sign"] == 1 else 1
                require(words[index] == state % ll.WORD, "direct LL")
                require(words[1-index] in opposite_words(p, f, known, words[index]),
                        "opposite prediction")
                products += 1
            cases += 1
    require((cases, products, slices) == (83, 249, 5976), "control coverage")
    print("small cases, products, offset slices", cases, products, slices)


if __name__ == "__main__":
    ctx.threads = 1
    archive()
    small_controls()
