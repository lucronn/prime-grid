"""Compare finite oriented coefficients, root cancellation and its first surviving order."""

from collections import Counter
from functools import cache
from math import gcd, isqrt, prod

from prime_cache_edges import actual_points
from prime_cache_rank import binary_rank
from prime_moment_row import evaluate
from prime_row_origin import crt, guard_check
from prime_row_shared import LENGTH
from prime_shared_inverse import primitive_projector
from prime_shared_replay import trial_prime
from primitive import rotate
from structure import primes_through
from theta_decode import Field


def cells(s, anchor, orientation=4):
    """List the oriented pairs in a square using one congruence per first index."""
    for n in range(1, s, orientation):
        g = gcd(n, s)
        if anchor % g:
            continue
        reduced = s//g
        start = (anchor//g)*pow(n//g, -1, reduced) % reduced
        for v in range(start, s, reduced):
            yield n, v, (n*v-anchor)//s


def prefixes(pairs, limit, s):
    gamma = psi = aligned = 0
    mask = (1 << limit)-1
    for n, v, c in pairs:
        if c >= limit:
            continue
        term = 1 << c
        for step in (n, v):
            while c+step < limit:
                term ^= (term << step) & mask
                step *= 2
        gamma ^= term
        psi ^= term ^ ((term << (n+v)) & mask)
        gap = min(n+v, 2*s-n-v)
        if c+gap < limit:
            aligned ^= (term << gap) & mask
    return gamma, psi, gamma ^ aligned


def ordinary():
    stats = Counter()
    for s in (48, 96, 192, 240, 480):
        table = bytearray(s*s)
        for n in range(1, s*s, 4):
            for p in range(n, s*s, n):
                table[p] ^= 1
        for anchor in range(7, s, 24):
            expected = sum(table[anchor+c*s] << c for c in range(s))
            gamma, psi, aligned = prefixes(cells(s, anchor), s, s)
            assert psi == aligned == expected
            diff = gamma ^ expected
            if diff:
                first = (diff & -diff).bit_length()-1
                assert first*first >= 4*anchor
                stats["Gamma departures"] += 1
            stats["Gamma incorrect bits"] += diff.bit_count()
            stats["nonunit rows"] += gcd(s, anchor) != 1
            stats["coefficients"] += s
            stats["rows"] += 1
    print("ordinary prefixes", dict(stats))


def root_series(s, length, parities):
    """Independently invert the original denominators on the primitive component."""
    order = s & -s
    width = 2*order
    period = length*width
    projector = primitive_projector(length, width)

    def apply_inverse(base, n):
        value = 0
        for j in range(1, length, 2):
            value ^= rotate(base, j*width*n, period)
        for i in range(width.bit_length()-1):
            value ^= rotate(value, n << i, period)
        assert value ^ rotate(value, n, period) == base
        return value

    @cache
    def inverse(n):
        return apply_inverse(projector, n)

    gamma = psi = aligned = 0
    for n, v, c, gap in parities:
        term = rotate(apply_inverse(inverse(n), v), c, period)
        gamma ^= term
        psi ^= term ^ rotate(term, n+v, period)
        aligned ^= term ^ rotate(term, gap, period)
    # 1+X^s equals 1+X^(period/2) here. Division keeps either repeated half.
    half = period//2
    for value in (gamma, aligned):
        assert rotate(value, half, period) == value
    return gamma % (1 << half), aligned % (1 << half), psi


def normalized(field, point, n, v, c):
    x, y = field.power(point, n), field.power(point, v)
    denominator = field.mul(1 ^ x, 1 ^ y)
    prefactor = field.mul(field.power(point, c), field.inverse(field.mul(denominator, denominator)))
    factor = 1 ^ field.mul(x, y)
    gamma = field.mul(prefactor, factor)
    raw = field.mul(field.mul(prefactor, denominator),
                    field.mul(x, y) ^ field.inverse(field.mul(x, y)))
    return gamma, field.mul(gamma, factor), raw


def field_panel(length, s, anchor, stats, guarded=False):
    assert s % (4*length) == 0 and gcd(length, anchor) == 1
    period = 2*(s & -s)*length
    parities = set()
    reps = set()
    low = []
    for n, v, c in cells(s, anchor):
        assert n+v != s
        key = n % period, v % period, c % period, min(n+v, 2*s-n-v) % period
        parities.symmetric_difference_update((key,))
        if n+v < s:
            reps.symmetric_difference_update(((n % length, v % length, c % length),))
            stats["orbits"] += 1
        if c < 2*length:
            low.append((n, v, c))
    gamma, psi, aligned = prefixes(low, 2*length, s)
    labels = [anchor+i*s for i in range(2*length)]
    actual = 0
    for i, _, _ in actual_points(labels):
        actual ^= 1 << i
    assert psi == aligned == actual
    if anchor >= length*length:
        assert gamma == actual
    if guarded:
        assert not actual >> length
        assert guard_check(anchor, s, {11: 3, 17: 4, 23: 5})
        stats["fully guarded"] += 1
    word = actual % (1 << length)
    prime_count = sum(trial_prime(n) for n in labels[:length])
    singleton = prime_count == 1 and word.bit_count() == 1
    stats["rows"] += 1
    stats["singleton rows"] += singleton
    stats["prime labels"] += prime_count
    direct = root_series(s, length, parities)
    field = Field(length.bit_length())
    generator = field.generator()
    for power in (1, 3 if length == 7 else 7):
        if power != 1 and length == 3:
            continue
        point = field.power(generator, power)
        want = evaluate(field, word, point)
        values = [0, 0, 0]
        for n, v, c in reps:
            for i, value in enumerate(normalized(field, point, n, v, c)):
                values[i] ^= value
        assert values == [evaluate(field, poly, point) for poly in direct]
        stats["phases"] += 1
        stats["nonzero target"] += bool(want)
        for name, value in zip(("Gamma", "aligned", "Psi"), values):
            stats[name+" errors"] += value != want
            stats["singleton "+name+" errors"] += singleton and value != want
            stats["guarded "+name+" errors"] += guarded and value != want


def root_checks():
    stats = Counter()
    for length, s in ((7, 672), (15, 1440)):
        for anchor in range(31, s, 96):
            if gcd(anchor, length) == 1:
                field_panel(length, s, anchor, stats)
    field_panel(3, 672, 319, stats)
    guards = {11: 3, 17: 4, 23: 5}
    wheel = 96*prod(guards)
    start = crt({96: 31, **guards})
    first = crt({96: 0, **dict.fromkeys(guards, -1)})
    field_panel(3, first+wheel, start, stats, True)
    print("initial roots", dict(stats))
    stats = Counter()
    for s in range(96, 12*96+1, 96):
        for anchor in range(31, s, 96):
            if (s, anchor) != (672, 319):
                field_panel(3, s, anchor, stats)
    print("additional roots", dict(stats))
    assert stats["singleton Gamma errors"] and stats["singleton Psi errors"]
    stats = Counter()
    for s in range(96, 1024*96+1, 96):
        if gcd(s, prod(guards)) != 1:
            continue
        anchor = crt({96: 31, **{p: -g*s for p, g in guards.items()}})
        if anchor >= s or not guard_check(anchor, s, guards):
            continue
        labels = [anchor+j*s for j in range(3)]
        if sum(map(trial_prime, labels)) != 1:
            continue
        bits = 0
        for j, _, _ in actual_points(labels):
            bits ^= 1 << j
        if bits.bit_count() == 1:
            field_panel(3, s, anchor, stats, True)
            if stats["rows"] == 12:
                break
    print("guarded singletons", dict(stats))


def axis_word(s, anchor, length, ratio):
    """Proper low cells after a dyadic grouping. No inverse table at fine stride."""
    base = s//ratio
    result = 0
    for n, v, c in cells(base, anchor):
        lifts = {(-c*pow(v, -1, ratio) % ratio, 0),
                 (0, -c*pow(n, -1, ratio) % ratio)}
        for a, b in lifts:
            index, remainder = divmod(c+a*v+b*n, ratio)
            assert not remainder
            if n+a*base > 1 and v+b*base > 1 and 0 <= index < length:
                result ^= 1 << index
    return result


def axis_checks():
    stats = Counter()
    for length in (3, 7, 15):
        wheel = prod(primes_through(length))
        sizes = (2, 4, 8, 16, 32, 64, 128, 256) if length == 3 else (2, 4, 8, 16)
        for ratio in sizes:
            base = 2*wheel
            s = ratio*base
            for anchor in range(31, s if length == 3 else min(s, 1500), 96):
                if gcd(anchor, wheel) > 1:
                    continue
                sharp = (1 << length)-1
                for i, _, _ in actual_points([anchor+j*s for j in range(length)]):
                    sharp ^= 1 << i
                result = axis_word(s, anchor, length, ratio)
                if base >= ratio*length:
                    assert result == sharp
                    stats["covered"] += 1
                else:
                    stats["below threshold"] += 1
                    stats["below errors"] += result != sharp
    assert stats["below errors"]
    print("ordinary lift cutoff", dict(stats))


def taylor_pair(field, point, s, n, v, c, kind):
    """Sparse common numerator, with Lucas parity at orders 2^a and 2^a+1."""
    high = 0 if kind == 2 else s & -s
    numerator = []
    for left, right, shift in ((n, v, c), (s-v, s-n, c+s-n-v)):
        gap = n+v if kind == 1 else left+right
        for delta in (0, gap) if kind else (0,):
            for offset in (0, s-left, s-right, 2*s-left-right):
                numerator.append(shift+delta+offset)
    denominator = [0]
    for a in (n, v, s-n, s-v):
        denominator += [e+a for e in denominator]

    def coefficient(terms, degree):
        value = 0
        for e in terms:
            if e & degree == degree:
                value ^= field.power(point, e)
        return value

    if high:
        assert not coefficient(numerator, 0) and not coefficient(numerator, 1)
    inv = field.inverse(coefficient(denominator, 0))
    constant = field.mul(coefficient(numerator, high), inv)
    linear = coefficient(numerator, high+1) ^ field.mul(constant, coefficient(denominator, 1))
    return constant, field.mul(linear, inv)


def physical_rank():
    field = Field(21)
    generator = field.generator()
    h = 2**16
    s = 2**33*LENGTH*3*5*101
    basis_modulus = 2**17*LENGTH*3*5
    residue = crt({2**17: -1, LENGTH: 1, 3: 1, 5: 2})
    for endpoint in (65, 60):
        anchor = (s//endpoint)//basis_modulus*basis_modulus+residue
        if endpoint == 65 and 65*anchor < s:
            anchor += basis_modulus
        if endpoint == 60 and 60*anchor > s:
            anchor -= basis_modulus
        assert 60*anchor < s < 65*anchor
        rows = [[], [], []]
        for start in (h//2, h-h//128, h-384):
            crossed = int(start != h//2)
            for offset in range(42):
                j = start+offset
                n = 1+j*(s//h)
                v = anchor+j*(s//h)-crossed*s
                c, rem = divmod(n*v-anchor, s)
                assert not rem and n % 4 == 1 and 0 < n < s and 0 < v < s
                assert min(c, c+s-n-v)*256 > s
                assert c % 2 == crossed
                if n+v > s:
                    n, v, c = s-v, s-n, c+s-n-v
                packed = [0, 0, 0]
                for phase, power in enumerate((1, 3)):
                    point = field.power(generator, power)
                    for kind, value in enumerate(normalized(field, point, n, v, c)):
                        assert value
                        slope = crossed
                        if kind == 2:
                            for e in (n, v):
                                x = field.power(point, e)
                                slope ^= field.mul(x, field.inverse(1 ^ x))
                        linear = field.mul(slope, value)
                        if offset in (0, 20, 41):
                            assert taylor_pair(field, point, s, n, v, c, kind) == (value, linear)
                        packed[kind] |= (value | (linear << 42)) << (phase*21)
                for basis, vector in zip(rows, packed):
                    basis.append(vector)
        original = [binary_rank(basis[:84]) for basis in rows]
        stable = [binary_rank(basis[:42]+basis[84:]) for basis in rows]
        assert stable == [84]*3
        print("physical ranks original, fixed side, endpoint", original, stable, endpoint)


if __name__ == "__main__":
    ordinary()
    root_checks()
    axis_checks()
    physical_rank()
