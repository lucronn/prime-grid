"""Independent row solver, exact wheel controls and section calendar bounds."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import ceil, gcd, prod

from flint import fmpz

from prime_cube_compact import LOG_HI, LOG_LO
from prime_norm_sections import direction, root
from prime_norm_wheel import designs, forbidden, projected, progression
from prime_norm_wheel_sampler import norm


def progressions(a, b, c, modulus):
    """Disjoint residue classes of all roots on a dyadic section."""
    common = gcd(a, b, c, modulus)
    a, b, c, m = a // common, b // common, c // common, modulus // common
    if m == 1:
        return [(0, 1)]
    if b % 2:
        if not a % 2:
            return [(root(a, b, c, m), m)]
        if c % 2:
            return []
        result = []
        for i in (0, 1):
            k = root(2*a, 2*a*i + b, (a*i*i + b*i + c) // 2, m // 2)
            result.append((i + 2*k, m))
        return result
    if not a % 2:
        return []
    inv = pow(a, -1, m)
    shift = b // 2 * inv % m
    square = (shift**2 - c*inv) % m
    if square == 0:
        period = 1 << ((m.bit_length()) // 2)
        return [(-shift % period, period)]
    valuation = (square & -square).bit_length() - 1
    if valuation % 2:
        return []
    s = 1 << (valuation // 2)
    unit, small = square // (s*s), m // (s*s)
    if small <= 4:
        roots = [i for i in range(1, small, 2) if (i*i - unit) % small == 0]
    elif unit % 8 != 1:
        return []
    else:
        t = 1 + 4 * root(2, 1, -(unit - 1) // 8, small // 8)
        roots = [(sign*t + delta) % small for sign in (1, -1) for delta in (0, small // 2)]
    period = s * small
    return [((s*i - shift) % period, period) for i in roots]


def check_roots():
    stats = Counter()
    for m in (2, 4, 8, 16, 32):
        for a, b, c in product(range(m), repeat=3):
            pieces = progressions(a, b, c, m)
            assert len(pieces) <= 4
            lo, hi = -m - 3, 2*m + 1
            actual = [i for i in range(lo, hi) if (a*i**2 + b*i + c) % m == 0]
            total = sum((hi-1-t)//step - (lo-1-t)//step for t, step in pieces)
            emitted = [i for t, step in pieces for i in range(lo + (t-lo) % step, hi, step)]
            assert sorted(emitted) == actual and total == len(actual)
            stats[len(pieces)] += 1
    print("root progressions", dict(stats))


def local_roots():
    stats = Counter()
    for p in (7, 13, 19):
        for a, b in product(range(p), repeat=2):
            if not (a or b):
                continue
            isotropic = (a*a + 12*b*b) % p == 0
            for x, y in product(range(p), repeat=2):
                parallel = (4*b*x - a*y) % p == 0
                count = sum(norm(x + a*i, y + 4*b*i) % p == 0 for i in range(p))
                if isotropic and parallel:
                    assert count == p
                    stats["full"] += 1
                elif isotropic or parallel:
                    assert count == 1
                    stats["one"] += 1
                else:
                    assert count == 2
                    stats["two"] += 1
    print("split residues", dict(stats))


@lru_cache(None)
def selected(x, y, z):
    return direction(x, y, z)[0]


def check_guard(x, y, wheel, target, restrictions, stats):
    step = 96 * wheel
    hit = norm(x, y)
    index = (hit - target) // step
    for p, low, high in restrictions:
        # A step of m in (1,4) is an odd-prime unit multiple of the actual step.
        values = [(norm(x + j*step, y + 4*j*step) - target) // step % p for j in range(p)]
        assert values == [(index + 8*(x+3*y)*j) % p for j in range(p)]
        passed = sum(a not in (low, high) for a in values)
        if (x + 3*y) % p:
            assert passed == p - len({low, high})
            stats["guard unit"] += 1
        else:
            assert passed in (0, p)
            stats["guard constant"] += 1


def real_points():
    stats, rates = Counter(), Counter()
    for wheel, anchor, step, guards, base in designs():
        dyadic = wheel & -wheel
        z = wheel // dyadic
        count = 2 * dyadic * prod(p + (1 if p % 3 == 2 else -1) for p in guards + base)
        for block, slot in product((0, 1), range(len(guards))):
            start = anchor + block * 96 * wheel**2
            restrictions = list(forbidden(start, step, wheel, guards))
            first = start + slot * step
            counts, groups = projected(first, wheel, wheel, count, Counter())
            assert counts == progression(first, 96 * wheel, wheel)
            prime = [bool(fmpz(first + 96 * wheel * i).is_prime()) for i in range(wheel)]
            passed = [all(i % p not in (c, d) for p, c, d in restrictions) for i in range(wheel)]
            rates["labels"] += sum(passed)
            rates["prime labels"] += sum(ok and yes for ok, yes in zip(passed, prime))
            for (x, y), hits in groups.items():
                for i, u, v in hits:
                    px, py = abs(x + 12 * wheel * u), abs(y + 16 * wheel * v)
                    assert norm(px, py) == first + 96 * wheel * i
                    check_guard(px, py, wheel, first, restrictions, stats)
                    if not passed[i]:
                        continue
                    rates["points"] += 1
                    rates["prime points"] += prime[i]
                    a, b = selected(px % z, py % z, z)
                    for q in (4, 5):
                        s = z << (q - 2)
                        if (px * a + 3 * py * b) % (2*s) == s:
                            rates[f"q{q}"] += 1
                            rates[f"prime q{q}"] += prime[i]
            stats["panels"] += 1
    assert rates["prime labels"] == rates["prime points"]
    assert stats["guard unit"] and stats["guard constant"]
    print("actual blocks", dict(stats), dict(rates))
    for key in ("labels", "points", "q4", "q5"):
        print(key, rates["prime " + key] / rates[key])


def sieve_bound(y, margin, loss=F("1.55")):
    mu, ell = F("1.1157479383"), F("0.60459")
    assert 27 * ell**2 < F("3.14159")**2
    main = 29 * loss / (mu * (y * LOG_LO - 1 / ell))
    assert margin > 2*y
    remainder = 8 * (1 + y * LOG_HI)**2 / (1 << min(margin - 2*y, 256))
    return main + remainder


def calendar(cap):
    # Bound -log(1-p) by truncation with the whole positive tail at degree 10.
    if cap > F(".1"):
        trials = 1
        while (1 - cap)**trials > F(1, 2):
            trials += 1
    else:
        hazard = sum(cap**i / i for i in range(1, 10)) + cap**10 / (10 * (1 - cap))
        trials = ceil(LOG_LO / hazard)
    for linear, inputs in ((F(0), 12), (F(".001"), 60)):
        path = 553315605 * F(".0066899224") + 774438373 * linear
        fixed = 75 * 86400 + 7200 + inputs
        years = (fixed + (trials + 1) * path) / (36525 * 864)
        starts = int((365 * 86400 - fixed) // path) - 1
        annual = 1 - (1 - cap)**starts
        print("cap, trials lower, linear, years lower, annual trials, annual upper",
              float(cap), trials, float(linear), float(years), starts, float(annual))


def physical():
    w, z_high = 111_070_072, 55_025_891
    assert 3 * (z_high + 2*502) + 2 * (166_096_420 + 7) < 2**29
    ratio = F(32, 21) * (1 + 1 / (2*(32*LOG_LO)**2)) / (1 - 1 / (2*(21*LOG_LO)**2))
    extra = F(1, 2**21) + F(2**23, 2**32 - 1)
    assert ratio / (1 - extra) < F("1.55")
    cases = ((41_690_024, 14_000_000, 500, 175935, 85000, ".000685"),
             (41_777_000, 14_000_000, 500, 262900, 130000, ".000448"),
             (41_777_000, 14_250_000, 500, 12900, 6300, ".00925"),
             (41_777_993, 14_263_908, 256, 240, 106, ".562"))
    for q, r, cut, margin, y, ceiling in cases:
        d = w + r - 2*q - 1
        k = w - q - 642
        long = k - d - F(z_high, 2) - cut - 2
        transverse = k - (q - 2) - F(z_high, 2) - cut
        assert long > margin and transverse > 240 and margin + r >= 14_175_935
        assert d > 0 and w - 2*q - 1 > 0
        upper = sieve_bound(y, margin)
        print("q r d margins remaining upper", q, r, d, float(long), float(transverse), w-5-r, float(upper))
        assert upper < F(ceiling)
        calendar(F(ceiling))
    upper = sieve_bound(7_000_000, 14_175_935) + F(1, 2**236)
    print("mixed prime upper", float(upper))
    assert upper < F(".00000831")
    calendar(F(".00000831"))
    q, r = 55_530_000, 55_000_000
    d, k = w + r - 2*q - 1, w - q - 642
    assert k - d == 529359 and k - q + 2 == 9432
    print("dyadic-only period bits, margins, remaining lower exponent", d, k-d, k-q+2, w-5-r+z_high-3)
    assert 2 * (2**21 - 1) * 8 < 2**26
    assert F(".22") + F(1, 2**100) < F(".221")
    upper = sieve_bound(260000, k-d) / F(".779")
    print("dyadic-only prime upper", float(upper))
    assert upper < F(".00029")
    calendar(F(".00029"))


def wide_tiles():
    # 6 * 2^(-5/6) * n^(1/6) < 56 log(2). The 16 small primes exclude two and three.
    assert F(6**6 * 2_252_760, 2**5) < (56 * LOG_LO)**6
    assert sum(bool(fmpz(i).is_prime()) for i in range(5, 64)) == 16
    assert 7 + 17 + 56 - F(5 * 56, 3) < -13
    w, z_high, cut, r = 111_070_072, 55_025_891, 56, 14_263_908
    q = (2*(w-480-cut-10) - z_high) // 4
    d = w + r - 2*q - 1
    k = w - q - 482
    transverse = k - (q - 2) - F(z_high, 2) - cut
    long = k - d - F(z_high, 2) - cut - 2
    assert 10 < transverse < 12 and long > 897
    assert 15 + 457 - 480 == -8
    assert F(4, 1) + F(1, 100) < 20 * F(255, 256) * F("3.14") / (8 * F("1.733"))
    ratio = F(28, 21) * (1 + 1 / (2*(28*LOG_LO)**2)) / (1 - 1 / (2*(21*LOG_LO)**2))
    extra = F(1, 2**21) + F(2**28, 28*(2**28 - 1))
    assert ratio / (1 - extra) < F("1.40")
    upper = sieve_bound(425, 897, F("1.40"))
    print("wide q d Newton steps margins upper", q, d, (d-1).bit_length(),
          float(long), float(transverse), float(upper))
    assert upper < F(".125") and 1 - F(".875")**5 < F(1, 2)
    calendar(F(".125"))


def whole_shell():
    w, k, z_upper = 111_070_072, 166_096_420, 55_025_891
    # log2(3)>3/2; U <= 2^(k+1), V < 2^258 sqrt(z).
    lower = w - 15 + F(3, 4) - (k + 1 + 258 + F(z_upper, 2)) / 2
    assert lower > 14_265_245
    assert F(2 * 2_097_151, 1) < 2**22
    factors = (2*k) // 21
    assert (factors + 1) * 21 > 2*k
    print("log L/D constant, factor bound, class hit saving",
          float(lower), factors, z_upper - 2 - factors - 1)
    for r, y, cap in ((14_263_908, 640, ".083"), (14_264_336, 425, ".125"),
                      (14_264_900, 150, ".357")):
        e = 14_265_233 - r
        upper = sieve_bound(y, e, F("1.40"))
        assert upper < F(cap)
        print("shell r E remaining bits, upper", r, e, w-5-r, float(upper))
        calendar(F(cap))
    assert w - 5 - 14_265_245 == 96_804_822
    mixed = sieve_bound(7_000_000, 14_265_233, F("1.40")) + F(1, 2**333)
    assert mixed < F(".00000751")
    print("mixed shell upper", float(mixed))
    calendar(F(".00000751"))
    minimum = 2
    assert lower - 14_265_245 >= F(1, 2)
    density = 1 + F(2 * 1282, minimum)
    assert density * F(".00000751") < F(".00964")
    assert 2**14 * F(".00000751") < F(".125")
    print("end of guaranteed range, density ratio, upper", int(density), float(density * mixed))
    calendar(F(".00964"))


if __name__ == "__main__":
    check_roots()
    local_roots()
    real_points()
    physical()
    wide_tiles()
    whole_shell()

