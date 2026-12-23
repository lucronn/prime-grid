"""Check the split divisor sum and the isolation of exceptional pairs."""

from collections import Counter
from itertools import product
from math import gcd, isqrt, prod

from flint import ctx, fmpz


PRIMES = ((11, 19), (11, 59), (19, 43))
MULTIPLIERS = (1, 3, 5, 7)


def selected(d):
    if d == 1:
        return False
    center = d-1 if d % 4 == 1 else d+1
    spacing = center & -center
    return center % (4*spacing) == spacing


def split(d):
    return d % 8 in (1, 7)


def check_divisors(m, b, stats, trial=False):
    assert m > 1 and m % (8*b) == 1+2*b
    factors = [(int(p), int(e)) for p, e in fmpz(m).factor()]
    total = prod(e+1 for _, e in factors)
    character = prod(e+1 if split(p) else int(e % 2 == 0) for p, e in factors)
    split_divisors = (total+character)//2
    exact = [p for p, e in factors if e == 1]
    two_split = sum(map(split, exact)) >= 2
    three_any = len(exact) >= 3
    if trial:
        pairs = [d for d in range(1, isqrt(m)+1, 2) if m % d == 0]
    else:
        divisors = [1]
        for p, e in factors:
            divisors = [d*p**i for d in divisors for i in range(e+1)]
        pairs = [d for d in divisors if d*d <= m]

    exceptional = False
    count = marked = unrestricted = 0
    for d in pairs:
        e = m//d
        assert d*e == m and d % 8 == e % 8
        if d > 1 and d % b in (1, b-1):
            assert e % b == d % b
            exceptional = True
            stats["exceptional pairs"] += 1
        else:
            assert selected(d) != selected(e)
        weight = selected(d)+(d != e and selected(e))
        unrestricted += weight
        if split(d):
            count += 1+(d != e)
            marked += weight
        stats["divisor pairs"] += 1
    assert count == split_divisors
    assert selected(m) and not selected(1)
    stats["labels"] += 1
    if exceptional:
        stats["exceptional labels"] += 1
        if total % 2:
            stats["squares"] += 1
        elif (marked-split_divisors//2) % 2:
            stats["wrong without exception check"] += 1
        return None, False

    assert total % 2 == 0 and 2*marked == split_divisors
    bit = marked % 2
    if two_split or three_any:
        assert not bit
    stats["two split"] += two_split
    stats["three arbitrary"] += three_any
    stats["single split failures"] += bit and any(map(split, exact))
    stats["two arbitrary failures"] += bit and len(exact) >= 2
    stats["unrestricted failures"] += (marked-unrestricted) % 2
    stats["missing trivial failures"] += (marked-1) % 2 != bit
    return bit, two_split or three_any


def exhaust():
    stats = Counter()
    for b in (8, 16, 32):
        x = 16*b
        for m in range(1+2*b, x*x, 8*b):
            check_divisors(m, b, stats, trial=True)
    assert all(stats[key] for key in (
        "squares", "wrong without exception check", "single split failures",
        "two arbitrary failures", "unrestricted failures", "missing trivial failures"))
    print("Exhaustive divisors", dict(stats))


def roots(p, b):
    modulus = 8
    values = [1, 3, 5, 7]
    while modulus < 8*b:
        values = [t for r in values for t in (r, r+modulus)
                  if (p*t*t-1-2*b) % (2*modulus) == 0]
        modulus *= 2
    assert len(values) == 4 and len(set(values)) == 4
    return values


def progressions(x, b, p):
    for root in roots(p, b):
        stop = isqrt((x*x-1)//p)+1
        yield [f for f in range(root, stop, 8*b) if gcd(p, f) == 1]


def batches():
    stats = Counter()
    for x, b, pair in product((2**14, 2**17), (64, 128), PRIMES):
        p = prod(pair)
        for values in progressions(x, b, p):
            for f, u in product(values, MULTIPLIERS):
                labels = [p*f*f-x*u*u*(s*s-9) for s in (1, 3, 5)]
                if min(labels) <= 1 or max(labels) >= x*x:
                    continue
                results = [check_divisors(m, b, stats) for m in labels]
                stats["batches"] += 1
                if results[1][0] is not None:
                    assert results[1][0] == 1
                    stats["nonexceptional centers"] += 1
                if (results[0][1] and results[2][1] and results[1][0] is not None
                        and all(m % 3 for m in labels)):
                    assert [bit for bit, _ in results] == [0, 1, 0]
                    stats["isolated unit batches"] += 1
    assert stats["isolated unit batches"] and stats["two split"] and stats["three arbitrary"]
    print("Three-slope controls", dict(stats))


def spacing(exponent, precision):
    assert 8+4*(exponent-precision) < precision
    assert 2+2*(exponent-precision) < precision
    assert precision+3 <= exponent
    print("Squared sum and gap exponent bounds",
          8+4*(exponent-precision), 2+2*(exponent-precision), "below", precision)


def exceptional_candidates(x, b, p, values, shift, stats):
    limit = 8*(x//b)**2
    found = []
    for f in values:
        m = p*f*f+shift
        if not 1 < m < x*x:
            continue
        assert m % (8*b) == 1+2*b
        residue = ((m-1)//b) % b
        if min(residue, b-residue) < limit:
            found.append(f)
        stats["residue checks"] += 1
    assert len(found) <= 1
    return found


def spacing_controls():
    spacing(166_096_417, 136_000_000)
    spacing(96, 80)
    x, b = 2**96, 2**80
    stats = Counter()
    for pair in PRIMES:
        p = prod(pair)
        for values in progressions(x, b, p):
            assert len(values) > 1
            for u, s in product(MULTIPLIERS, (1, 3, 5, 7)):
                shift = -x*u*u*(s*s-9)
                hits = exceptional_candidates(x, b, p, values, shift, stats)
                stats["slope progressions"] += 1
                stats["possible hits"] += len(hits)
            for sign, i, j in ((1, 1, 1), (1, 1, 9), (-1, 1, 5)):
                d, e = sign+b*i, sign+b*j
                assert selected(d) and selected(e)
                shift = d*e-p*values[0]**2
                hits = exceptional_candidates(x, b, p, values, shift, stats)
                assert hits == [values[0]]
                stats["planted hits"] += 1
    # Without the spacing inequality two f in one class can both be bad.
    for f in (65, 193):
        d, e = f, 209*f
        assert 1 < d < e and d % 8 == e % 8 == 1
        assert d*e < 2**28 and f % 64 == 1 and d*e % 64 == 17
        assert gcd(f, 209) == 1
    print("Spacing controls", dict(stats))


if __name__ == "__main__":
    ctx.threads = 1
    exhaust()
    batches()
    spacing_controls()
