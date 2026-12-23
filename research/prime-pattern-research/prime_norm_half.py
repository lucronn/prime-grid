"""Compare paired interval marks, exact small labels and shared progression updates."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb, gcd, isqrt, prod

from flint import fmpz

from prime_norm_prefix import L, rates
from prime_norm_single import TOTAL, base_floor, small_divisors
from prime_norm_split import K_LOG, Y, trial


LOG = {pow(3, i, 7): i for i in range(6)}
STEP = 3360


def log7(d):
    return LOG[d % 7]


@cache
def signs(d):
    parts = trial(d)
    distinct = (-1)**len(parts)
    return (-1)**sum(parts.values()), distinct, distinct*int(all(e == 1 for e in parts.values()))


def mark(a, b):
    return a*(a-2*b) % 6


def folded(n, chosen, unitary=False):
    a = b = 0
    for d in chosen:
        if unitary and gcd(d, n//d) != 1:
            continue
        sign = signs(d)[unitary]
        a += sign
        b += sign*log7(d)
    return a, b


def census(first, step, stop):
    stats = Counter()
    for n in range(first, stop, step):
        parts = trial(n)
        prime = bool(fmpz(n).is_prime())
        assert prime == (list(parts.items()) == [(n, 1)])
        divisors = list(small_divisors(n))
        lower = [d for d in divisors if d*d < n]
        assert log7(n) == 1 and 2*len(lower) == prod(e+1 for e in parts.values())
        odd = [(p, e) for p, e in parts.items() if e % 2]
        assert odd
        derivative = -sum(signs(d)[0]*log7(d) for d in divisors) % 6
        mobius = -sum(signs(d)[2]*log7(d) for d in divisors) % 6
        expected = 0
        if len(odd) == 1:
            p, e = odd[0]
            expected = (e+1)//2*log7(p) % 6
        assert derivative == expected
        power = len(parts) == 1
        assert mobius == (log7(next(iter(parts))) if power else 0)
        a, b = folded(n, lower)
        u, v = folded(n, lower, True)
        w = mark(a, b)
        assert w == a*expected % 6
        assert w % 2 == len(lower) % 2 and (not prime or w == 1)
        assert mark(u, v) == power
        unit_count = sum(gcd(d, n//d) == 1 for d in lower)
        assert unit_count == 2**(len(parts)-1) and unit_count**2 % 4 == power
        assert len(lower)**2 % 4 == w % 2
        triples = sum(1 for d in divisors for _ in small_divisors(n//d))
        assert triples == prod(comb(e+2, 2) for e in parts.values())
        if max(parts.values()) < 3:
            assert triples % 9 == 3*prime
        stats["labels"] += 1
        stats["primes"] += prime
        stats["powers"] += power and not prime
        stats["ordinary extra"] += bool(w and not prime)
        stats["binary extra"] += bool(w % 2 and not prime)
        stats["triple extra"] += bool(triples % 9 and not prime)
        stats["no outer"] += bool((a-2*b) % 6 and len(odd) > 1)
        stats["no derivative"] += bool(a*a % 6 and len(odd) > 1)
        stats["unsigned"] += bool(mark(len(lower), sum(map(log7, lower))) and len(odd) > 1)
        unrestricted = [signs(d)[1] for d in lower]
        wrong = mark(sum(unrestricted), sum(s*log7(d) for d, s in zip(lower, unrestricted)))
        stats["no unitary restriction"] += bool(wrong and not power)
        if len(lower) <= 8:
            for chosen in product(*[(d, n//d) for d in lower]):
                x, y = folded(n, chosen)
                z = mark(x, y)
                assert z == x*expected % 6 and z % 2 == w % 2
                unit = mark(*folded(n, chosen, True))
                assert unit == (1 if chosen[0] == 1 else 5) * power
                stats["orientations"] += 1
                stats["changed prime"] += prime and z != w
                stats["changed composite"] += not prime and z != w
    print("census", first, step, dict(stats))
    return stats


def strikes(anchor, slope, length, divisor, minimum, stats):
    """All slots divisible by divisor and at least minimum, including shared steps."""
    common = gcd(slope, divisor)
    if anchor % common:
        return range(0)
    period = divisor//common
    initial = (-(anchor//common)*pow(slope//common, -1, period)) % period
    clipped = max(0, (minimum-anchor+slope-1)//slope)
    if initial < clipped:
        stats["clipped starts"] += initial < length
        initial += (clipped-initial+period-1)//period*period
    return range(initial, length, period)


def paired_row(anchor, slope, length, stats, cutoff=None):
    top = isqrt(anchor+(length-1)*slope-1)
    if cutoff is not None:
        top = min(top, cutoff)
    rows = [[0]*5 for _ in range(length)]
    for d in range(1, top+1):
        if gcd(d, STEP) != 1:
            continue
        stats["shared setups"] += 1
        hit = strikes(anchor, slope, length, d, d*d+1, stats)
        stats["multiple proper hits"] += d > 1 and len(hit) > 1
        if not hit:
            continue
        ordinary, unit, _ = signs(d)
        value = log7(d)
        for i in hit:
            n = anchor+i*slope
            quotient, remainder = divmod(n, d)
            assert remainder == 0 and quotient > d
            stats["hits"] += 1
            rows[i][0] += ordinary
            rows[i][1] += ordinary*value
            rows[i][2] += 1
            if gcd(d, quotient) == 1:
                rows[i][3] += unit
                rows[i][4] += unit*value
    return [(mark(a, b), count % 2, mark(u, v), count) for a, b, count, u, v in rows]


def sorted_triples(anchor, slope, length, stats):
    largest = anchor+(length-1)*slope
    totals = [0]*length
    x = 1
    while x**3 <= largest:
        if gcd(x, STEP) == 1:
            for y in range(x, isqrt(largest//x)+1):
                if gcd(y, STEP) != 1:
                    continue
                stats["triple setups"] += 1
                for i in strikes(anchor, slope, length, x*y, x*y*y, stats):
                    z = (anchor+i*slope)//(x*y)
                    assert x <= y <= z
                    totals[i] += 1 if x == z else (3 if x == y or y == z else 6)
                    stats["lower ties"] += x == y < z
                    stats["upper ties"] += x < y == z
                    stats["triple hits"] += 1
        x += 1
    return totals


def rows():
    stats = Counter()
    first = next(n for n in range(31, STEP, 96) if n % 5 == 2 and n % 7 == 3)
    for start, delta in product(range(8), range(1, 9)):
        anchor, slope = first+start*STEP, delta*STEP
        stats["noncoprime"] += gcd(anchor, slope) != 1
        labels = range(anchor, anchor+16*slope, slope)
        shared = paired_row(anchor, slope, 16, stats)
        triples = sorted_triples(anchor, slope, 16, stats)
        reference = []
        for i, n in enumerate(labels):
            low = [d for d in small_divisors(n) if d*d < n]
            stats["separate setups"] += sum(gcd(d, STEP) == 1 for d in range(1, isqrt(n-1)+1))
            reference.append((mark(*folded(n, low)), len(low) % 2,
                              mark(*folded(n, low, True)), len(low)))
            assert triples[i] == prod(comb(e+2, 2) for e in trial(n).values())
            assert shared[i][2] == (len(trial(n)) == 1)
            first_hit = next((d for d in range(2, isqrt(n)+1) if n % d == 0), None)
            assert (first_hit is None) == (shared[i][3] == 1) == bool(fmpz(n).is_prime())
            stats["first-hit probes"] += (first_hit or isqrt(n))-1
        assert shared == reference
        truncated = paired_row(anchor, slope, 16, Counter(), isqrt(anchor-1))
        for n, full, short in zip(labels, shared, truncated):
            if fmpz(n).is_prime():
                assert full == short == (1, 1, 1, 1)
            elif full[2] == 0 and short[2] != 0:
                stats["short false"] += 1
            stats["zero-hit false"] += short[3] == 1 and full[3] != 1
        # Public holes in the exact prime-power control are zero except on powers.
        live = [i for i, n in enumerate(labels) if n % 11]
        for lo in range(len(live)):
            for hi in range(lo, len(live)):
                left, right = live[lo], live[hi]+1
                active = live[lo:hi+1]
                stats["with holes"] += len(active) < right-left
                for j, mod in enumerate((3, 2, 3)):
                    expected = sum(reference[i][j] for i in active) % mod
                    result = sum(shared[i][j] for i in range(left, right) if labels[i] % 11) % mod
                    assert result == expected
                    stats["nonzero" if result else "zero"] += 1
        for left in range(16):
            for right in range(left+1, 17):
                for j, mod in enumerate((3, 2, 3, 4)):
                    result = sum(row[j] for row in shared[left:right]) % mod
                    assert result == sum(row[j] for row in reference[left:right]) % mod
                    stats["raw totals"] += 1
    print("row", first, dict(stats))
    assert all(stats[key] for key in ("lower ties", "short false", "clipped starts",
                                      "with holes", "zero", "nonzero", "raw totals"))


def controls():
    # Outside the eight slopes, a factor above the miniature wheel divides the step.
    control = Counter()
    shared = next(n for n in range(31, 11*STEP, 96)
                  if n % 5 == 2 and n % 7 == 3 and n % 11 == 0)
    repeated = paired_row(shared, 11*STEP, 16, control)
    assert all(row[3] > 1 for row in repeated)
    assert control["multiple proper hits"] > 0
    tied = 103*157**2
    assert tied % STEP == 2047
    assert sorted_triples(tied, STEP, 1, control) == [18]
    assert control["upper ties"] == 1
    assert list(strikes(11**2, 1, 1, 11, 11**2, control)) == [0]
    assert not strikes(11**2, 1, 1, 11, 11**2+1, control)
    assert log7(29) == 0 and fmpz(29).is_prime()
    assert mark(*folded(29, [1])) == 1 and (log7(29)-2*log7(1)) % 6 == 0
    pair = next((p, q) for p in (11, 13, 17, 19, 23) for q in (29, 31, 37, 41, 43)
                if p*q % 7 == 3)
    n = prod(pair)
    assert paired_row(n, STEP, 1, control, 10)[0] == (1, 1, 1, 1)
    assert paired_row(n, STEP, 1, control)[0][2] == 0
    print("short semiprime, shared-step hits", pair, control["multiple proper hits"])


def budget():
    _, base = base_floor()
    extra = TOTAL*rates()[3]/L
    hybrid = base-extra-F(".000068400")-F(".001312084")
    assert 3*(117521799-1) > 2*K_LOG and K_LOG-16 > Y+10
    inverse_density = F("1.782")*25*F(".69315")*(1+1/(2*(25*F(".69314"))**2))
    assert F(1, 32)+F(1, 1024) < F(".0323") < 1/inverse_density
    assert 8*320*10**9*36525*864 < 2**67
    print("exact, joint debit, ordinary, hybrid", *map(float, (base, extra, base-extra, hybrid)))
    print("visit exponent, years exponent", K_LOG-22, K_LOG-22-67)
    print("post-sieve seconds per raw slot", *((t-246710)/TOTAL for t in (16_205_116, 17_728_234)))


if __name__ == "__main__":
    large = census(next(n for n in range(31, 672, 96) if n % 7 == 3), 672, 2**21)
    small = census(next(n for n in range(3, 28, 4) if n % 7 == 3), 28, 2**15)
    assert all(large[key]+small[key] for key in ("no outer", "no derivative", "unsigned",
                                              "no unitary restriction", "changed composite",
                                              "changed prime", "powers"))
    rows()
    controls()
    budget()
