"""Exact-order quartets on signed mod-nine classes at a full dyadic period."""

from collections import Counter
from math import isqrt, prod

from flint import fmpz

from quadratic_line_radius_strip_singular_grid_transfer_pair import L, R, S, price, trace
from structure import primes_through

STEP = R//2
BASES = 61, 67
MOD = 9 << S
TAGS = {i for i in range(1, 36, 4) if i % 3}
WHEEL = primes_through(1 << 16)


def tag(w):
    assert w % 2 and w % 3
    return (w if w % 4 == 1 else -w) % 36


def seeds(d):
    center = 1 << (d+2)
    last = isqrt(center-1)
    step = 1 << (S-1)
    admitted = 0
    marks = []
    for t in range((last+1)//step+1):
        for w in (step*t-1, step*t+1):
            if 0 < w <= last and w % 3:
                admitted += 1
                assert w*w % (1 << S) == 1
                label = center-w*w
                factors = fmpz(label).factor()
                assert prod(int(p)**e for p, e in factors) == label
                assert all(p.is_prime() for p, _ in factors)
                if prod(e+1 for _, e in factors) % 4 == 2:
                    marks.append(w)
                    print("Marked seed, w, tag, label, prime", d, w, tag(w), label,
                          fmpz(label).is_prime())
    print("Base, seeds, marks", d, admitted, len(marks))
    return marks


def multipliers(first, last):
    for q in range(first, last+1):
        if q % 3 != 2 or q % 2 == 0 or not fmpz(q).is_prime():
            continue
        assert q % 24 != 7
        if all(fmpz(d*q+STEP).is_prime() for d in BASES):
            yield q


def heights():
    start = (2*L+4096)//BASES[0]
    window = []
    rejected = 0
    for q in multipliers(start+1, start+100_000):
        window.append(q)
        if len(window) < 5:
            continue
        group = window[-5:]
        if all(d*(2*group[0]-group[-1])+2 > 2*L for d in BASES):
            print("Integers tried, successes, rejected windows", q-start, len(window), rejected)
            print("Chosen primes", group)
            return group
        rejected += 1
    raise AssertionError("No passing five-prime window")


def source_map(q, d):
    # Map the six possible signed classes from q to dq, both at w²=1 mod 2^31.
    values = {x: tag(trace(d, 36, x, q)) for x in TAGS}
    assert set(values.values()) == TAGS
    for x in TAGS:
        assert tag(trace(d, 36, -x, q)) == values[x]
    return values


def marked_tags(q, d, positions):
    odd = set()
    for w in positions:
        lifted = trace(q, MOD, w, d)
        assert lifted*lifted % (1 << S) == 1
        odd.symmetric_difference_update([tag(lifted)])
    return odd


def shifted(x):
    y = 25*x % 36
    assert y in TAGS and y % 3 == x % 3
    assert (y*y-x*x*pow(4, STEP//2, 9)) % 9 == 0
    return y


def quartet(q, positions, verbose):
    maps = {d: source_map(q, d) for d in BASES}
    marks = {d: marked_tags(q, d, positions[d]) for d in BASES}
    for d in BASES:
        assert fmpz(d).is_prime() and d % 24 != 7
        for height in (q*d, q*d+STEP):
            assert (height-1)//2 >= R+2*S+6
            assert trace(height, 16, 1, 1)**2 % 16 == 9
    successes = []
    for source in sorted(TAGS):
        row = []
        odd = False
        for d in BASES:
            a = maps[d][source]
            row.extend([a, shifted(a)])
            odd ^= a in marks[d]
        if odd:
            successes.append((source, row))
    assert len(successes) == 2
    if verbose:
        print("q, source and four signed tags", q, successes)
    return successes


def label(k, t, sign, modulus):
    w = t*pow(2, k-3, modulus)+sign
    return (pow(2, 2*k+3, modulus)-w*w) % modulus


def ordinary_zero(k, t, sign):
    """A valuation-one divisor and an independent nonsquare witness."""
    for p in WHEEL[1:]:
        if p % 8 not in (1, 7):
            continue
        m = pow(2, k-3, p)
        if (512*m*m-(t*m+sign)**2) % p:
            continue
        rem = label(k, t, sign, p*p)
        assert rem % p == 0
        if rem == 0:
            continue
        for l in WHEEL[1:]:
            if l > 257:
                break
            if pow(p*label(k, t, sign, l), (l-1)//2, l) == l-1:
                return True
    return False


def deep_table(heights, classes):
    counts = Counter()
    for n, x in zip(heights, classes):
        k = (n-1)//2
        assert 2*(k-3) > L
        sizes = Counter()
        for t in range(23):
            for sign in (-1, 1):
                w = t*pow(2, k-3, 36)+sign
                if (t == 0 and sign < 0) or w % 3 == 0:
                    continue
                selected = tag(w) == x
                assert selected == (w*w % 9 == x*x % 9 and
                                    (w % 12 in (1, 11)) == (x % 3 == 1))
                unresolved = selected and not ordinary_zero(k, t, sign)
                for j in range(-2, 4):
                    if t % (1 << (j+2)) == 0:
                        sizes[j] += 1
                        counts[j, 'positions'] += selected
                        counts[j, 'open'] += unresolved
        assert [sizes[j] for j in range(-2, 4)] == [30, 15, 7, 3, 2, 1]
    for j in range(-2, 4):
        counts[j, 'vacant'] = int(not counts[j, 'positions'])
        counts[j, 'empty'] = int(not counts[j, 'open'])
    return counts


def experiment(qs, positions, verbose):
    orders = set()
    total = Counter()
    assert 2*61*qs[0]-67*qs[-1]+STEP+2 > 2*L
    for q in qs:
        current = [q*d+delta for d in BASES for delta in (0, STEP)]
        assert len(set(current)) == 4 and orders.isdisjoint(current)
        orders.update(current)
        for source, classes in quartet(q, positions, verbose):
            counts = deep_table(current, classes)
            if verbose:
                print("Source, open counts from k-2 to k+3", source,
                      [counts[j, 'open'] for j in range(-2, 4)])
            total.update(counts)
    for j in range(-2, 4):
        print("Offset, addresses, open, vacant and empty quartets", j,
              *(total[j, key] for key in ('positions', 'open', 'vacant', 'empty')))
    for d in BASES:
        for delta in (0, STEP):
            low, high = d*qs[0]+delta, d*qs[-1]+delta
            assert (low+2)//2-S-4 > (qs[-1]+3)//2+2
            assert 2*low-high+2 > 2*L
            if verbose or (d == 67 and delta == STEP):
                print("Base, offset, lowest height", d, delta, low)
                price(low, high, 1)
    return orders


if __name__ == "__main__":
    positions = {d: seeds(d) for d in BASES}
    assert not positions[61] and len(positions[67]) == 2
    initial = experiment(heights(), positions, True)
    fresh = list(multipliers(10_940_000, 10_980_000))
    print("Fresh primes", len(fresh), fresh)
    holdout = experiment(fresh, positions, False)
    assert initial.isdisjoint(holdout)
